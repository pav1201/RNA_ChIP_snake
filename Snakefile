import csv
import re
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from snakemake.exceptions import WorkflowError
import pandas as pd

# All input paths are supplied through configuration or the sample sheet.
def required(key):
    if not config.get(key):
        raise WorkflowError(f"Missing config key: {key}. Use --configfile config.yaml")
    return str(config[key])

SHEET = required("samples")
GENOME = required("star_index")
GTF = required("gtf")
OUT = str(config.get("output_dir", "results")).rstrip("/")
THREADS = int(config.get("star_threads", 16))
STAR_MEM = int(config.get("star_mem_mb", 40000))
PADJ = float(config.get("padj", 0.05))
LFC = float(config.get("log2fc", 1))
STRANDED = str(config.get("strandedness", "no"))
if "min_count" in config and config["min_count"] != 10:
    raise WorkflowError("Original strict analysis uses a fixed min_count of 10; remove min_count from config")
if not OUT or OUT == "." or THREADS < 1 or STAR_MEM < 1 or not 0 < PADJ < 1 or LFC <= 0:
    raise WorkflowError("Invalid output directory, resources or DE thresholds")
if STRANDED not in {"yes", "no", "reverse"}:
    raise WorkflowError("strandedness must be yes, no or reverse")

df = pd.read_csv(SHEET, sep="\t", dtype=str).fillna("")
df["reads"] = df["fastq"].str.split(";").apply(lambda xs: [x.strip() for x in xs])

SAMPLES = df.set_index("sample")[["reads"]].to_dict("index")

GROUPS = {
    (cohort, cell): sub.groupby("condition", sort=False)["sample"].apply(list).to_dict()
    for (cohort, cell), sub in df.groupby(["cohort", "cell_line"], sort=False)
}

GROUP_IDS = {
    f"{cohort}_{cell}_{cond}": ids
    for (cohort, cell), conds in GROUPS.items()
    for cond, ids in conds.items()
}

COMPARISONS = {}
for (cohort, cell), conds in GROUPS.items():
  ordered = sorted(conds, key=lambda c: c != "WT")
  for ctrl, trt in combinations(ordered, 2):
    COMPARISONS[f"{cohort}_{cell}_{trt}_vs_{ctrl}"] = {
        "control": conds[ctrl],
        "treatment": conds[trt],
        "control_name": ctrl,
        "treatment_name": trt,
    }

SAMPLE_IDS = list(SAMPLES)
COMP_IDS = list(COMPARISONS)

def expand_path(path):
    return f"{OUT}/{path}"

def compare(wc, key):
    return COMPARISONS[wc.comparison][key]

STRICT = ["DESeq2_strict_results.csv", "DESeq2_strict_shrunk.csv", "normalized_counts.csv",
          "pca_plot.pdf", "volcano_plot.pdf", "processed.done"]
STRICT_GO = ["GO_enrichment_up_strict.csv", "GO_enrichment_down_strict.csv",
             "GO_dotplot_up_strict.pdf", "GO_dotplot_down_strict.pdf"]

rule all:
    input:
        expand_path("counts/final_counts.tsv"), expand_path("comparisons.tsv"),
        expand(expand_path("qc/{sample}_fastqc.{ext}"), sample=SAMPLE_IDS, ext=["html", "zip"]),
        expand(expand_path("deseq_strict/{comparison}_{file_type}"), comparison=COMP_IDS, file_type=STRICT)


rule prepare_reads:
    input:
        lambda wc: SAMPLES[wc.sample]["reads"]
    output:
        temp(expand_path("prepared/{sample}.fastq.gz"))
    shell:
        """
        files=({input})
        if [ "${{#files[@]}}" -eq 1 ]; then
            ln -snf "$(readlink -f "${{files[0]}}")" "{output}"
        else
            cat "${{files[@]}}" > "{output}"
        fi
        """

rule fastqc:
    input: expand_path("prepared/{sample}.fastq.gz")
    output:
        html=expand_path("qc/{sample}_fastqc.html"), zip=expand_path("qc/{sample}_fastqc.zip")
    params: outdir=expand_path("qc")
    threads: 4
    conda: "biotools"
    shell: "fastqc -t {threads} -o {params.outdir} {input}"

rule star_align:
    input:
        reads=expand_path("prepared/{sample}.fastq.gz"),
        index=[str(Path(GENOME) / x) for x in ("Genome", "SA", "SAindex", "genomeParameters.txt")]
    output:
        bam=expand_path("bams/{sample}Aligned.sortedByCoord.out.bam"),
        metrics=expand_path("bams/{sample}Log.final.out")
    params:
        genome=GENOME, 
        prefix=expand_path("bams/{sample}"),
        sort_ram=int(STAR_MEM * 1024 * 1024 * 0.75)
    threads: THREADS
    resources: mem_mb=STAR_MEM
    conda: "rna"
    shell:
        """
        STAR --runThreadN {threads} \
             --genomeDir {params.genome:q} \
             --readFilesCommand zcat \
             --readFilesIn {input.reads:q} \
             --outSAMtype BAM SortedByCoordinate \
             --outFileNamePrefix {params.prefix:q} \
             --outFilterMismatchNoverLmax 0.05 \
             --limitBAMsortRAM {params.sort_ram} 
        """

rule htseq_count:
    input:
        bam=expand_path("bams/{sample}Aligned.sortedByCoord.out.bam"), gtf=GTF
    output: expand_path("counts/{sample}.counts")
    params: stranded=STRANDED
    conda: "rna"
    shell: "htseq-count -f bam -r pos -s {params.stranded} {input.bam} {input.gtf} > {output}"

rule init_gene_column:
    input:
        "counts/trimmed_filtered_{first_sample}_counts.txt"
    output:
        "counts/final_counts_genes.txt"
    shell:
        r"""
        mkdir -p $(dirname {output})
        awk -F'\t' -v OFS='\t' '
            BEGIN { print "GeneID" }
            $1 !~ /^__/ { print $1 }
        ' {input} > {output}
        """

rule add_all_counts:
    input:
        genes="counts/final_counts_genes.txt",
        counts=expand("counts/trimmed_filtered_{sample}_counts.txt", sample=SAMPLES)
    output:
        "counts/final_counts.txt"
    params:
        samples=" ".join(SAMPLES)
    shell:
        r"""
        awk -F'\t' -v OFS='\t' -v sample_str="{params.samples}" '
            BEGIN {{
                n = split(sample_str, s, " ")
            }}
            NR == FNR {{
                if (FNR == 1) {{
                    hdr = $1
                    for (i = 1; i <= n; i++) hdr = hdr OFS s[i]
                    print hdr
                    next
                }}
                genes[++g_total] = $1
                next
            }}
            $1 !~ /^__/ {{
                val[$1, ARGIND - 1] = $2
            }}
            END {{
                for (g = 1; g <= g_total; g++) {{
                    id = genes[g]
                    row = id
                    for (f = 1; f <= n; f++) {{
                        row = row OFS (((id, f) in val) ? val[id, f] : 0)
                    }}
                    print row
                }}
            }}
        ' {input.genes} {input.counts} > {output}
        """

rule run_deseq_strict:
    input:
        counts=expand_path("counts/final_counts.tsv"), manifest=expand_path("comparisons.tsv")
    output:
        res_strict=expand_path("deseq_strict/{comparison}_DESeq2_strict_results.csv"),
        res_shrunk=expand_path("deseq_strict/{comparison}_DESeq2_strict_shrunk.csv"),
        norm_counts=expand_path("deseq_strict/{comparison}_normalized_counts.csv"),
        pca_plot=expand_path("deseq_strict/{comparison}_pca_plot.pdf"),
        volcano_plot=expand_path("deseq_strict/{comparison}_volcano_plot.pdf"),
        go_up=expand_path("deseq/{comparison}_GO_enrichment_up_strict.csv"),
        go_down=expand_path("deseq/{comparison}_GO_enrichment_down_strict.csv"),
        plot_up=expand_path("deseq/{comparison}_GO_dotplot_up_strict.pdf"),
        plot_down=expand_path("deseq/{comparison}_GO_dotplot_down_strict.pdf"),
        done=touch(expand_path("deseq_strict/{comparison}_processed.done"))
    params:
        control_samples=lambda wc: compare(wc, "control"),
        treatment_samples=lambda wc: compare(wc, "treatment"),
        control_name=lambda wc: compare(wc, "control_name"),
        treatment_name=lambda wc: compare(wc, "treatment_name"),
        batch=lambda wc: compare(wc, "batch")
    conda: "rna"
    script: "script/deseq_strict.R"

# Optional tracks, generated from this workflow's BAMs, not external hardcoded BAMs.

rule index_bam:
    input: expand_path("bams/{sample}Aligned.sortedByCoord.out.bam")
    output: expand_path("bams/{sample}Aligned.sortedByCoord.out.bam.bai")
    conda: "biotools"
    shell: "samtools index {input}"

rule generate_wig:
    input:
        bam=expand_path("bams/{sample}Aligned.sortedByCoord.out.bam"),
        bai=expand_path("bams/{sample}Aligned.sortedByCoord.out.bam.bai")
    output: wig=expand_path("wigs/samples/{sample}.CPM.bw")
    threads: 8
    conda: "chip-seq"
    shell: "bamCoverage -b {input.bam} -o {output.wig} --normalizeUsing CPM -p {threads}"

rule average_wigs:
    input: lambda wc: expand(expand_path("wigs/samples/{sample}.CPM.bw"), sample=GROUP_IDS[wc.group])
    output: expand_path("wigs/groups/{group}.CPM.bw")
    threads: 4
    conda: "chip-seq"
    shell: "bigwigAverage -b {input:q} -o {output:q} -p {threads}"
