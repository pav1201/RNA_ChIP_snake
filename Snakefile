import re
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
FIRST_SAMPLE = df["sample"].iloc[0]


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
        "cohort": cohort,
        "cell_line": cell
    }

COMPS_BY_GROUP = {}
for comp, info in COMPARISONS.items():
    group = f'{info["cohort"]}_{info["cell_line"]}'
    COMPS_BY_GROUP.setdefault(group, []).append(comp)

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
        expand_path("counts/final_counts.tsv"),
        # expand(expand_path("qc/{sample}_fastqc.{ext}"), sample=SAMPLE_IDS, ext=["html", "zip"]),
        expand(expand_path("deseq_strict/{comparison}_processed.done"), comparison=COMP_IDS),
        expand(expand_path("pairwise/{group}_merged_DESeq2_strict_shrunk.tsv"),
               group=list(COMPS_BY_GROUP))


rule prepare_reads:
    input:
        lambda wc: SAMPLES[wc.sample]["reads"]
    output:
        temp(expand_path("prepared/{sample}.fastq.gz"))
    shell:
        """
        files=({input})
        # check files for existance
        for f in "${{files[@]}}"; do
            [ -e "$f" ] || {{ echo "ERROR: missing input: $f" >&2; exit 1; }} ;
        done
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
    conda: "chip-seq"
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
             --genomeDir {params.genome} \
             --readFilesCommand zcat \
             --readFilesIn {input.reads} \
             --outSAMtype BAM SortedByCoordinate \
             --outFileNamePrefix {params.prefix} \
             --outFilterMismatchNoverLmax 0.05 \
             --limitBAMsortRAM {params.sort_ram} 
        """

rule htseq_count:
    input:
        bam=expand_path("bams/{sample}Aligned.sortedByCoord.out.bam"), gtf=GTF
    output: "results/counts/{sample}.counts"
    params: stranded=STRANDED
    conda: "rna"
    shell: "htseq-count -f bam -r pos -s {params.stranded} {input.bam} {input.gtf} > {output}"

rule init_gene_column:
    input:
        f"results/counts/{FIRST_SAMPLE}.counts"
    output:
        temp("results/counts/final_counts_genes.txt")
    shell:
        """
        mkdir -p $(dirname {output})
        awk -F'\t' -v OFS='\t' '
            BEGIN {{ print "GeneID" }}
            $1 !~ /^__/ {{ print $1 }}
        ' {input} > {output}
        """

rule add_all_counts:
    input:
        genes="results/counts/final_counts_genes.txt",
        counts=expand("results/counts/{sample}.counts", sample=SAMPLES)
    output:
        "results/counts/final_counts.tsv"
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

rule run_deseq:
    input:
        counts=expand_path("counts/final_counts.tsv")
    output:
        res_strict=expand_path("deseq_strict/{comparison}_DESeq2_strict_results.csv"),
        res_shrunk=expand_path("deseq_strict/{comparison}_DESeq2_strict_shrunk.csv"),
        norm_counts=expand_path("deseq_strict/{comparison}_normalized_counts.csv"),
        done=touch(expand_path("deseq_strict/{comparison}_processed.done"))
    params:
        control_samples=lambda wc: COMPARISONS[wc.comparison]["control"],
        treatment_samples=lambda wc: COMPARISONS[wc.comparison]["treatment"],
        control_name=lambda wc: COMPARISONS[wc.comparison]["control_name"],
        treatment_name=lambda wc: COMPARISONS[wc.comparison]["treatment_name"],
        padj=PADJ,
        log2fc=LFC
    conda: "rna"
    script: "script/deseq_strict.R"

rule merge_deseq_by_cohort:
    input:
        lambda wc: expand(
            expand_path("deseq_strict/{comparison}_DESeq2_strict_shrunk.csv"),
            comparison=COMPS_BY_GROUP[wc.group]
        )
    output:
        expand_path("pairwise/{group}_merged_DESeq2_strict_shrunk.tsv")
    params:
        comps=lambda wc: COMPS_BY_GROUP[wc.group],
        meta=lambda wc: {
            c: {k: COMPARISONS[c][k] for k in
                ("cohort", "cell_line", "control_name", "treatment_name")}
            for c in COMPS_BY_GROUP[wc.group]
        },
    conda: "rna"
    script: "script/merge_by_cohort.py"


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
