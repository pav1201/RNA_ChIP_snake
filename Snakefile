# Strict independent pairwise RNA-seq analysis.
from pathlib import Path
import csv
import sys
sys.path.insert(0, str(workflow.basedir))
from pairwise_design import read_design

MANIFEST = str(config.get("pairwise_samples", "samples.pairwise.tsv"))
GENOME = str(config["star_index"])
GTF = str(config["gtf"])
BASE = str(config.get("output_dir", "results")).rstrip("/")
OUT = BASE + "/pairwise"
R_ENV = config.get("deseq_env", "rna")
THREADS = int(config.get("star_threads", 16))
MEM = int(config.get("star_mem_mb", 40000))
STRAND = str(config.get("strandedness", "no"))
REUSE = config.get("reuse_pairwise_counts", False)
EXCEL = config.get("pairwise_excel", True)
if not isinstance(REUSE,bool) or not isinstance(EXCEL,bool):
    raise ValueError("reuse_pairwise_counts and pairwise_excel must be booleans")
if STRAND not in {"yes","no","reverse"}:
    raise ValueError("Invalid strandedness")
SAMPLES, PAIRS, COLLECTIONS = read_design(
    MANIFEST, [BASE+"/cohorts/counts",BASE+"/counts"],
    config.get("bulk_reads_dir","data/bulk"), REUSE)

def out(path):
    return OUT + "/" + path
def count_path(sample):
    return SAMPLES[sample]["existing_count"] or out("counts/"+sample+".counts")
def pair_table(pair):
    return out("strict/"+pair+".csv")

wildcard_constraints:
    comparison="|".join(PAIRS),
    collection="|".join(COLLECTIONS)

rule all:
    default_target: True
    input:
        out("comparisons.tsv"),
        [pair_table(p) for p in PAIRS],
        expand(out("strict/{comparison}.size_factors.csv"),comparison=list(PAIRS)),
        expand(out("{collection}.csv"),collection=list(COLLECTIONS)),
        expand(out("tables/{collection}.csv"),collection=list(COLLECTIONS)),
        expand(out("{collection}.xlsx"),collection=list(COLLECTIONS)) if EXCEL else []

rule pairwise_manifest:
    input: MANIFEST
    output: out("comparisons.tsv")
    run:
        with open(output[0],"w",newline="") as f:
            w=csv.writer(f,delimiter="\t",lineterminator="\n")
            w.writerow(["comparison","cohort","numerator","denominator","numerator_samples","denominator_samples","numerator_year","denominator_year","cross_year","collections"])
            for key,p in PAIRS.items():
                years={r["condition"]:r["year"] for r in p["rows"]}
                w.writerow([key,p["cohort"],p["treatment"],p["control"],
                    ";".join(p["treatment_samples"]),";".join(p["control_samples"]),
                    years[p["treatment"]],years[p["control"]],p["cross_year"],
                    ";".join(c for c,ids in COLLECTIONS.items() if key in ids)])

rule pairwise_star:
    input:
        reads=lambda wc: SAMPLES[wc.sample]["fastq"],
        index=[str(Path(GENOME) / x) for x in ("Genome", "SA", "SAindex", "genomeParameters.txt")]
    output:
        bam=out("bams/{sample}Aligned.sortedByCoord.out.bam"),
        metrics=out("bams/{sample}Log.final.out")
    params:
        prefix=out("bams/{sample}"),
        genome=GENOME,
        reader=lambda wc: "zcat" if SAMPLES[wc.sample]["fastq"].endswith(".gz") else "cat"
    threads: THREADS
    resources:
        mem_mb=MEM,
        runtime=360
    conda:
        "envs/star.yaml"
    shell:
        """
        STAR --runThreadN {threads} --genomeDir {params.genome:q} \
            --readFilesCommand {params.reader:q} --readFilesIn {input.reads:q} \
            --outSAMtype BAM SortedByCoordinate --outFileNamePrefix {params.prefix:q} \
            --outFilterMismatchNoverLmax 0.05
        """

rule pairwise_htseq:
    input:
        bam=out("bams/{sample}Aligned.sortedByCoord.out.bam"),
        gtf=GTF
    output:
        out("counts/{sample}.counts")
    params:
        stranded=STRAND
    resources:
        mem_mb=4000,
        runtime=180
    conda:
        "envs/htseq.yaml"
    shell:
        "htseq-count -f bam -r pos -s {params.stranded:q} {input.bam:q} {input.gtf:q} > {output:q}"


rule pairwise_count_matrix:
    input:
        counts=lambda wc: [count_path(s) for s in PAIRS[wc.comparison]["samples"]],
        manifest=MANIFEST
    output: out("matrices/{comparison}.tsv")
    params: samples=lambda wc: PAIRS[wc.comparison]["samples"]
    resources: mem_mb=4000, runtime=30
    script: "script/pairwise_count_matrix.py"

rule gene_annotation:
    input: GTF
    output: out("gene_annotation.tsv")
    resources: mem_mb=2000, runtime=30
    conda: R_ENV
    script: "script/gene_annotation.R"

rule pairwise_strict:
    input:
        counts=out("matrices/{comparison}.tsv"),
        manifest=MANIFEST,
        annotation=out("gene_annotation.tsv")
    output:
        table=out("strict/{comparison}.csv"),
        factors=out("strict/{comparison}.size_factors.csv")
    params:
        control_samples=lambda wc: PAIRS[wc.comparison]["control_samples"],
        treatment_samples=lambda wc: PAIRS[wc.comparison]["treatment_samples"],
        batch=lambda wc: PAIRS[wc.comparison]["batch"]
    threads: 1
    resources: mem_mb=12000, runtime=120
    conda: R_ENV
    script: "script/pairwise_strict.R"

rule pairwise_aggregate:
    input: tables=lambda wc: [pair_table(p) for p in COLLECTIONS[wc.collection]]
    output: out("{collection}.csv")
    params: comparisons=lambda wc: COLLECTIONS[wc.collection]
    resources: mem_mb=4000, runtime=60
    script: "script/pairwise_aggregate.py"

rule pairwise_report:
    input: out("{collection}.csv")
    output: out("tables/{collection}.csv")
    resources: mem_mb=4000, runtime=60
    script: "script/pairwise_excel.py"

rule pairwise_excel:
    input: out("tables/{collection}.csv")
    output: out("{collection}.xlsx")
    resources: mem_mb=4000, runtime=120
    conda: "envs/pairwise_excel.yaml"
    script: "script/pairwise_excel.py"
