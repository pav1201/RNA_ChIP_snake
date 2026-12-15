"""Merge raw HTSeq counts by exact gene ID, rejecting differing gene sets."""
import csv
from pathlib import Path

def read_counts(path):
    result = {}
    with open(path, newline="") as f:
        for gene, value in csv.reader(f, delimiter="\t"):
            if gene.startswith("__"):
                continue
            if gene in result:
                raise ValueError(f"Duplicate gene {gene} in {path}")
            value = int(value)
            if value < 0:
                raise ValueError(f"Negative count in {path}")
            result[gene] = value
    if not result:
        raise ValueError(f"No gene counts: {path}")
    return result

def combine(paths, samples, output):
    if len(paths) != len(samples) or not paths:
        raise ValueError("Mismatch between count inputs and sample labels")
    tables = [read_counts(path) for path in paths]
    gene_set = set(tables[0])
    genes = sorted(gene_set)
    for path, table in zip(paths, tables):
        if set(table) != gene_set:
            raise ValueError(f"Different gene ID sets: {path}. Recount with the same GTF.")
    Path(output).parent.mkdir(parents=True, exist_ok=True)
    with open(output, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["GeneID"] + list(samples))
        for gene in genes:
            writer.writerow([gene] + [table[gene] for table in tables])

if "snakemake" in globals():
    combine(list(snakemake.input.counts), list(snakemake.params.samples), snakemake.output[0])
