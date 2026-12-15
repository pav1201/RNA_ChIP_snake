# RNA_ChIP_snake

Configurable Snakemake workflow for single-end human bulk RNA-seq:
FASTQ → STAR → HTSeq-count → independent pairwise DESeq2 contrasts, with
optional CPM-normalized bigWigs for ChIP-seq visualization.

## Quick start

Requirements: Linux, Conda, Snakemake 8+, an existing STAR index and
a matching human GTF. Use the same assembly and annotation release for all
samples (original analysis: hg38 / GENCODE v46 basic). References are not
downloaded or built by the workflow.

```bash
git clone https://github.com/poandrej23-netizen/RNA_ChIP_snake.git
cd RNA_ChIP_snake
snakemake --configfile config.yaml --use-conda
```

## Configuration

| Key | Meaning | Default |
|---|---|---|
| `samples` | Sample sheet (TSV) | required |
| `star_index` | Directory containing a STAR index | required |
| `gtf` | Matching GTF annotation | required |
| `output_dir` | Output root | `results` |
| `star_threads` | Threads per STAR job | 16 |
| `star_mem_mb` | Scheduler memory reservation per STAR job (MB) | 40000 |
| `strandedness` | HTSeq strandedness: `no`, `yes`, `reverse` | `no` |
| `padj` | Basic GO input gene adjusted p-value cutoff | 0.05 |
| `log2fc` | Basic GO input gene absolute log2 fold-change cutoff | 1 |

Paths may be absolute or relative to the working directory.


## Sample sheet

One row per biological sample:

| Column | Meaning |
|---|---|
| `cohort` | Grouping key, e.g. `HEK_2016`, `Caki` |
| `cell_line` | Cell line, e.g. `HEK293`, `Caki-1` |
| `condition` | Genotype/treatment, e.g. `WT`, `K42R` |
| `year` | Sequencing year |
| `sample` | Unique sample ID; must equal the counts-file column name |
| `display` | Short label used in plots |
| `fastq` | One path, or several `;`-separated technical parts of the **same** library |
| `reuse_count_id` | Reserved for reusing precomputed counts (not yet implemented) |


## Outputs

Per contrast `{cohort}_{cell}_{treatment}_vs_{control}` under
`results/deseq_strict/`:

- `{comparison}_DESeq2_strict_results.csv` — strict Wald test
  (`lfcThreshold=1`, `greaterAbs`, IHW, `alpha=0.01`)
- `{comparison}_DESeq2_strict_shrunk.csv` — same table with apeglm-shrunk LFC
- `{comparison}_normalized_counts.csv` — size-factor-normalized counts
- `{comparison}_processed.done` — completion marker

Once: `results/counts/final_counts.tsv` (merged HTSeq counts, `__*`
summary rows excluded).

Optional: `snakemake coverage` writes `results/wigs/samples/{sample}.CPM.bw`
and `results/wigs/groups/{group}.CPM.bw`. CPM tracks are unstranded and
averaged across replicates; visualization only, not for testing.