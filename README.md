# RNA_ChIP_snake

Single-end human RNA-seq with STAR, HTSeq-count and independent strict DESeq2
contrasts. This is the only supported workflow; no cohort-wide normalization
is performed. Earlier workflows remain available in Git history.

`Snakefile` is the canonical entry point. `Snakefile.cohorts` includes the same
workflow for compatibility with existing launch commands.

| Cohort | Conditions (biological replicates) | Sequencing years | Pairs |
|---|---|---|---:|
| HEK_2016 | WT old (3), K42R (3), Kaiso KO (3) | 2016 | 3 |
| HEK_2025 | WT (3), TRIM28 KO (3) | 2025 | 1 |
| Caki | WT (3), TRIM28 KO (3), DKO (3), E535 (3), K42R (4), Kaiso KO (3) | WT/Kaiso KO 2019; E535 2021; other 2023 | 15 |

34 biological samples, 19 unique contrasts (3 HEK 2016, 1 HEK 2025, 15 Caki). All unordered pairs within each cohort;
no cross-year HEK pairs and no cross-cell-line comparisons. Positive log2FC means
higher expression in the numerator (before _vs_; denominator follows).
Caki Kaiso KO replicate 1 is deliberately excluded, replicates 2–4 retained.
Caki E535 clones 4/7/33 and DKO clones 1/4/6 are independent biological replicates.
Caki K42R has four biological replicates (no downsampling).

## Setup

Requirements: Snakemake 8/9, STAR, HTSeq-count, matching STAR index/GTF (hg38
GENCODE v46 basic in the original experiment), and an existing R environment
that loads **DESeq2, IHW and apeglm**. Verify the library strandedness and
single-end FASTQs before running. The workflow does not download the reference
or install R packages itself; FastQC is not part of this pairwise workflow.

```bash
cp config.example.yaml config.yaml
cp samples.pairwise.example.tsv samples.pairwise.tsv
# Edit the config and manifest to match your local files.
conda activate snakemake
export PATH="$(conda info --base)/bin:$PATH"
export SLURM_EXPORT_ENV=ALL
```

All input paths are relative to the Snakemake working directory unless absolute.
The manifest's `{bulk}` placeholder is expanded using `bulk_reads_dir`.
An optional `batch` column must be complete within each comparison.
Existing manifests with the former `display` column still work.

Before submitting jobs, check the intended **already installed** R environment:

```bash
conda run -n rna Rscript --vanilla -e 'library(DESeq2); library(IHW); library(apeglm)'
```

If that check fails, use the existing environment which contains all three
packages. For an existing Snakemake Conda prefix, check it with
`conda run -p /path/to/existing/env Rscript --vanilla -e 'library(DESeq2); library(IHW); library(apeglm)'`.
Set `deseq_env` to an existing named environment or its absolute prefix in your
local config (or `--config deseq_env=/path/to/existing/env`). Do not install
or substitute packages if your server cannot reach Conda/Bioconductor.
The optional `envs/pairwise_strict.yaml` is for new installations only.

### Launch

```bash
# Dry run
snakemake --configfile config.yaml --use-conda --cores 16 -n \
  --config bulk_reads_dir=/path/to/bulk

# SLURM (adjust partition and resource limits to the cluster)
snakemake --configfile config.yaml --use-conda --executor slurm --jobs 5 --cores 16 \
  --default-resources slurm_partition=YOUR_CPU_PARTITION mem_mb=4000 runtime=120 \
  --latency-wait 120 --rerun-incomplete --config bulk_reads_dir=/path/to/bulk
```

The previous `-s Snakefile.cohorts` argument is still accepted. Existing
`config.yaml`, `samples.pairwise.tsv`, BAMs and raw counts remain compatible.
Results are written under `results/pairwise/` by default. Local inputs and
production results are not committed.

| Config key | Meaning |
|---|---|
| `star_index`, `gtf` | Matching genome index and annotation |
| `pairwise_samples`, `bulk_reads_dir` | Sample manifest and bulk FASTQ root |
| `output_dir` | Results root (default results) |
| `star_threads`, `star_mem_mb` | Alignment resources |
| `strandedness` | HTSeq strandedness: no, yes or reverse |
| `deseq_env` | Existing Conda environment with the strict R packages |
| `reuse_pairwise_counts` | Reuse verified raw counts (default false) |
| `pairwise_excel` | Export Excel (default true); false requires only CSV tools |

If existing raw HTSeq counts have verified matching sample identities, STAR
parameters, strandedness and GTF, add `reuse_pairwise_counts=True` to
`--config`. It searches the exact reuse_count_id in the historical
`results/cohorts/counts` and `results/counts` directories, in that order.
This does not run either historical workflow or reuse normalized data.
STAR and HTSeq run once for each sample without reused counts.
If Excel package installation fails, use `pairwise_excel=False` and convert in
Colab; CSV reports need only the Python standard library.

## Statistical mechanics

For **each pair** independently:
1. Merge only its 6 or 7 raw count files by exact versioned gene IDs; discard HTSeq
   summary rows. Reject different gene sets.
2. Retain genes with >=10 counts in at least min(n_control,n_treatment) samples.
3. Construct a new DESeqDataSet with design ~condition; fit DESeq2 on retained genes
   only, estimating size factors/dispersion from this pair. No overall normalization,
   common dispersions, VST, or post-hoc recentering.
4. Wald threshold test: lfcThreshold=1, altHypothesis="greaterAbs",
   filterFun=ihw, alpha=0.01, with explicit numerator/denominator.
5. Apply apeglm shrinkage to the condition coefficient using the original threshold-test result. Strict Up/Down: padj < 0.01 and shrunk LFC > 1 / < -1.
   Raw LFC/SE, shrunk LFC/SE and threshold-test stat/pvalue/padj all retained.
6. Export DESeq2 normalized counts for each sample (raw/size factor) and size factors
   from this pair. Full gene list retained: prefiltered genes have blank numerical
   results and status Filtered; retained genes with unavailable inference are
   Not_tested; tested nonsignificant genes are NS.

Only a separate optional, fully specified and identifiable batch covariate is
included if present. The year column is metadata, never automatically used as a
batch term: sequencing year is perfectly confounded with condition in 11 Caki
contrasts. A year coefficient cannot remove this confounding. Those contrasts
are requested descriptive comparisons, not clean estimates of genotype effects.
Same-year contrasts can have other batch/clone/library confounders as well.
Pairwise FDR is not a global 19-contrast FDR.

## Outputs

```text
results/pairwise/
  comparisons.tsv
  gene_annotation.tsv  # mapping extracted once from the same GTF
  strict/<comparison>.csv
  strict/<comparison>.size_factors.csv
  matrices/<comparison>.tsv
  counts/<sample>.counts
  bams/<sample>Aligned.sortedByCoord.out.bam
  tables/<collection>.csv  # clean presentation CSVs
  all_HEK_2016.csv / .xlsx
  all_HEK_2025.csv / .xlsx
  all_Caki.csv / .xlsx
  Caki_DKO_vs_TRIM_KO.csv / .xlsx
```

The four root CSV aggregates are machine-readable wide tables keyed by GeneID, ENSEMBL and SYMBOL.
Every other header has a contrast prefix, e.g.
`Caki_DKO_vs_TRIM28_KO__norm_Caki_DKO_cl1` and
`Caki_DKO_vs_TRIM28_KO__padj`. A WT sample may have different normalized values
in different contrasts, as it should. The DKO/TRIM28 aggregate copies its exact
existing strict pair results (no refit). The gene order and metadata must match
across pair files, or aggregation fails. No gene statistics are averaged.

Clean presentation CSVs are additionally written to `results/pairwise/tables/` (no additional packages needed). The root XLSX files, when enabled, use the same clean layout: `ENSEMBL`, `SYMBOL`, normalized sample columns, then six metrics per contrast (`baseMean`, `log2FoldChange`, `lfcSE`, `stat`, `pvalue`, `padj`). Sample columns use a contrast suffix, e.g. `WT_1__trim28_ko_vs_wt` (no shared normalization). Displayed LFC is the apeglm-shrunk estimate; lfcSE is the uncertainty reported by apeglm (posterior SD), while stat, pvalue and padj remain the original strict threshold-test values. Raw LFC/SE, filter and status remain available in the machine CSV and are excluded from presentation tables. No fills, no technical flags, blank missing values. Colab creates these clean CSV/XLSX pairs from the unchanged machine-readable CSV inputs. To regenerate presentation CSVs from existing machine CSVs without Snakemake or any new packages:

```bash
for name in all_HEK_2016 all_HEK_2025 all_Caki Caki_DKO_vs_TRIM_KO; do
  python script/pairwise_excel.py "results/pairwise/$name.csv" "results/pairwise/tables/$name.csv"
done
```

## Colab post-analysis

[Open RNA_pairwise_GO_KEGG.ipynb](https://colab.research.google.com/github/poandrej23-netizen/RNA_ChIP_snake/blob/main/notebooks/RNA_pairwise_GO_KEGG.ipynb).
Upload the four **new** CSVs from results/pairwise directly to /content.
Run all cells. The notebook installs missing Python libraries in Colab only, validates the
new schema, exports XLSX, and plots pair-specific PCA, sample correlations,
volcano/MA and heatmaps. There is no cohort-wide PCA on incompatible normalized data.
The DKO/TRIM28 standalone table is checked against all_Caki and not tested twice.

GO BP/MF/CC (Enrichr 2023) and human KEGG 2021 are downloaded/cached as GMT.
ORA is calculated locally for strict Up and Down lists separately: contrast-specific
tested, uniquely mapped and annotated genes as background, hypergeometric test
and BH correction within each library/direction/contrast; default ORA FDR < 0.05.
Up to 152 analysis slots (19 x 4 x 2), with empty lists recorded rather than
fabricated enrichment. Dot plots and gene–term membership networks use significant
terms. All results and exact GMT snapshots are packaged into a ZIP.

PCA uses scikit-learn on log2(pair-local normalized counts + 1), with the
500 most variable retained genes and no additional scaling. ORA uses SciPy's
hypergeometric tail and Benjamini–Hochberg correction. PNG/PDF and gene–term
networks are enabled by default; PDF and networks can be disabled in settings.
The notebook is self-contained. After changing design or export code, regenerate
its embedded cells with `python script/sync_notebook.py` (no network required).

## Tests

```bash
python script/sync_notebook.py --check
python tests/test_pairwise.py
python tests/test_pairwise_notebook.py
```

The tests use synthetic counts and local GMT fixtures; no real sequencing data
or web requests. The notebook tests require the Colab Python packages.
For R numerical regression on the server, compare a pre-refactor script with
the current script using the same raw count matrix and package versions:

```bash
git show 645767877897f858a1ff93e2d1966c1a797d7f8c:script/pairwise_strict.R > /tmp/previous_pairwise_strict.R
# Activate the existing strict R environment before running.
# Fourth argument is the number of control columns (the matrix is control first).
Rscript --vanilla tests/compare_strict.R /tmp/previous_pairwise_strict.R \
  results/pairwise/matrices/HEK_2025_TRIM28_KO_vs_WT.tsv /path/to/annotation.gtf 3
```

This tests the complete output table and size factors with the same RNG seed;
it does not run STAR or HTSeq. For comparisons with batch covariates, supply an
additional comma-separated argument with batch labels in count matrix column
order. The refactor changes the GTF mapping location, not the strict DESeq2
fit. Numerical R/SLURM equivalence still needs testing in the lab environment.
