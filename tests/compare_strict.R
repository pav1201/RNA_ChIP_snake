# Regression check against the pre-refactor script using existing raw counts.
# Run from the repository root in the existing DESeq2/IHW/apeglm environment.
args <- commandArgs(trailingOnly=TRUE)
if (!length(args) %in% c(4, 5)) {
    stop("Usage: Rscript tests/compare_strict.R OLD.R MATRIX.tsv GTF N_CONTROL [batch1,batch2,...]")
}
samples <- colnames(read.delim(args[2], row.names=1, check.names=FALSE, nrows=1))
n_control <- as.integer(args[4])
stopifnot(n_control >= 2, length(samples) - n_control >= 2)
params <- list(control_samples=head(samples, n_control),
               treatment_samples=tail(samples, length(samples)-n_control),
               batch=if (length(args) == 5) strsplit(args[5], ",", fixed=TRUE)[[1]] else character())
setClass("RegressionSnakemake", slots=c(input="list", output="list", params="list"))
dir <- tempfile("strict-regression-")
dir.create(dir)
run_script <- function(script, input, output, params=list()) {
    env <- new.env()
    env$snakemake <- new("RegressionSnakemake", input=input, output=output, params=params)
    set.seed(42)
    sys.source(script, envir=env)
}
annotation <- file.path(dir, "annotation.tsv")
run_script("script/gene_annotation.R", list(args[3]), list(annotation))
old <- list(table=file.path(dir, "old.csv"), factors=file.path(dir, "old_factors.csv"))
new <- list(table=file.path(dir, "new.csv"), factors=file.path(dir, "new_factors.csv"))
run_script(args[1], list(counts=args[2], gtf=args[3]), old, params)
run_script("script/pairwise_strict.R", list(counts=args[2], annotation=annotation), new, params)
for (name in names(old)) {
    a <- read.csv(old[[name]], check.names=FALSE, na.strings="")
    b <- read.csv(new[[name]], check.names=FALSE, na.strings="")
    stopifnot(isTRUE(all.equal(a, b, tolerance=1e-10)))
}
unlink(dir, recursive=TRUE)
message("PASS: strict results and size factors match the previous script")
