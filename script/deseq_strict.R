library(DESeq2)
library(apeglm)
library(IHW)

control_samples   <- as.character(unlist(snakemake@params[["control_samples"]]))
treatment_samples <- as.character(unlist(snakemake@params[["treatment_samples"]]))
control_name      <- snakemake@params[["control_name"]]
treatment_name    <- snakemake@params[["treatment_name"]]
comparison_name   <- snakemake@wildcards[["comparison"]]

message(sprintf("=== STRICT DESeq2 analysis: %s vs %s ===", treatment_name, control_name))


counts_data <- read.table(snakemake@input[["counts"]],
                          header = TRUE, row.names = 1,
                          sep = "\t", check.names = FALSE)

samples_to_use <- c(control_samples, treatment_samples)
stopifnot(!anyDuplicated(samples_to_use), all(samples_to_use %in% colnames(counts_data)))
counts_filtered <- counts_data[, samples_to_use, drop = FALSE]

condition <- factor(c(rep(control_name, length(control_samples)),
                      rep(treatment_name, length(treatment_samples))),
                    levels = c(control_name, treatment_name))
colData <- data.frame(row.names = samples_to_use, condition = condition)

dds <- DESeqDataSetFromMatrix(countData = counts_filtered,
                              colData   = colData,
                              design    = ~ condition)


smallest_group_size <- min(length(control_samples), length(treatment_samples))
message(sprintf("Filtering: keeping genes with >= 10 counts in at least %d samples",
                smallest_group_size))

keep <- rowSums(counts(dds) >= 10) >= smallest_group_size
dds_filtered <- dds[keep, ]
message(sprintf("Genes after filtering: %d (from %d)", sum(keep), nrow(dds)))

dds_filtered <- DESeq(dds_filtered)

alpha <- snakemake@params[["padj"]]
lfc <- snakemake@params[["log2fc"]]

res_strict <- results(
    dds_filtered,
    lfcThreshold = lfc,
    altHypothesis = "greaterAbs",
    filterFun = ihw,
    alpha = alpha
)

message(sprintf("Significant genes (strict, IHW): %d",
                sum(res_strict$padj < 0.01, na.rm = TRUE)))

res_strict_df <- as.data.frame(res_strict)
res_strict_df$ensembl_id <- gsub("\\.\\d+$", "", rownames(res_strict_df))
write.csv(res_strict_df, snakemake@output[["res_strict"]], row.names = FALSE)


coef_name <- make.names(paste0("condition_", treatment_name, "_vs_", control_name))
stopifnot(coef_name %in% resultsNames(dds_filtered))
message(sprintf("Applying apeglm shrinkage for coef: %s", coef_name))

res_shrunk <- lfcShrink(dds_filtered,
                        coef = coef_name,
                        type = "apeglm",
                        res = res_strict)

res_shrunk_df <- as.data.frame(res_shrunk)
res_shrunk_df$ensembl_id <- gsub("\\.\\d+$", "", rownames(res_shrunk_df))
write.csv(res_shrunk_df, snakemake@output[["res_shrunk"]], row.names = FALSE)


norm_counts <- counts(dds_filtered, normalized = TRUE)
colnames(norm_counts) <- paste0("norm_", colnames(norm_counts))

norm_counts_df <- as.data.frame(norm_counts)
norm_counts_df$ensembl_id <- gsub("\\.\\d+$", "", rownames(norm_counts_df))
write.csv(norm_counts_df, snakemake@output[["norm_counts"]], row.names = FALSE)

message("DESeq2 strict analysis complete.")