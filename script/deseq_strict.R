library(DESeq2)
library(apeglm)
library(IHW)
library(ggplot2)
library(dplyr)
library(clusterProfiler)
library(enrichplot)
library(org.Hs.eg.db)
library(FactoMineR)
library(factoextra)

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
                              design    = model)


smallest_group_size <- min(length(control_samples), length(treatment_samples))
message(sprintf("Filtering: keeping genes with >= 10 counts in at least %d samples",
                smallest_group_size))

keep <- rowSums(counts(dds) >= 10) >= smallest_group_size
dds_filtered <- dds[keep, ]
message(sprintf("Genes after filtering: %d (from %d)", sum(keep), nrow(dds)))

dds_filtered <- DESeq(dds_filtered)


res_strict <- results(dds_filtered,
                      lfcThreshold = 1,
                      altHypothesis = "greaterAbs",
                      filterFun = ihw,
                      alpha = 0.01)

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

message("Generating PCA plot...")
pca_data <- t(norm_counts)
pca_data_log <- log2(pca_data + 1)
pca_data_log <- pca_data_log[, apply(pca_data_log, 2, var) > 0]

pca_res <- PCA(pca_data_log, scale.unit = TRUE, ncp = 5, graph = FALSE)

pdf(snakemake@output[["pca_plot"]], width = 10, height = 8)
print(fviz_pca_ind(pca_res,
             geom.ind = "point",
             col.ind = colData$condition,
             palette = c("#2196F3", "#F44336"),
             addEllipses = FALSE,
             mean.point = FALSE,
             label = "all",
             legend.title = "Group",
             title = sprintf("PCA (strict): %s vs %s", treatment_name, control_name),
             repel = TRUE))
dev.off()
message("PCA plot saved")

volcano_df <- res_shrunk_df %>%
    filter(!is.na(padj)) %>%
    mutate(significance = case_when(
        padj < 0.01 & log2FoldChange > 1 ~ "Up",
        padj < 0.01 & log2FoldChange < -1 ~ "Down",
        TRUE ~ "Not Sig"
    ))

pdf(snakemake@output[["volcano_plot"]], width = 10, height = 8)
print(ggplot(volcano_df, aes(x = log2FoldChange, y = -log10(padj))) +
    geom_point(aes(color = significance), alpha = 0.6, size = 2) +
    scale_color_manual(values = c("Up" = "#F44336", "Down" = "#2196F3", "Not Sig" = "gray70")) +
    geom_hline(yintercept = -log10(0.01), linetype = "dashed", color = "black") +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black") +
    labs(title = sprintf("Volcano Plot (strict): %s vs %s", treatment_name, control_name),
         x = "log2 Fold Change (shrunk)",
         y = "-log10(padj)",
         color = "Significance") +
    theme_minimal(base_size = 14) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold")))
dev.off()
message("Volcano plot saved")


background_genes <- unique(res_shrunk_df$ensembl_id[!is.na(res_shrunk_df$padj)])

# Строгие пороги padj < 0.01, |shrunk LFC| > 1
up_genes_strict <- res_shrunk_df %>%
    filter(!is.na(padj),
           padj < 0.01,
           log2FoldChange > 1) %>%
    pull(ensembl_id) %>%
    unique()

down_genes_strict <- res_shrunk_df %>%
    filter(!is.na(padj),
           padj < 0.01,
           log2FoldChange < -1) %>%
    pull(ensembl_id) %>%
    unique()

message(sprintf("Background genes for GO (strict): %d", length(background_genes)))
message(sprintf("Up-regulated genes (strict): %d", length(up_genes_strict)))
message(sprintf("Down-regulated genes (strict): %d", length(down_genes_strict)))
run_and_save_go <- function(genes, direction, output_csv, output_pdf) {
    if (length(genes) == 0) {
        message(sprintf("No significant %s genes (strict). Skipping GO enrichment.", direction))
        write.csv(data.frame(), output_csv, row.names = FALSE)
        pdf(output_pdf)
        plot.new()
        text(0.5, 0.5, sprintf("No significant %s genes (strict)\nfor GO enrichment", direction),
             cex = 1.2, col = "gray40")
        dev.off()
        return(invisible(NULL))
    }

    message(sprintf("Running GO enrichment for %s genes (strict)...", direction))
    ego <- enrichGO(gene          = genes,
                    universe      = background_genes,
                    OrgDb         = org.Hs.eg.db,
                    keyType       = "ENSEMBL",
                    ont           = "ALL",
                    pAdjustMethod = "BH",
                    pvalueCutoff  = 0.05,
                    qvalueCutoff  = 0.2,
                    readable      = FALSE)

    ego_df <- if (is.null(ego)) data.frame() else as.data.frame(ego)
    write.csv(ego_df, output_csv, row.names = FALSE)

    if (nrow(ego_df) > 0) {
        title_text <- sprintf("GO (strict): %s in %s vs %s",
                              direction, treatment_name, control_name)
        p <- dotplot(ego, showCategory = 10, title = title_text)
        ggsave(filename = output_pdf, plot = p, device = "pdf",
               width = 8, height = 10, units = "in", dpi = 300)
        message(sprintf("GO plot saved: %d terms", nrow(ego_df)))
    } else {
        message(sprintf("No significant GO terms for %s genes (strict).", direction))
        pdf(output_pdf)
        plot.new()
        text(0.5, 0.5, "No significant GO terms found (strict)",
             cex = 1.2, col = "gray40")
        dev.off()
    }
}


run_and_save_go(up_genes_strict,   "Upregulated",
                snakemake@output[["go_up"]],   snakemake@output[["plot_up"]])
run_and_save_go(down_genes_strict, "Downregulated",
                snakemake@output[["go_down"]], snakemake@output[["plot_down"]])


