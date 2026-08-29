# Differential expression analysis: WT drought vs WT water

# Packages used in this script. Installation is kept outside the analysis itself.
required_packages <- c(
  "DESeq2", "ggplot2", "ggrepel", "org.At.tair.db",
  "AnnotationDbi", "clusterProfiler", "enrichplot",
  "pheatmap", "apeglm"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0) {
  stop(
    "Missing package(s): ",
    paste(missing_packages, collapse = ", "),
    ". Install them before running this script."
  )
}

library(DESeq2)
library(ggplot2)
library(ggrepel)
library(org.At.tair.db)
library(AnnotationDbi)
library(clusterProfiler)

# Create the output directory before writing any files.
dir.create("results", showWarnings = FALSE)

# -----------------------------------------------------------------------------
# 1. Read counts and metadata
# -----------------------------------------------------------------------------

count_table <- read.delim(
  "counts/gene_counts.txt",
  comment.char = "#",
  check.names = FALSE
)

metadata <- read.csv("metadata/metadata.csv")

# featureCounts uses the first six columns for gene annotation.
count_matrix <- count_table[, 7:ncol(count_table)]
rownames(count_matrix) <- count_table$Geneid

# Keep only SRR accessions as sample names.
colnames(count_matrix) <- sub("alignment/", "", colnames(count_matrix))
colnames(count_matrix) <- sub("\\.sorted\\.bam$", "", colnames(count_matrix))

# Match the metadata order to the count matrix.
metadata_index <- match(colnames(count_matrix), metadata$SRR)
stopifnot(!anyNA(metadata_index))
metadata <- metadata[metadata_index, ]
stopifnot(all(metadata$SRR == colnames(count_matrix)))
rownames(metadata) <- metadata$SRR

metadata$condition <- factor(
  metadata$condition,
  levels = c("water", "drought")
)
stopifnot(!anyNA(metadata$condition))

# -----------------------------------------------------------------------------
# 2. Build the DESeq2 dataset and filter low-count genes
# -----------------------------------------------------------------------------

dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = metadata,
  design = ~ condition
)

# Keep genes with at least 10 reads in at least 3 samples.
keep <- rowSums(DESeq2::counts(dds) >= 10) >= 3
dds_filtered <- dds[keep, ]

# Fit the DESeq2 model once. The same fitted object is used for all tests below.
dds_filtered <- DESeq(dds_filtered)

# -----------------------------------------------------------------------------
# 3. Differential expression tests
# -----------------------------------------------------------------------------

# Standard test: is the expression change different from zero?
res <- DESeq2::results(
  dds_filtered,
  contrast = c("condition", "drought", "water"),
  alpha = 0.05
)

sig <- res[
  !is.na(res$padj) & res$padj < 0.05,
]

# Exploratory effect-size filter applied after the standard test.
effect_filter <- !is.na(res$padj) &
  res$padj < 0.05 &
  abs(res$log2FoldChange) >= 1

effect_res <- res[effect_filter, ]
effect_up <- effect_res[effect_res$log2FoldChange > 0, ]
effect_down <- effect_res[effect_res$log2FoldChange < 0, ]

# Stricter test: is there statistical evidence that |log2FC| is greater than 1?
res_lfc <- DESeq2::results(
  dds_filtered,
  contrast = c("condition", "drought", "water"),
  lfcThreshold = 1,
  altHypothesis = "greaterAbs",
  alpha = 0.05
)

lfc_sig <- res_lfc[
  !is.na(res_lfc$padj) & res_lfc$padj < 0.05,
]

lfc_up <- lfc_sig[lfc_sig$log2FoldChange > 0, ]
lfc_down <- lfc_sig[lfc_sig$log2FoldChange < 0, ]

# -----------------------------------------------------------------------------
# 4. Shrink log2 fold changes for ranking and visualization
# -----------------------------------------------------------------------------

coef_name <- "condition_drought_vs_water"
stopifnot(coef_name %in% DESeq2::resultsNames(dds_filtered))

res_shrunk <- DESeq2::lfcShrink(
  dds_filtered,
  coef = coef_name,
  type = "apeglm"
)

# -----------------------------------------------------------------------------
# 5. Save differential-expression tables
# -----------------------------------------------------------------------------

# Add TAIR IDs as an ordinary column so the CSV files are easier to reuse.
result_to_df <- function(x) {
  out <- as.data.frame(x)
  out$TAIR <- rownames(out)
  out[, c("TAIR", setdiff(colnames(out), "TAIR"))]
}

all_df <- result_to_df(res)
sig_df <- result_to_df(sig)
effect_df <- result_to_df(effect_res)
lfc_all_df <- result_to_df(res_lfc)
lfc_sig_df <- result_to_df(lfc_sig)
lfc_up_df <- result_to_df(lfc_up)
lfc_down_df <- result_to_df(lfc_down)

# Add Arabidopsis annotations to the exploratory effect-size-filtered set.
effect_df$SYMBOL <- AnnotationDbi::mapIds(
  org.At.tair.db,
  keys = effect_df$TAIR,
  column = "SYMBOL",
  keytype = "TAIR",
  multiVals = "first"
)

effect_df$GENENAME <- AnnotationDbi::mapIds(
  org.At.tair.db,
  keys = effect_df$TAIR,
  column = "GENENAME",
  keytype = "TAIR",
  multiVals = "first"
)

# Put the annotation columns near the front.
effect_df <- effect_df[, c(
  "TAIR", "SYMBOL", "GENENAME",
  setdiff(colnames(effect_df), c("TAIR", "SYMBOL", "GENENAME"))
)]

effect_up_df <- effect_df[effect_df$log2FoldChange > 0, ]
effect_up_df <- effect_up_df[
  order(effect_up_df$log2FoldChange, decreasing = TRUE),
]

effect_down_df <- effect_df[effect_df$log2FoldChange < 0, ]
effect_down_df <- effect_down_df[
  order(effect_down_df$log2FoldChange),
]

write.csv(all_df, "results/deseq2_all_results.csv", row.names = FALSE)
write.csv(sig_df, "results/deseq2_significant.csv", row.names = FALSE)
write.csv(effect_df, "results/deseq2_strong_DEGs.csv", row.names = FALSE)
write.csv(effect_up_df, "results/deseq2_upregulated.csv", row.names = FALSE)
write.csv(effect_down_df, "results/deseq2_downregulated.csv", row.names = FALSE)

write.csv(
  lfc_all_df,
  "results/deseq2_lfcThreshold1_all.csv",
  row.names = FALSE
)
write.csv(
  lfc_sig_df,
  "results/deseq2_lfcThreshold1_significant.csv",
  row.names = FALSE
)
write.csv(
  lfc_up_df,
  "results/deseq2_lfcThreshold1_upregulated.csv",
  row.names = FALSE
)
write.csv(
  lfc_down_df,
  "results/deseq2_lfcThreshold1_downregulated.csv",
  row.names = FALSE
)

# -----------------------------------------------------------------------------
# 6. PCA and sample-to-sample distances
# -----------------------------------------------------------------------------

vsd <- DESeq2::vst(dds_filtered, blind = FALSE)

pca_data <- DESeq2::plotPCA(
  vsd,
  intgroup = "condition",
  returnData = TRUE
)

percent_var <- round(100 * attr(pca_data, "percentVar"))
pca_data$sample_label <- metadata$sample[
  match(rownames(pca_data), metadata$SRR)
]

# A fixed seed keeps the repel-label positions reproducible across runs.
pca_plot <- ggplot2::ggplot(
  pca_data,
  ggplot2::aes(
    x = PC1,
    y = PC2,
    color = condition,
    label = sample_label
  )
) +
  ggplot2::geom_point(size = 3) +
  ggrepel::geom_text_repel(seed = 123) +
  ggplot2::labs(
    title = "PCA: Drought vs Water",
    x = paste0("PC1 (", percent_var[1], "% variance)"),
    y = paste0("PC2 (", percent_var[2], "% variance)")
  ) +
  ggplot2::theme_classic()

ggplot2::ggsave(
  "results/PCA_drought_vs_water.png",
  plot = pca_plot,
  width = 7,
  height = 5,
  dpi = 300
)

sample_dists <- dist(t(SummarizedExperiment::assay(vsd)))
sample_dist_matrix <- as.matrix(sample_dists)

sample_names <- metadata$sample
names(sample_names) <- metadata$SRR

rownames(sample_dist_matrix) <- sample_names[rownames(sample_dist_matrix)]
colnames(sample_dist_matrix) <- sample_names[colnames(sample_dist_matrix)]

png(
  "results/sample_distance_heatmap.png",
  width = 1800,
  height = 1600,
  res = 250
)
pheatmap::pheatmap(sample_dist_matrix)
dev.off()

# -----------------------------------------------------------------------------
# 7. Heatmap of representative DEGs
# -----------------------------------------------------------------------------

# Keep the original exploratory definition here for continuity with Phase 1.
effect_ordered <- effect_res[order(effect_res$padj), ]
top_genes <- head(rownames(effect_ordered), 30)
heat_mat <- SummarizedExperiment::assay(vsd)[top_genes, ]
colnames(heat_mat) <- sample_names[colnames(heat_mat)]

png(
  "results/top30_DEG_heatmap.png",
  width = 1800,
  height = 1600,
  res = 250
)
pheatmap::pheatmap(heat_mat, scale = "row")
dev.off()

# -----------------------------------------------------------------------------
# 8. Drought marker genes
# -----------------------------------------------------------------------------

stress_ids <- c(
  RD22 = "AT5G25610",
  RAB18 = "AT5G66400",
  RD26 = "AT4G27410"
)

# Fail loudly if a marker was removed during filtering or is missing from the result.
missing_markers <- setdiff(unname(stress_ids), rownames(res))
if (length(missing_markers) > 0) {
  stop(
    "Missing drought marker(s): ",
    paste(missing_markers, collapse = ", ")
  )
}

stress_results <- as.data.frame(
  res[unname(stress_ids), c("baseMean", "log2FoldChange", "padj")]
)
stress_results$SYMBOL <- names(stress_ids)
stress_results$TAIR <- unname(stress_ids)
stress_results <- stress_results[, c(
  "SYMBOL", "TAIR", "baseMean", "log2FoldChange", "padj"
)]

write.csv(
  stress_results,
  "results/drought_marker_results.csv",
  row.names = FALSE
)

plot_marker <- function(gene_id, gene_name, output_file) {
  marker_data <- DESeq2::plotCounts(
    dds_filtered,
    gene = gene_id,
    intgroup = "condition",
    returnData = TRUE
  )

  marker_plot <- ggplot2::ggplot(
    marker_data,
    ggplot2::aes(x = condition, y = count)
  ) +
    ggplot2::geom_point(size = 3) +
    ggplot2::labs(
      title = gene_name,
      x = "Condition",
      y = "Normalized count"
    ) +
    ggplot2::theme_classic()

  ggplot2::ggsave(
    output_file,
    plot = marker_plot,
    width = 5,
    height = 4,
    dpi = 300
  )
}

plot_marker("AT5G25610", "RD22", "results/RD22_expression.png")
plot_marker("AT5G66400", "RAB18", "results/RAB18_expression.png")
plot_marker("AT4G27410", "RD26", "results/RD26_expression.png")

# -----------------------------------------------------------------------------
# 9. GO Biological Process enrichment
# -----------------------------------------------------------------------------

background_genes <- rownames(dds_filtered)

# Exploratory GO analysis from the post-hoc effect-size-filtered set.
go_up <- clusterProfiler::enrichGO(
  gene = rownames(effect_up),
  universe = background_genes,
  OrgDb = org.At.tair.db,
  keyType = "TAIR",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)

go_down <- clusterProfiler::enrichGO(
  gene = rownames(effect_down),
  universe = background_genes,
  OrgDb = org.At.tair.db,
  keyType = "TAIR",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)

write.csv(
  as.data.frame(go_up),
  "results/GO_upregulated_BP.csv",
  row.names = FALSE
)
write.csv(
  as.data.frame(go_down),
  "results/GO_downregulated_BP.csv",
  row.names = FALSE
)

go_up_plot <- enrichplot::dotplot(go_up, showCategory = 15)
go_down_plot <- enrichplot::dotplot(go_down, showCategory = 15)

ggplot2::ggsave(
  "results/GO_upregulated_BP.png",
  plot = go_up_plot,
  width = 8,
  height = 6,
  dpi = 300
)
ggplot2::ggsave(
  "results/GO_downregulated_BP.png",
  plot = go_down_plot,
  width = 8,
  height = 6,
  dpi = 300
)

# Primary GO analysis from the threshold-based DESeq2 test.
go_up_lfc <- clusterProfiler::enrichGO(
  gene = rownames(lfc_up),
  universe = background_genes,
  OrgDb = org.At.tair.db,
  keyType = "TAIR",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)

go_down_lfc <- clusterProfiler::enrichGO(
  gene = rownames(lfc_down),
  universe = background_genes,
  OrgDb = org.At.tair.db,
  keyType = "TAIR",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)

write.csv(
  as.data.frame(go_up_lfc),
  "results/GO_upregulated_lfcThreshold1_BP.csv",
  row.names = FALSE
)
write.csv(
  as.data.frame(go_down_lfc),
  "results/GO_downregulated_lfcThreshold1_BP.csv",
  row.names = FALSE
)

go_up_lfc_plot <- enrichplot::dotplot(go_up_lfc, showCategory = 15)
go_down_lfc_plot <- enrichplot::dotplot(go_down_lfc, showCategory = 15)

ggplot2::ggsave(
  "results/GO_upregulated_lfcThreshold1_BP.png",
  plot = go_up_lfc_plot,
  width = 8,
  height = 6,
  dpi = 300
)
ggplot2::ggsave(
  "results/GO_downregulated_lfcThreshold1_BP.png",
  plot = go_down_lfc_plot,
  width = 8,
  height = 6,
  dpi = 300
)

# -----------------------------------------------------------------------------
# 10. Volcano plots
# -----------------------------------------------------------------------------

# Original exploratory volcano: standard DE test plus observed |log2FC| >= 1.
volcano_data <- as.data.frame(res)
volcano_data$group <- "Not significant"

volcano_data$group[
  !is.na(volcano_data$padj) &
    volcano_data$padj < 0.05 &
    volcano_data$log2FoldChange >= 1
] <- "Upregulated"

volcano_data$group[
  !is.na(volcano_data$padj) &
    volcano_data$padj < 0.05 &
    volcano_data$log2FoldChange <= -1
] <- "Downregulated"

volcano_plot_data <- volcano_data[
  !is.na(volcano_data$padj) & is.finite(volcano_data$log2FoldChange),
]
volcano_plot_data$padj_plot <- pmax(
  volcano_plot_data$padj,
  .Machine$double.xmin
)

volcano_plot <- ggplot2::ggplot(
  volcano_plot_data,
  ggplot2::aes(
    x = log2FoldChange,
    y = -log10(padj_plot),
    color = group
  )
) +
  ggplot2::geom_point(alpha = 0.5, size = 1.5) +
  ggplot2::geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  ggplot2::geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  ggplot2::labs(
    title = "WT Drought vs Water",
    subtitle = "Standard DESeq2 test with an observed |log2FC| >= 1 filter",
    x = "log2 fold change",
    y = "-log10 adjusted p-value",
    color = "Gene group"
  ) +
  ggplot2::theme_classic()

ggplot2::ggsave(
  "results/volcano_drought_vs_water.png",
  plot = volcano_plot,
  width = 7,
  height = 6,
  dpi = 300
)

# Primary volcano: shrunken LFC on the x-axis, threshold-test significance for color.
volcano_shrunk <- as.data.frame(res_shrunk)
threshold_index <- match(rownames(volcano_shrunk), rownames(res_lfc))
stopifnot(!anyNA(threshold_index))

volcano_shrunk$padj_threshold <- res_lfc$padj[threshold_index]
volcano_shrunk$threshold_LFC <- res_lfc$log2FoldChange[threshold_index]
volcano_shrunk$group <- "Not significant"

volcano_shrunk$group[
  !is.na(volcano_shrunk$padj_threshold) &
    volcano_shrunk$padj_threshold < 0.05 &
    volcano_shrunk$threshold_LFC > 0
] <- "Upregulated"

volcano_shrunk$group[
  !is.na(volcano_shrunk$padj_threshold) &
    volcano_shrunk$padj_threshold < 0.05 &
    volcano_shrunk$threshold_LFC < 0
] <- "Downregulated"

volcano_shrunk_data <- volcano_shrunk[
  !is.na(volcano_shrunk$padj_threshold) &
    is.finite(volcano_shrunk$log2FoldChange),
]
volcano_shrunk_data$padj_plot <- pmax(
  volcano_shrunk_data$padj_threshold,
  .Machine$double.xmin
)

volcano_shrunk_plot <- ggplot2::ggplot(
  volcano_shrunk_data,
  ggplot2::aes(
    x = log2FoldChange,
    y = -log10(padj_plot),
    color = group
  )
) +
  ggplot2::geom_point(alpha = 0.5, size = 1.5) +
  ggplot2::geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed"
  ) +
  ggplot2::labs(
    title = "WT Drought vs Water",
    subtitle = "Effect sizes are LFC-shrunk; significance tested against |log2FC| > 1",
    x = "Shrunken log2 fold change",
    y = "-log10 adjusted p-value",
    color = "Gene group"
  ) +
  ggplot2::theme_classic()

ggplot2::ggsave(
  "results/volcano_drought_vs_water_shrunk.png",
  plot = volcano_shrunk_plot,
  width = 7,
  height = 6,
  dpi = 300
)

# -----------------------------------------------------------------------------
# 11. Reproducibility information and a short run summary
# -----------------------------------------------------------------------------

writeLines(
  capture.output(sessionInfo()),
  "results/sessionInfo.txt"
)

cat("Genes after filtering:", nrow(dds_filtered), "\n")
cat("Significant genes (padj < 0.05):", nrow(sig), "\n")
cat("Effect-size filtered upregulated genes:", nrow(effect_up), "\n")
cat("Effect-size filtered downregulated genes:", nrow(effect_down), "\n")
cat(
  "DEGs with statistical evidence for |log2FC| > 1:",
  nrow(lfc_sig),
  "\n"
)
cat("Thresholded upregulated genes:", nrow(lfc_up), "\n")
cat("Thresholded downregulated genes:", nrow(lfc_down), "\n")
