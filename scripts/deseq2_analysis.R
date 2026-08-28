# Differential expression analysis: WT drought vs WT water

library(DESeq2)
library(ggplot2)
library(ggrepel)
library(org.At.tair.db)
library(AnnotationDbi)
library(clusterProfiler)

# Input files
count_table <- read.delim(
  "counts/gene_counts.txt",
  comment.char = "#",
  check.names = FALSE
)

metadata <- read.csv("metadata/metadata.csv")

# featureCounts output: first 6 columns are gene annotation columns
count_matrix <- count_table[, 7:ncol(count_table)]
rownames(count_matrix) <- count_table$Geneid

# Keep only SRR IDs as sample names
colnames(count_matrix) <- sub("alignment/", "", colnames(count_matrix))
colnames(count_matrix) <- sub("\\.sorted\\.bam$", "", colnames(count_matrix))

# Put metadata in the same order as the count matrix
metadata <- metadata[match(colnames(count_matrix), metadata$SRR), ]
stopifnot(all(metadata$SRR == colnames(count_matrix)))
rownames(metadata) <- metadata$SRR

metadata$condition <- factor(
  metadata$condition,
  levels = c("water", "drought")
)

# DESeq2 dataset

dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = metadata,
  design = ~ condition
)

# Keep genes with at least 10 reads in at least 3 samples
keep <- rowSums(DESeq2::counts(dds) >= 10) >= 3
dds_filtered <- dds[keep, ]

# Differential expression

dds_filtered <- DESeq(dds_filtered)

res <- results(
  dds_filtered,
  contrast = c("condition", "drought", "water"),
  alpha = 0.05
)

sig <- res[!is.na(res$padj) & res$padj < 0.05, ]

strong <- !is.na(res$padj) &
  res$padj < 0.05 &
  abs(res$log2FoldChange) >= 1

strong_res <- res[strong, ]
up_res <- strong_res[strong_res$log2FoldChange > 0, ]
down_res <- strong_res[strong_res$log2FoldChange < 0, ]

# Add Arabidopsis gene annotation to the strong DEG table
strong_df <- as.data.frame(strong_res)
strong_df$TAIR <- rownames(strong_df)

strong_df$SYMBOL <- AnnotationDbi::mapIds(
  org.At.tair.db,
  keys = strong_df$TAIR,
  column = "SYMBOL",
  keytype = "TAIR",
  multiVals = "first"
)

strong_df$GENENAME <- AnnotationDbi::mapIds(
  org.At.tair.db,
  keys = strong_df$TAIR,
  column = "GENENAME",
  keytype = "TAIR",
  multiVals = "first"
)

strong_df <- strong_df[, c(
  "TAIR", "SYMBOL", "GENENAME",
  "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"
)]

up_df <- strong_df[strong_df$log2FoldChange > 0, ]
up_df <- up_df[order(up_df$log2FoldChange, decreasing = TRUE), ]

down_df <- strong_df[strong_df$log2FoldChange < 0, ]
down_df <- down_df[order(down_df$log2FoldChange), ]

# Save DESeq2 tables
dir.create("results", showWarnings = FALSE)

all_df <- as.data.frame(res)
all_df$TAIR <- rownames(all_df)
all_df <- all_df[, c("TAIR", setdiff(colnames(all_df), "TAIR"))]

sig_df <- as.data.frame(sig)
sig_df$TAIR <- rownames(sig_df)
sig_df <- sig_df[, c("TAIR", setdiff(colnames(sig_df), "TAIR"))]

write.csv(all_df, "results/deseq2_all_results.csv", row.names = FALSE)
write.csv(sig_df, "results/deseq2_significant.csv", row.names = FALSE)
write.csv(strong_df, "results/deseq2_strong_DEGs.csv", row.names = FALSE)
write.csv(up_df, "results/deseq2_upregulated.csv", row.names = FALSE)
write.csv(down_df, "results/deseq2_downregulated.csv", row.names = FALSE)

# PCA
vsd <- vst(dds_filtered, blind = FALSE)

pca_data <- plotPCA(
  vsd,
  intgroup = "condition",
  returnData = TRUE
)

percent_var <- round(100 * attr(pca_data, "percentVar"))
pca_data$sample_label <- metadata$sample[
  match(rownames(pca_data), metadata$SRR)
]

pca_plot <- ggplot(
  pca_data,
  aes(
    x = PC1,
    y = PC2,
    color = condition,
    label = sample_label
  )
) +
  geom_point(size = 3) +
  ggrepel::geom_text_repel() +
  labs(
    title = "PCA: Drought vs Water",
    x = paste0("PC1 (", percent_var[1], "% variance)"),
    y = paste0("PC2 (", percent_var[2], "% variance)")
  ) +
  theme_classic()

ggplot2::ggsave(
  "results/PCA_drought_vs_water.png",
  plot = pca_plot,
  width = 7,
  height = 5,
  dpi = 300
)

# Sample-to-sample distance heatmap
sample_dists <- dist(t(assay(vsd)))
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

# Heatmap of the 30 strongest DEGs by adjusted p-value
strong_ordered <- strong_res[order(strong_res$padj), ]
top_genes <- head(rownames(strong_ordered), 30)
heat_mat <- assay(vsd)[top_genes, ]
colnames(heat_mat) <- sample_names[colnames(heat_mat)]

png(
  "results/top30_DEG_heatmap.png",
  width = 1800,
  height = 1600,
  res = 250
)
pheatmap::pheatmap(heat_mat, scale = "row")
dev.off()

# Drought marker genes
stress_ids <- c(
  RD22 = "AT5G25610",
  RAB18 = "AT5G66400",
  RD26 = "AT4G27410"
)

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

rd22_data <- DESeq2::plotCounts(
  dds_filtered,
  gene = "AT5G25610",
  intgroup = "condition",
  returnData = TRUE
)

rd22_plot <- ggplot(rd22_data, aes(x = condition, y = count)) +
  geom_point(size = 3) +
  labs(title = "RD22", x = "Condition", y = "Normalized count") +
  theme_classic()

ggplot2::ggsave(
  "results/RD22_expression.png",
  plot = rd22_plot,
  width = 5,
  height = 4,
  dpi = 300
)

rab18_data <- DESeq2::plotCounts(
  dds_filtered,
  gene = "AT5G66400",
  intgroup = "condition",
  returnData = TRUE
)

rab18_plot <- ggplot(rab18_data, aes(x = condition, y = count)) +
  geom_point(size = 3) +
  labs(title = "RAB18", x = "Condition", y = "Normalized count") +
  theme_classic()

ggplot2::ggsave(
  "results/RAB18_expression.png",
  plot = rab18_plot,
  width = 5,
  height = 4,
  dpi = 300
)

rd26_data <- DESeq2::plotCounts(
  dds_filtered,
  gene = "AT4G27410",
  intgroup = "condition",
  returnData = TRUE
)

rd26_plot <- ggplot(rd26_data, aes(x = condition, y = count)) +
  geom_point(size = 3) +
  labs(title = "RD26", x = "Condition", y = "Normalized count") +
  theme_classic()

ggplot2::ggsave(
  "results/RD26_expression.png",
  plot = rd26_plot,
  width = 5,
  height = 4,
  dpi = 300
)

# GO Biological Process enrichment
up_genes <- rownames(up_res)
down_genes <- rownames(down_res)
background_genes <- rownames(dds_filtered)

go_up <- clusterProfiler::enrichGO(
  gene = up_genes,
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
  gene = down_genes,
  universe = background_genes,
  OrgDb = org.At.tair.db,
  keyType = "TAIR",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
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

# Volcano plot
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

volcano_plot <- ggplot(
  volcano_plot_data,
  aes(
    x = log2FoldChange,
    y = -log10(padj),
    color = group
  )
) +
  geom_point(alpha = 0.5, size = 1.5) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(
    title = "WT Drought vs Water",
    subtitle = "DESeq2 differential expression analysis",
    x = "log2 fold change",
    y = "-log10 adjusted p-value",
    color = "Gene group"
  ) +
  theme_classic()

ggplot2::ggsave(
  "results/volcano_drought_vs_water.png",
  plot = volcano_plot,
  width = 7,
  height = 6,
  dpi = 300
)

# Save R/package versions used for the analysis
writeLines(
  capture.output(sessionInfo()),
  "results/sessionInfo.txt"
)

cat("Genes after filtering:", nrow(dds_filtered), "\n")
cat("Significant genes (padj < 0.05):", nrow(sig), "\n")
cat("Strong upregulated genes:", nrow(up_res), "\n")
cat("Strong downregulated genes:", nrow(down_res), "\n")
