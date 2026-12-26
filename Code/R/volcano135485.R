############################################
# GSE135485 RNA-seq Differential Expression
# + Correct Volcano Plot
############################################

library(DESeq2)
library(apeglm)

# ---------------------------
# 0. Ensure output directories exist
# ---------------------------
dir.create("results", showWarnings = FALSE)
dir.create("results/de", showWarnings = FALSE)
dir.create("results/qc", showWarnings = FALSE)

# ---------------------------
# 1. Load count matrix
# ---------------------------
counts <- read.csv(
  "Data/Processed/GSE135485_cleaned_counts.csv",
  row.names = 1,
  check.names = FALSE
)

counts <- as.matrix(counts)
storage.mode(counts) <- "integer"

cat("Counts matrix dimensions:", dim(counts), "\n")

# ---------------------------
# 2. Build sample metadata
# ---------------------------
sample_names <- colnames(counts)

condition <- ifelse(grepl("^EN", sample_names), "Control", "Endometriosis")
condition <- factor(condition, levels = c("Control", "Endometriosis"))

coldata <- data.frame(
  row.names = sample_names,
  condition = condition
)

cat("Sample group counts:\n")
print(table(coldata$condition))

# ---------------------------
# 3. Create DESeq2 object
# ---------------------------
dds <- DESeqDataSetFromMatrix(
  countData = counts,
  colData = coldata,
  design = ~ condition
)

dds <- dds[rowSums(counts(dds)) >= 10, ]
cat("Genes after filtering:", nrow(dds), "\n")

# ---------------------------
# 4. Run DESeq2
# ---------------------------
dds <- DESeq(dds)

res <- results(dds, contrast = c("condition", "Endometriosis", "Control"))

res <- lfcShrink(
  dds,
  coef = "condition_Endometriosis_vs_Control",
  res = res,
  type = "apeglm"
)

res_df <- as.data.frame(res)
res_df$gene <- rownames(res_df)
res_df <- res_df[order(res_df$padj), ]

write.csv(
  res_df,
  "results/de/GSE135485_deseq2_results.csv",
  row.names = FALSE
)

cat(
  "Significant genes (FDR < 0.05):",
  sum(res_df$padj < 0.05, na.rm = TRUE),
  "\n"
)

# ---------------------------
# 5. FIXED + INTERPRETABLE VOLCANO
# ---------------------------

res_df$log2FoldChange <- as.numeric(res_df$log2FoldChange)
res_df$padj <- as.numeric(res_df$padj)

plot_df <- res_df[
  is.finite(res_df$log2FoldChange) &
    is.finite(res_df$padj) &
    res_df$padj > 0,
]

plot_df$status <- "Not Significant"
plot_df$status[
  plot_df$padj < 0.05 & abs(plot_df$log2FoldChange) > 1
] <- "Significant"

colors <- ifelse(plot_df$status == "Significant", "red", "grey70")

png("results/qc/GSE135485_volcano.png", width = 1000, height = 800)

plot(
  plot_df$log2FoldChange,
  -log10(plot_df$padj),
  col = colors,
  pch = 16,
  cex = 0.5,
  xlab = "log2 Fold Change",
  ylab = "-log10 adjusted p-value",
  main = "GSE135485 Differential Expression Volcano Plot"
)

abline(v = c(-1, 1), lty = 2, col = "black")
abline(h = -log10(0.05), lty = 2, col = "black")

dev.off()

cat("Volcano plot saved.\n")

# ---------------------------
# 6. High-confidence genes
# ---------------------------
hits <- plot_df[
  plot_df$padj < 0.05 &
    abs(plot_df$log2FoldChange) > 1,
]

write.csv(
  hits,
  "results/de/GSE135485_high_confidence_genes.csv",
  row.names = FALSE
)

cat("High-confidence genes saved:", nrow(hits), "\n")

