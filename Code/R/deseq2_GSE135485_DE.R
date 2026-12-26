library(DESeq2)

# 1) Load cleaned counts from Python
counts <- read.csv("Data/Processed/GSE135485_cleaned_counts.csv", row.names = 1, check.names = FALSE)
counts <- as.matrix(counts)

# DESeq2 requires integer counts
storage.mode(counts) <- "integer"

# 2) Create metadata
sample_names <- colnames(counts)

condition <- ifelse(grepl("^EN", sample_names), "Control", "Endometriosis")
condition <- factor(condition, levels = c("Control", "Endometriosis"))

coldata <- data.frame(row.names = sample_names, condition = condition)

table(condition)


# 3) Run DESeq2
dds <- DESeqDataSetFromMatrix(
  countData = counts,
  colData = coldata,
  design = ~ condition
)
# Light filtering, keeps speed reasonable
dds <- dds[rowSums(counts(dds)) >= 10, ]
dds <- DESeq(dds)

res <- results(dds, contrast = c("condition", "Endometriosis", "Control"))
res <- lfcShrink(dds, coef = "condition_Endometriosis_vs_Control", res = res, type = "apeglm")

res_df <- as.data.frame(res)
res_df$gene <- rownames(res_df)

# Order by adjusted p value
res_df <- res_df[order(res_df$padj), ]

write.csv(res_df, "results/de/GSE135485_deseq2_results.csv", row.names = FALSE)

cat("Done. Significant genes (FDR < 0.05):", sum(res_df$padj < 0.05, na.rm = TRUE), "\n")
