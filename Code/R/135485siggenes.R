res_df <- read.csv("results/de/GSE135485_deseq2_results.csv", check.names = FALSE)

sig <- res_df[!is.na(res_df$padj) & res_df$padj < 0.05, ]

sig_genes <- sig[, c("gene", "log2FoldChange", "padj")]

write.csv(
  sig_genes,
  "results/de/GSE135485_significant_genes_FDR05.csv",
  row.names = FALSE
)

cat("Saved", nrow(sig_genes), "significant genes\n")
