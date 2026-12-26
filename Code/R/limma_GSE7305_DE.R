library(limma)

# 1) Load expression matrix produced by your RMA script
expr <- read.csv("Data/Processed/GSE7305_RMA_expression.csv", row.names = 1, check.names = FALSE)

# limma expects a numeric matrix
expr <- as.matrix(expr)

# 2) Build metadata (you MUST set the group labels correctly)
# For GSE7305 you likely have 10 disease and 10 normal.
# Replace the vector below if your sample order differs.
sample_names <- colnames(expr)

group <- c(rep("Disease", 10), rep("Normal", 10))
group <- factor(group, levels = c("Normal", "Disease"))

stopifnot(length(group) == ncol(expr))

meta <- data.frame(sample = sample_names, group = group)
write.csv(meta, "Data/Processed/GSE7305_metadata_limma.csv", row.names = FALSE)

# 3) Design matrix and model
design <- model.matrix(~ group, data = meta)

fit <- lmFit(expr, design)
fit <- eBayes(fit)

# 4) Results table
res <- topTable(fit, coef = "groupDisease", number = Inf, adjust.method = "BH", sort.by = "P")

write.csv(res, "results/de/GSE7305_limma_results.csv", row.names = TRUE)

cat("Done. Significant genes (FDR < 0.05):", sum(res$adj.P.Val < 0.05), "\n")
