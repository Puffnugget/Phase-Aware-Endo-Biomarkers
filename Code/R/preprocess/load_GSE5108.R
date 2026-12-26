library(GEOquery)

source("Code/R/load_GSE5108.R")

# Load processed expression matrix
gse <- getGEO("GSE5108", GSEMatrix = TRUE)

expr <- exprs(gse[[1]])

# Save for consistency
write.csv(expr, "Data/Processed/GSE5108_expression.csv")

cat("Loaded GSE5108. Dimensions:", dim(expr), "\n")
