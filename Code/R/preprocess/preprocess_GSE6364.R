library(affy)

# Read CEL files
affy_raw <- ReadAffy(celfile.path = "Data/Raw/GSE6364/GSE6364_RAW")

# RMA normalization
eset <- rma(affy_raw)

# Extract expression matrix
expr <- exprs(eset)

dim(expr)

# Save processed data
write.csv(expr, "Data/Processed/GSE6364_RMA_expression.csv")

