library(affy)

# Read CEL files
affy_raw <- ReadAffy(celfile.path = "Data/Raw/GSE51981/GSE51981_RAW")

# RMA normalization
eset <- rma(affy_raw)

# Extract expression matrix
expr <- exprs(eset)

dim(expr)

# Save processed data
write.csv(expr, "Data/Processed/GSE51981_RMA_expression.csv")

