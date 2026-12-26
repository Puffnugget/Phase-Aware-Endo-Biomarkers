library(affy)

affy_raw <- ReadAffy(celfile.path = "Data/Raw/GSE7305/GSE7305_RAW")

eset <- rma(affy_raw)

expr <- exprs(eset)

dim(expr)

write.csv(expr, "Data/Processed/GSE7305_RMA_expression.csv")
