library(affy)

affy_raw <- ReadAffy(celfile.path = "Data/Raw/GS5108/GSE7305_RAW")

eset <- rma(affy_raw)

expr <- exprs(eset)

dim(expr)

write.csv(expr, "Data/Processed/GSE5108_RMA_expression.csv")
