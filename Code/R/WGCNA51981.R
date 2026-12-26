############################################
# 01_build_modules_GSE51981.R
# Build reference WGCNA modules in GSE51981
# THIS FILE IS THE SOURCE OF TRUTH
############################################

library(GEOquery)
library(WGCNA)

options(stringsAsFactors = FALSE)
allowWGCNAThreads()

############################################
# LOAD GSE51981 FROM GEO (RECOMMENDED)
############################################

gse <- getGEO("GSE51981", GSEMatrix = TRUE)
eset <- gse[[1]]

# Expression: genes x samples
exprs_mat <- exprs(eset)

# Phenotype
pheno <- pData(eset)

############################################
# CRITICAL SANITY CHECKS (DO NOT SKIP)
############################################

# Gene names must exist
stopifnot(!is.null(rownames(exprs_mat)))
stopifnot(length(rownames(exprs_mat)) > 1000)

# Sample names must exist
stopifnot(!is.null(colnames(exprs_mat)))

# Alignment
stopifnot(all(colnames(exprs_mat) == rownames(pheno)))

# Inspect once
head(rownames(exprs_mat))
head(colnames(exprs_mat))

############################################
# PREPARE DATA FOR WGCNA
############################################

# WGCNA wants samples x genes
datExpr <- t(exprs_mat)

# Confirm gene names survived transpose
stopifnot(!is.null(colnames(datExpr)))
stopifnot(length(colnames(datExpr)) > 1000)

############################################
# FILTER BAD GENES / SAMPLES
############################################

gsg <- goodSamplesGenes(datExpr, verbose = 3)
datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]

############################################
# VARIANCE FILTER (RECOMMENDED)
############################################

gene_var <- apply(datExpr, 2, var)
datExpr <- datExpr[, gene_var > quantile(gene_var, 0.25)]

############################################
# SAMPLE CLUSTERING (OPTIONAL QC)
############################################

sampleTree <- hclust(dist(datExpr), method = "average")
plot(sampleTree, main = "GSE51981 sample clustering", xlab = "", sub = "")

############################################
# PICK SOFT THRESHOLD
############################################

powers <- 1:20
sft <- pickSoftThreshold(datExpr, powerVector = powers, verbose = 5)

# Choose power manually after inspecting plot
softPower <- 7   # adjust if needed

############################################
# BUILD CO-EXPRESSION MODULES
############################################

net <- blockwiseModules(
  datExpr,
  power = softPower,
  TOMType = "signed",
  minModuleSize = 30,
  reassignThreshold = 0,
  mergeCutHeight = 0.25,
  numericLabels = TRUE,
  pamRespectsDendro = FALSE,
  verbose = 3
)

############################################
# EXTRACT MODULE COLORS (CRITICAL FIX)
############################################

moduleColors <- labels2colors(net$colors)

# THIS LINE IS NON-NEGOTIABLE
names(moduleColors) <- colnames(datExpr)

# Sanity check
stopifnot(length(moduleColors) == ncol(datExpr))
stopifnot(!is.null(names(moduleColors)))

############################################
# COMPUTE MODULE EIGENGENES
############################################

MEs <- net$MEs
MEs <- orderMEs(MEs)

############################################
# FINAL SANITY CHECKS BEFORE SAVING
############################################

length(moduleColors)
head(names(moduleColors))
dim(MEs)

############################################
# SAVE REFERENCE OBJECT
############################################

saveRDS(
  list(
    moduleColors = moduleColors,   # gene -> module
    MEs_ref = MEs,                 # eigengenes in GSE51981
    genes_used = colnames(datExpr)
  ),
  "GSE51981_WGCNA_reference.rds"
)

############################################
# END OF SCRIPT
############################################

