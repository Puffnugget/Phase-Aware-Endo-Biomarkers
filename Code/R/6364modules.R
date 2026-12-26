############################################
# 02_project_modules_GSE6364.R
# Project GSE51981 WGCNA modules into GSE6364
# Correlate module eigengenes with menstrual phase
############################################

library(GEOquery)
library(WGCNA)

options(stringsAsFactors = FALSE)
allowWGCNAThreads()

############################################
# LOAD REFERENCE MODULES (FROM GSE51981)
############################################

genes_ref    <- names(moduleColors)

############################################
# LOAD GSE6364 FROM GEO
############################################

gse <- getGEO("GSE6364", GSEMatrix = TRUE)
eset <- gse[[1]]

exprs_6364 <- t(exprs(eset))   # samples x genes
pheno_6364 <- pData(eset)

############################################
# BASIC SANITY CHECKS
############################################

stopifnot(is.matrix(exprs_6364))
stopifnot(is.numeric(exprs_6364))
stopifnot(nrow(exprs_6364) == nrow(pheno_6364))

############################################
# MATCH GENES TO REFERENCE MODULES
############################################

common_genes <- intersect(colnames(exprs_6364), genes_ref)

exprs_6364 <- exprs_6364[, common_genes]
moduleColors_use <- moduleColors[common_genes]

cat("Genes in reference:", length(genes_ref), "\n")
cat("Genes in GSE6364:", ncol(exprs_6364), "\n")

############################################
# PROJECT MODULE EIGENGENES
############################################

MEs_6364 <- moduleEigengenes(
  exprs_6364,
  colors = moduleColors_use
)$eigengenes

MEs_6364 <- orderMEs(MEs_6364)

############################################
# BUILD MENSTRUAL PHASE TRAIT
############################################

pheno_6364$phase <- ifelse(
  grepl("Luteal", pheno_6364$description, ignore.case = TRUE), 1,
  ifelse(grepl("Follicular", pheno_6364$description, ignore.case = TRUE), 0, NA)
)

table(pheno_6364$phase)

############################################
# KEEP ONLY SAMPLES WITH PHASE LABEL
############################################

keep <- !is.na(pheno_6364$phase)

MEs_6364   <- MEs_6364[keep, ]
pheno_6364 <- pheno_6364[keep, ]

stopifnot(nrow(MEs_6364) == nrow(pheno_6364))

############################################
# CORRELATE MODULES WITH PHASE
############################################

modulePhaseCor <- cor(MEs_6364, pheno_6364$phase, use = "p")
modulePhaseP   <- corPvalueStudent(modulePhaseCor, nrow(MEs_6364))

############################################
# FORMAT RESULTS
############################################

phase_results <- data.frame(
  Module = rownames(modulePhaseCor),
  Correlation = as.numeric(modulePhaseCor),
  Pvalue = as.numeric(modulePhaseP)
)

phase_results <- phase_results[order(-abs(phase_results$Correlation)), ]

############################################
# SAVE OUTPUTS
############################################

write.csv(phase_results, "GSE6364_module_phase_correlations.csv")
saveRDS(MEs_6364, "GSE6364_projected_MEs.rds")

############################################
# END OF SCRIPT
############################################
