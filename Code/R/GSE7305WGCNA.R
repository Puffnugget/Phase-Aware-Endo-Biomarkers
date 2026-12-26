library(WGCNA)
library(GEOquery)

options(stringsAsFactors = FALSE)
allowWGCNAThreads()

# -----------------------------
# 1. Load expression data (RMA output)
# -----------------------------
expr <- read.csv(
  "Data/Processed/GSE7305_RMA_expression.csv",
  row.names = 1,
  check.names = FALSE
)

# Transpose: samples = rows, genes = columns
datExpr <- t(expr)

# Clean sample names to GSM IDs
rownames(datExpr) <- gsub("\\.CEL.gz", "", rownames(datExpr))

cat("datExpr dimensions:", dim(datExpr), "\n")

# -----------------------------
# 2. Load metadata from GEO
# -----------------------------
gse <- getGEO("GSE7305", GSEMatrix = TRUE)[[1]]
pheno <- pData(gse)

# Disease status from sample title
condition <- ifelse(
  grepl("Disease", pheno$title, ignore.case = TRUE),
  "Endometriosis",
  "Control"
)

# Menstrual phase from sample description
phase <- ifelse(
  grepl("Follicular", pheno$description, ignore.case = TRUE),
  "Follicular",
  ifelse(grepl("Luteal", pheno$description, ignore.case = TRUE),
         "Luteal", NA)
)

traitData <- data.frame(
  Endometriosis = as.numeric(condition == "Endometriosis"),
  LutealPhase   = as.numeric(phase == "Luteal")
)

rownames(traitData) <- rownames(pheno)

# Reorder traits to match expression samples
traitData <- traitData[match(rownames(datExpr), rownames(traitData)), ]
stopifnot(all(rownames(traitData) == rownames(datExpr)))

cat("Trait table:\n")
print(table(traitData$Endometriosis, traitData$LutealPhase, useNA = "ifany"))

# -----------------------------
# 3. Choose soft-thresholding power
# -----------------------------
powers <- 1:20
sft <- pickSoftThreshold(datExpr, powerVector = powers, verbose = 5)

softPower <- 4  # force power = 4
cat("Using soft power:", softPower, "\n")

# -----------------------------
# 4. Build co-expression network
# -----------------------------
net <- blockwiseModules(
  datExpr,
  power = softPower,
  TOMType = "unsigned",
  minModuleSize = 30,
  reassignThreshold = 0,
  mergeCutHeight = 0.25,
  numericLabels = TRUE,
  pamRespectsDendro = FALSE,
  verbose = 3
)

moduleColors <- labels2colors(net$colors)
MEs <- orderMEs(net$MEs)

cat("Number of modules:", length(unique(moduleColors)), "\n")
# -----------------------------
# 5. Module–Trait correlation heatmap (filtered, sorted, readable)
# -----------------------------
moduleTraitCor <- cor(MEs, traitData, use = "p")
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nSamples = nrow(datExpr))

# keep only modules with meaningful correlation
keepModules <- apply(abs(moduleTraitCor), 1, max) > 0.3
moduleTraitCor_filt <- moduleTraitCor[keepModules, ]

# ---- SORT modules so strongest Endometriosis correlations appear on top ----
moduleTraitCor_filt <- moduleTraitCor_filt[
  order(moduleTraitCor_filt[, "Endometriosis"], decreasing = TRUE),
]

cat("Modules kept:", nrow(moduleTraitCor_filt), "\n")

textMatrix <- signif(moduleTraitCor_filt, 2)
dim(textMatrix) <- dim(moduleTraitCor_filt)

dir.create("results/qc", recursive = TRUE, showWarnings = FALSE)

png(
  "results/qc/GSE7305_module_trait_heatmap_filtered_sorted.png",
  width = 6400,
  height = 4800,
  res = 200
)

labeledHeatmap(
  Matrix = moduleTraitCor_filt,
  xLabels = c("Endometriosis", "Luteal phase"),
  yLabels = rownames(moduleTraitCor_filt),
  ySymbols = rownames(moduleTraitCor_filt),
  colorLabels = FALSE,
  colors = blueWhiteRed(50),
  textMatrix = textMatrix,
  cex.text = 0.9,
  cex.lab.x = 1.2,
  cex.lab.y = 1.0,
  zlim = c(-1, 1),
  main = "Module–Trait Associations in Endometriosis (GSE7305)"
)

dev.off()
cat("Clean sorted heatmap saved.\n")

# -----------------------------
# 6. Identify top modules (disease + luteal)
# -----------------------------
cat("Trait columns in moduleTraitCor:\n")
print(colnames(moduleTraitCor))

topDiseaseModules <- rownames(moduleTraitCor)[
  abs(moduleTraitCor[, "Endometriosis"]) > 0.4 &
    moduleTraitPvalue[, "Endometriosis"] < 0.05
]

cat("Top disease-associated modules:\n")
print(topDiseaseModules)

topLutealModules <- rownames(moduleTraitCor)[
  abs(moduleTraitCor[, "LutealPhase"]) > 0.3 &
    moduleTraitPvalue[, "LutealPhase"] < 0.1
]

cat("Top luteal-associated modules:\n")
print(topLutealModules)

# -----------------------------
# 7. Map genes to modules and extract genes from top modules
# -----------------------------
geneModuleMap <- data.frame(
  gene = colnames(datExpr),
  module = moduleColors,
  stringsAsFactors = FALSE
)

# Create folder for outputs
dir.create("results/wgcna", recursive = TRUE, showWarnings = FALSE)

# Map ME names (e.g., "ME83") -> color names (e.g., "turquoise")
MEtoColor <- data.frame(
  ME = colnames(MEs),
  color = substring(colnames(MEs), 3),
  stringsAsFactors = FALSE
)

# Convert top module lists to colors (THIS FIXES the 0 genes issue)
topDiseaseColors <- MEtoColor$color[MEtoColor$ME %in% topDiseaseModules]
topLutealColors  <- MEtoColor$color[MEtoColor$ME %in% topLutealModules]

cat("Top disease colors:\n"); print(topDiseaseColors)
cat("Top luteal colors:\n");  print(topLutealColors)

geneModuleMap <- data.frame(
  gene = colnames(datExpr),
  module = net$colors
)

head(geneModuleMap)

topDiseaseIDs <- as.numeric(gsub("ME", "", topDiseaseModules))
topLutealIDs  <- as.numeric(gsub("ME", "", topLutealModules))

diseaseGenes <- geneModuleMap[
  geneModuleMap$module %in% topDiseaseIDs,
]

lutealGenes <- geneModuleMap[
  geneModuleMap$module %in% topLutealIDs,
]

cat("Number of genes in disease-associated modules:", nrow(diseaseGenes), "\n")
cat("Number of genes in luteal-associated modules:", nrow(lutealGenes), "\n")

write.csv(diseaseGenes, "results/wgcna/GSE7305_disease_module_genes.csv", row.names = FALSE)
write.csv(lutealGenes,  "results/wgcna/GSE7305_luteal_module_genes.csv",  row.names = FALSE)

# -----------------------------
# 8. Hub genes: module membership (kME) + rank within a module
# -----------------------------
geneModuleMembership <- as.data.frame(cor(datExpr, MEs, use = "p"))
colnames(geneModuleMembership) <- paste0("kME_", colnames(MEs))

geneInfo <- cbind(
  gene = colnames(datExpr),
  module = moduleColors,
  geneModuleMembership
)

# Use ALL disease-associated modules
diseaseModules <- topDiseaseModules   # vector like c("ME39","ME83","ME26",...)

if (length(diseaseModules) == 0) {
  stop("No disease-associated modules found. Adjust thresholds.")
}

disease_kME_cols <- paste0("kME_", diseaseModules)

# Check they exist
missing <- setdiff(disease_kME_cols, colnames(geneInfo))
if (length(missing) > 0) {
  stop(paste("Missing kME columns:", paste(missing, collapse = ", ")))
}

cat("Using", length(disease_kME_cols), "disease modules for ranking\n")

# Convert kME columns to numeric (prevents NA bugs)
geneInfo[disease_kME_cols] <- lapply(
  geneInfo[disease_kME_cols],
  function(x) suppressWarnings(as.numeric(x))
)

# Compute max absolute kME across disease modules
geneInfo$maxDisease_kME <- apply(
  abs(as.matrix(geneInfo[, disease_kME_cols, drop = FALSE])),
  1,
  function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
)

# Track which module contributed the strongest signal
geneInfo$bestDiseaseModule <- apply(
  abs(as.matrix(geneInfo[, disease_kME_cols, drop = FALSE])),
  1,
  function(x) {
    if (all(is.na(x))) NA_character_
    else diseaseModules[which.max(x)]
  }
)

# Rank genes
geneInfo_ranked <- geneInfo[
  order(geneInfo$maxDisease_kME, decreasing = TRUE),
]

dir.create("results/phase1", recursive = TRUE, showWarnings = FALSE)

write.csv(
  geneInfo_ranked,
  "results/phase1/GSE7305_ranked_all_disease_modules.csv",
  row.names = FALSE
)

head(geneInfo_ranked[, c("gene", "maxDisease_kME", "bestDiseaseModule")], 10)

############################################
# Phase-specific disease association analysis
# GSE7305 WGCNA modules
############################################

# Select modules of interest
modules_to_test <- c("ME72", "ME26")

# Create phase indices
fol_idx <- traitData$LutealPhase == 0
lut_idx <- traitData$LutealPhase == 1

# Safety check
cat("Samples per group:\n")
print(table(traitData$Endometriosis, traitData$LutealPhase))

# Output containers
phase_cor_results <- list()
interaction_results <- list()

dir.create("results/phase1/phase_stratified", recursive = TRUE, showWarnings = FALSE)

for (mod in modules_to_test) {
  
  cat("\n=============================\n")
  cat("Module:", mod, "\n")
  
  ME_vals <- MEs[, mod]
  
  # ---------------------------
  # 1. Correlation within phases
  # ---------------------------
  cor_fol <- cor.test(
    ME_vals[fol_idx],
    traitData$Endometriosis[fol_idx],
    method = "pearson"
  )
  
  cor_lut <- cor.test(
    ME_vals[lut_idx],
    traitData$Endometriosis[lut_idx],
    method = "pearson"
  )
  
  phase_cor_results[[mod]] <- data.frame(
    module = mod,
    phase = c("Follicular", "Luteal"),
    correlation = c(cor_fol$estimate, cor_lut$estimate),
    p_value = c(cor_fol$p.value, cor_lut$p.value),
    n_samples = c(sum(fol_idx), sum(lut_idx))
  )
  
  print(phase_cor_results[[mod]])
  
  # ---------------------------
  # 2. Interaction model
  # ---------------------------
  df_lm <- data.frame(
    ME = ME_vals,
    Endometriosis = traitData$Endometriosis,
    LutealPhase = traitData$LutealPhase
  )
  
  fit <- lm(ME ~ Endometriosis * LutealPhase, data = df_lm)
  interaction_results[[mod]] <- summary(fit)
  
  cat("\nInteraction model summary:\n")
  print(summary(fit))
  
  # ---------------------------
  # 3. Phase-stratified plots
  # ---------------------------
  png(
    filename = paste0("results/phase1/phase_stratified/", mod, "_phase_scatter.png"),
    width = 900,
    height = 400
  )
  
  par(mfrow = c(1, 2))
  
  # Follicular
  plot(
    traitData$Endometriosis[fol_idx],
    ME_vals[fol_idx],
    xlab = "Endometriosis (0 = Control, 1 = Disease)",
    ylab = mod,
    main = paste(mod, "– Follicular"),
    pch = 16
  )
  abline(lm(ME_vals[fol_idx] ~ traitData$Endometriosis[fol_idx]), col = "red")
  
  # Luteal
  plot(
    traitData$Endometriosis[lut_idx],
    ME_vals[lut_idx],
    xlab = "Endometriosis (0 = Control, 1 = Disease)",
    ylab = mod,
    main = paste(mod, "– Luteal"),
    pch = 16
  )
  abline(lm(ME_vals[lut_idx] ~ traitData$Endometriosis[lut_idx]), col = "red")
  
  dev.off()
}

# ---------------------------
# 4. Save correlation results
# ---------------------------
phase_cor_df <- do.call(rbind, phase_cor_results)

write.csv(
  phase_cor_df,
  "results/phase1/phase_stratified/module_phase_correlations.csv",
  row.names = FALSE
)

cat("\nPhase-stratified analysis complete.\n")

############################################
# Rank genes using ALL disease-associated modules
# Score = max absolute kME across disease modules
############################################

# You need geneInfo (probe-level table with kME columns).
# If you do not already have geneInfo, build it like this:
moduleColors <- net$colors  # numeric module labels per probe
MEs <- orderMEs(net$MEs)

geneInfo <- data.frame(
  gene = colnames(datExpr),         # probe IDs (ex: 228335_at)
  module = moduleColors,            # numeric module label
  stringsAsFactors = FALSE
)

# Add kME (module membership) for ALL modules
kME_all <- as.data.frame(cor(datExpr, MEs, use = "p"))
colnames(kME_all) <- paste0("kME_", colnames(MEs))   # ex: kME_ME39
geneInfo <- cbind(geneInfo, kME_all)

# ---------------------------
# 1) Define disease-associated modules (use your thresholds)
# ---------------------------
cor_thresh <- 0.4
p_thresh   <- 0.05

diseaseMEs <- rownames(moduleTraitCor)[
  abs(moduleTraitCor[, "Endometriosis"]) >= cor_thresh &
    moduleTraitPvalue[, "Endometriosis"] < p_thresh
]

cat("Disease-associated modules used:", length(diseaseMEs), "\n")
print(diseaseMEs)

if (length(diseaseMEs) == 0) stop("No disease modules found. Lower cor_thresh or check trait column name.")

# ---------------------------
# 2) Pull kME columns for those modules
# ---------------------------
disease_kME_cols <- paste0("kME_", diseaseMEs)  # ex: kME_ME39

missing_cols <- setdiff(disease_kME_cols, colnames(geneInfo))
if (length(missing_cols) > 0) {
  stop(paste("These kME columns are missing from geneInfo:", paste(missing_cols, collapse = ", ")))
}

# Force numeric (prevents NA-from-character bugs)
geneInfo[disease_kME_cols] <- lapply(geneInfo[disease_kME_cols], function(x) suppressWarnings(as.numeric(x)))

# ---------------------------
# 3) Score each probe by max |kME| across disease modules
# ---------------------------
kME_mat <- as.matrix(geneInfo[, disease_kME_cols, drop = FALSE])

# max |kME| per gene across disease modules
geneInfo$maxDisease_kME <- apply(abs(kME_mat), 1, function(x) {
  if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
})

# which module gave the max |kME| (useful for interpretation)
geneInfo$bestDiseaseModule <- apply(abs(kME_mat), 1, function(x) {
  if (all(is.na(x))) NA_character_ else diseaseMEs[which.max(x)]
})

# ---------------------------
# 4) Rank and select top candidates
# ---------------------------
ranked <- geneInfo[order(geneInfo$maxDisease_kME, decreasing = TRUE), ]

# Choose how many you want to inspect first
topN <- 200
top_candidates <- head(ranked, topN)

dir.create("results/phase1", recursive = TRUE, showWarnings = FALSE)
write.csv(ranked, "results/phase1/GSE7305_ranked_by_maxDisease_kME.csv", row.names = FALSE)
write.csv(top_candidates, "results/phase1/GSE7305_top_candidates_by_maxDisease_kME.csv", row.names = FALSE)

cat("Saved ranked lists.\n")
cat("Top candidate preview:\n")
print(head(top_candidates[, c("gene", "maxDisease_kME", "bestDiseaseModule")], 10))

# ---------------------------
# 5) Map probes -> symbols for reporting (optional but recommended)
# ---------------------------
if (!requireNamespace("AnnotationDbi", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("hgu133plus2.db", quietly = TRUE)) BiocManager::install("hgu133plus2.db")

library(AnnotationDbi)
library(hgu133plus2.db)

probe2symbol <- AnnotationDbi::select(
  hgu133plus2.db,
  keys = as.character(top_candidates$gene),
  keytype = "PROBEID",
  columns = c("SYMBOL")
)

top_candidates_sym <- merge(
  top_candidates,
  probe2symbol,
  by.x = "gene",
  by.y = "PROBEID",
  all.x = TRUE
)

write.csv(top_candidates_sym, "results/phase1/GSE7305_top_candidates_with_symbols.csv", row.names = FALSE)
cat("Saved symbols-mapped top candidates.\n")

