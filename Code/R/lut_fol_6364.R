############################################
# FASTEST HORMONE ANALYSIS
# GSE6364 – Luteal vs Follicular (limma)
############################################

library(GEOquery)
library(limma)
library(dplyr)
options(stringsAsFactors = FALSE)

############################################
# Load GSE6364
############################################

gse <- getGEO("GSE6364", GSEMatrix = TRUE)
eset <- gse[[1]]

exprs_mat <- exprs(eset)   # genes x samples
pheno <- pData(eset)

stopifnot(all(colnames(exprs_mat) == rownames(pheno)))

############################################
# Parse menstrual phase (robust)
############################################

text <- paste(
  pheno$title,
  pheno$source_name_ch1,
  pheno$description,
  sep = " | "
)

pheno$phase <- case_when(
  grepl("luteal|secretory", text, ignore.case = TRUE) ~ "Luteal",
  grepl("follicular|proliferative", text, ignore.case = TRUE) ~ "Follicular",
  TRUE ~ NA_character_
)

cat("Phase counts:\n")
print(table(pheno$phase, useNA = "ifany"))

############################################
# Keep only labeled samples
############################################

keep <- !is.na(pheno$phase)
exprs_use <- exprs_mat[, keep]
pheno_use <- pheno[keep, ]

if (length(unique(pheno_use$phase)) < 2) {
  stop("Only one phase detected. GSE6364 cannot support hormone analysis.")
}

############################################
# limma: Luteal vs Follicular
############################################

pheno_use$phase <- factor(pheno_use$phase, levels = c("Follicular", "Luteal"))
design <- model.matrix(~ phase, data = pheno_use)

fit <- lmFit(exprs_use, design)
fit <- eBayes(fit)

res <- topTable(
  fit,
  coef = "phaseLuteal",
  number = Inf,
  adjust.method = "BH",
  sort.by = "P"
)

############################################
# Format output
############################################

res_out <- res %>%
  tibble::rownames_to_column("gene") %>%
  mutate(
    direction = case_when(
      logFC > 0 ~ "Luteal_Up",
      logFC < 0 ~ "Luteal_Down",
      TRUE ~ "Neutral"
    )
  )

############################################
# Save (single file)
############################################

dir.create("results/hormone", recursive = TRUE, showWarnings = FALSE)

write.csv(
  res_out,
  "results/hormone/GSE6364_luteal_vs_follicular.csv",
  row.names = FALSE
)

cat("Saved hormone results to results/hormone/GSE6364_luteal_vs_follicular.csv\n")

############################################
# FILTER TO LUTEAL UP / DOWN GENES
############################################

res_gene <- res_out %>%
  group_by(gene) %>%
  slice_min(adj.P.Val, n = 1) %>%
  ungroup()

padj_cut <- 0.10
lfc_cut  <- 0.30

luteal_up <- res_gene %>%
  filter(adj.P.Val < padj_cut, logFC >  lfc_cut)

luteal_down <- res_gene %>%
  filter(adj.P.Val < padj_cut, logFC < -lfc_cut)

cat("Luteal up:", nrow(luteal_up), "\n")
cat("Luteal down:", nrow(luteal_down), "\n")

top200_luteal_up <- res_gene %>%
  filter(logFC > 0) %>%
  arrange(adj.P.Val) %>%
  head(200)

top200_luteal_down <- res_gene %>%
  filter(logFC < 0) %>%
  arrange(adj.P.Val) %>%
  head(200)

write.csv(
  luteal_up,
  "results/hormone/GSE6364_luteal_up.csv",
  row.names = FALSE
)

write.csv(
  luteal_down,
  "results/hormone/GSE6364_luteal_down.csv",
  row.names = FALSE
)

write.csv(
  top200_luteal_down,
  "results/hormone/GSE6364_top200_luteal_down.csv",
  row.names = FALSE
)

write.csv(
  top200_luteal_up,
  "results/hormone/GSE6364_top200_luteal_up.csv",
  row.names = FALSE
)


