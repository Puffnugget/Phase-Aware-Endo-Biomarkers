############################################
# GSE51981 – Module Disease Correlation
############################################

suppressPackageStartupMessages({
  library(GEOquery)
  library(dplyr)
})

############################################
# 1) Load WGCNA object
############################################

wgcna_obj <- readRDS("GSE51981_WGCNA_reference.rds")

MEs <- wgcna_obj$MEs_ref
sample_ids <- rownames(MEs)

############################################
# 2) Load GEO phenotype
############################################

gse <- getGEO("GSE51981", GSEMatrix = TRUE)
pheno <- pData(gse[[1]])

############################################
# 3) Extract disease labels (CORRECT)
############################################

disease_col <- "endometriosis/no endometriosis:ch1"

pheno_clean <- data.frame(
  sample_id = rownames(pheno),
  group = as.character(pheno[[disease_col]]),
  stringsAsFactors = FALSE
)

############################################
# 4) Align phenotype to WGCNA samples
############################################

pheno_clean <- pheno_clean %>%
  filter(sample_id %in% sample_ids)

pheno_clean <- pheno_clean[match(sample_ids, pheno_clean$sample_id), ]

if (!all(pheno_clean$sample_id == sample_ids)) {
  stop("Sample alignment failed.")
}

cat("Final group counts:\n")
print(table(pheno_clean$group))

############################################
# 5) Create trait vector
############################################

trait <- ifelse(pheno_clean$group == "Endometriosis", 1, 0)

if (length(unique(trait)) < 2) {
  stop("Trait has no variance.")
}

############################################
# 6) Correlate modules with disease
############################################

cors <- sapply(colnames(MEs), function(me) {
  cor(MEs[[me]], trait)
})

pvals <- sapply(colnames(MEs), function(me) {
  cor.test(MEs[[me]], trait)$p.value
})

results <- data.frame(
  module = colnames(MEs),
  cor_with_endo = cors,
  p_value = pvals,
  fdr = p.adjust(pvals, method = "BH"),
  stringsAsFactors = FALSE
) %>%
  arrange(fdr, p_value)

############################################
# 7) Save results
############################################

dir.create("results/module_analysis", showWarnings = FALSE, recursive = TRUE)

write.csv(
  results,
  "results/module_analysis/GSE51981_module_disease_correlation.csv",
  row.names = FALSE
)

cat("\nTop disease-associated modules:\n")
print(head(results, 15))

############################################
# Module → Hormone Enrichment (Full Significant Set)
############################################

# 1) Load FULL hormone DE results
hormone_full <- read.csv(
  "results/hormone/GSE6364_luteal_vs_follicular.csv",
  stringsAsFactors = FALSE
)

# 2) Define hormone-responsive genes (NO arbitrary top200 cutoff)
hormone_up <- hormone_full$gene[
  hormone_full$adj.P.Val < 0.10 &
    hormone_full$logFC > 0
]

hormone_up <- unique(na.omit(hormone_up))

cat("Total hormone-up genes:", length(hormone_up), "\n")

# 3) Get WGCNA module information
module_colors <- wgcna_obj$moduleColors
probe_ids <- names(module_colors)

# 4) Test top 10 disease modules for hormone enrichment
top_modules <- head(results$module, 10)

enrichment_results <- data.frame()

for (mod in top_modules) {
  
  # Identify module color
  me_index <- which(colnames(MEs) == mod)
  module_color <- unique(module_colors)[me_index]
  
  # Get probes in that module
  module_probes <- names(module_colors)[module_colors == module_color]
  
  # Compute overlap
  overlap <- intersect(module_probes, hormone_up)
  
  # Fisher test
  a <- length(overlap)
  b <- length(module_probes) - a
  c <- length(hormone_up) - a
  d <- length(probe_ids) - a - b - c
  
  mat <- matrix(c(a, b, c, d), nrow = 2)
  ft <- fisher.test(mat, alternative = "greater")
  
  enrichment_results <- rbind(
    enrichment_results,
    data.frame(
      module = mod,
      color = module_color,
      overlap = a,
      module_size = length(module_probes),
      hormone_set_size = length(hormone_up),
      p_value = ft$p.value,
      odds_ratio = unname(ft$estimate),
      stringsAsFactors = FALSE
    )
  )
}

# 5) Sort by enrichment significance
enrichment_results <- enrichment_results[
  order(enrichment_results$p_value),
]

cat("\nHormone enrichment results (top disease modules):\n")
print(enrichment_results)
