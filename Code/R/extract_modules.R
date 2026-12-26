############################################
# Extract Hormone-Enriched + Disease Modules
############################################

suppressPackageStartupMessages({
  library(dplyr)
})

############################################
# 1) Load WGCNA object
############################################

wgcna_obj <- readRDS("GSE51981_WGCNA_reference.rds")
module_colors <- wgcna_obj$moduleColors
probe_ids <- names(module_colors)

############################################
# 2) Load disease correlation results
############################################

disease_results <- read.csv(
  "results/module_analysis/GSE51981_module_disease_correlation.csv",
  stringsAsFactors = FALSE
)

############################################
# 3) Load hormone enrichment results
############################################

hormone_enrich <- enrichment_results  # if running in same session

# If running fresh session instead, uncomment:
# hormone_enrich <- read.csv(
#   "results/module_analysis/hormone_module_enrichment.csv",
#   stringsAsFactors = FALSE
# )

############################################
# 4) Identify modules meeting BOTH criteria
############################################

# Disease significant (FDR < 0.05)
disease_sig <- disease_results %>%
  filter(fdr < 0.05)

# Hormone enriched (p < 0.01 for strong signal)
hormone_sig <- hormone_enrich %>%
  filter(p_value < 0.01)

# Merge
integrated_modules <- merge(
  disease_sig,
  hormone_sig,
  by = "module"
)

cat("\nIntegrated hormone + disease modules:\n")
print(integrated_modules)

############################################
# 5) Extract gene lists for these modules
############################################

dir.create("results/module_gene_lists", 
           showWarnings = FALSE, recursive = TRUE)

for (mod in integrated_modules$module) {
  
  # Find module color
  me_index <- which(disease_results$module == mod)
  module_color <- hormone_enrich$color[
    hormone_enrich$module == mod
  ]
  
  # Get probes
  module_probes <- names(module_colors)[
    module_colors == module_color
  ]
  
  # Save
  write.csv(
    data.frame(probe = module_probes),
    paste0("results/module_gene_lists/", mod, "_probes.csv"),
    row.names = FALSE
  )
  
  cat("Saved gene list for:", mod, "\n")
}

cat("\nDone.\n")

############################################
# Convert WGCNA Module Probes → Gene Symbols
############################################

suppressPackageStartupMessages({
  library(AnnotationDbi)
  library(hgu133plus2.db)   # GPL570 annotation
  library(dplyr)
})

############################################
# 1) Load WGCNA object
############################################

wgcna_obj <- readRDS("GSE51981_WGCNA_reference.rds")
module_colors <- wgcna_obj$moduleColors

############################################
# 2) Identify modules of interest
############################################

modules_of_interest <- c("ME5", "ME7")

############################################
# 3) Map ME names → module colors
############################################

# Get ME order
MEs <- wgcna_obj$MEs_ref
module_color_map <- data.frame(
  module = colnames(MEs),
  color = unique(module_colors),
  stringsAsFactors = FALSE
)

############################################
# 4) Convert probes → gene symbols
############################################

dir.create("results/module_gene_lists",
           showWarnings = FALSE, recursive = TRUE)

for (mod in modules_of_interest) {
  
  module_color <- module_color_map$color[
    module_color_map$module == mod
  ]
  
  probes <- names(module_colors)[
    module_colors == module_color
  ]
  
  # Map probes to symbols
  symbols <- AnnotationDbi::mapIds(
    hgu133plus2.db,
    keys = probes,
    keytype = "PROBEID",
    column = "SYMBOL",
    multiVals = "first"
  )
  
  gene_list <- unique(na.omit(symbols))
  
  write.csv(
    data.frame(gene_symbol = gene_list),
    paste0("results/module_gene_lists/", mod, "_genes.csv"),
    row.names = FALSE
  )
  
  cat("Saved", length(gene_list), "genes for", mod, "\n")
}

cat("\nProbe → gene conversion complete.\n")

