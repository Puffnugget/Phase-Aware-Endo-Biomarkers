############################################
# Module Enrichment – FINAL CLEAN VERSION
# Everything in GPL570 PROBE SPACE
############################################

suppressPackageStartupMessages({
  library(dplyr)
})

############################################
# 1) LOAD WGCNA OBJECT
############################################

wgcna_obj <- readRDS("GSE51981_WGCNA_reference.rds")

moduleColors <- as.character(wgcna_obj$moduleColors)
probe_ids <- toupper(as.character(wgcna_obj$genes_used))

cat("Total probes in WGCNA:", length(probe_ids), "\n")

############################################
# 2) BUILD MODULE TABLE
############################################

module_data <- data.frame(
  probe = probe_ids,
  moduleColor = moduleColors,
  stringsAsFactors = FALSE
)

cat("Unique modules:", length(unique(module_data$moduleColor)), "\n")

############################################
# 3) LOAD HORMONE LIST (PROBE IDS)
############################################

hormone_up <- read.csv(
  "results/hormone/GSE6364_top200_luteal_up.csv",
  stringsAsFactors = FALSE
)$gene

hormone_up <- toupper(as.character(hormone_up))
hormone_up <- unique(na.omit(hormone_up))

cat("Hormone-up probes:", length(hormone_up), "\n")

############################################
# 4) CHECK RAW OVERLAP
############################################

raw_overlap <- intersect(module_data$probe, hormone_up)

cat("Raw overlap count:", length(raw_overlap), "\n")

if (length(raw_overlap) == 0) {
  stop("No overlap between WGCNA probes and hormone probes.")
}

############################################
# 5) DEFINE UNIVERSE
############################################

universe <- module_data$probe
cat("Universe size:", length(universe), "\n")

############################################
# 6) FISHER ENRICHMENT PER MODULE
############################################

fisher_enrich <- function(module_probes, hormone_probes, universe) {
  
  A <- intersect(module_probes, universe)
  B <- intersect(hormone_probes, universe)
  
  a <- length(intersect(A, B))
  b <- length(setdiff(A, B))
  c <- length(setdiff(B, A))
  d <- length(setdiff(universe, union(A, B)))
  
  mat <- matrix(c(a, b, c, d), nrow = 2, byrow = TRUE)
  ft <- fisher.test(mat, alternative = "greater")
  
  data.frame(
    overlap = a,
    module_size = length(A),
    odds_ratio = unname(ft$estimate),
    p_value = ft$p.value
  )
}

results_list <- list()

for (mod in unique(module_data$moduleColor)) {
  
  mod_probes <- module_data$probe[module_data$moduleColor == mod]
  
  res <- fisher_enrich(mod_probes, hormone_up, universe)
  res$module <- mod
  
  results_list[[mod]] <- res
}

module_results <- bind_rows(results_list) %>%
  arrange(p_value)

############################################
# 7) SAVE RESULTS
############################################

dir.create("results/module_analysis", showWarnings = FALSE, recursive = TRUE)

write.csv(
  module_results,
  "results/module_analysis/hormone_module_enrichment_probe_space.csv",
  row.names = FALSE
)

cat("\nTop enriched modules:\n")
print(head(module_results, 10))
