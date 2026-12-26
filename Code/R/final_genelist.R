############################################
# Freeze Final Candidate Gene List
############################################

suppressPackageStartupMessages({
  library(dplyr)
})

############################################
# 1) Load disease signature genes
############################################

disease_up <- read.csv(
  "results/phase2/up_genes.csv",
  stringsAsFactors = FALSE
)$gene

disease_down <- read.csv(
  "results/phase2/down_genes.csv",
  stringsAsFactors = FALSE
)$gene

############################################
# 2) Load hormone–disease module genes
############################################

ME5_genes <- read.csv(
  "results/module_gene_lists/ME5_genes.csv",
  stringsAsFactors = FALSE
)$gene_symbol

ME7_genes <- read.csv(
  "results/module_gene_lists/ME7_genes.csv",
  stringsAsFactors = FALSE
)$gene_symbol

############################################
# 3) Combine and clean
############################################

candidate_genes <- c(
  disease_up,
  disease_down,
  ME5_genes,
  ME7_genes
)

# Clean gene symbols
clean_symbol <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x[x == "" | is.na(x)] <- NA
  unique(na.omit(x))
}

candidate_genes <- clean_symbol(candidate_genes)

cat("Total frozen candidate genes:", length(candidate_genes), "\n")

############################################
# 4) Save frozen list
############################################

dir.create("results/final_candidates",
           showWarnings = FALSE,
           recursive = TRUE)

write.csv(
  data.frame(gene_symbol = candidate_genes),
  "results/final_candidates/candidate_genes.csv",
  row.names = FALSE
)

cat("\nCandidate gene list frozen and saved to:\n")
cat("results/final_candidates/candidate_genes.csv\n")

