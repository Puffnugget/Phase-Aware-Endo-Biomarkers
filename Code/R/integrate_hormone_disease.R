############################################
# Phase III – Hormone × Disease Integration
# FIXED: proper gene ID mapping + non-broken cleaning + nonzero universe
############################################

suppressPackageStartupMessages({
  library(dplyr)
})

############################################
# 0) HELPERS
############################################

# Elementwise cleaner for symbols (does NOT collapse length)
clean_symbol_vec <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- gsub("\\s+", "", x)
  x <- sub("^(.*?)(///|;|,).*$", "\\1", x)  # keep first symbol if multiple
  x[x == "" | is.na(x)] <- NA
  x
}

looks_like_gpl570_probe <- function(x) {
  any(grepl("_[sgx]_at$|_a_at$|_s_at$|_x_at$|_at$", x, ignore.case = TRUE), na.rm = TRUE)
}

looks_like_ensembl <- function(x) {
  any(grepl("^ENSG[0-9]+", x, ignore.case = TRUE), na.rm = TRUE)
}

map_gpl570_to_symbol <- function(probes) {
  if (!requireNamespace("AnnotationDbi", quietly = TRUE) ||
      !requireNamespace("hgu133plus2.db", quietly = TRUE)) {
    stop("Install Bioconductor packages: AnnotationDbi, hgu133plus2.db")
  }
  suppressPackageStartupMessages({
    library(AnnotationDbi)
    library(hgu133plus2.db)
  })
  sym <- AnnotationDbi::mapIds(
    hgu133plus2.db,
    keys = as.character(probes),
    keytype = "PROBEID",
    column = "SYMBOL",
    multiVals = "first"
  )
  clean_symbol_vec(unname(sym))
}

map_ensembl_to_symbol <- function(ens) {
  if (!requireNamespace("AnnotationDbi", quietly = TRUE) ||
      !requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
    stop("Install Bioconductor packages: AnnotationDbi, org.Hs.eg.db")
  }
  suppressPackageStartupMessages({
    library(AnnotationDbi)
    library(org.Hs.eg.db)
  })
  sym <- AnnotationDbi::mapIds(
    org.Hs.eg.db,
    keys = as.character(ens),
    keytype = "ENSEMBL",
    column = "SYMBOL",
    multiVals = "first"
  )
  clean_symbol_vec(unname(sym))
}

############################################
# 1) LOAD FULL RESULTS
############################################

hormone_full <- read.csv(
  "results/hormone/GSE6364_luteal_vs_follicular.csv",
  stringsAsFactors = FALSE
)

disease_full <- read.csv(
  "results/de/GSE135485_deseq2_results.csv",
  stringsAsFactors = FALSE
)

# Coerce numerics (DESeq2 files sometimes come in as character)
if ("log2FoldChange" %in% colnames(disease_full)) disease_full$log2FoldChange <- as.numeric(disease_full$log2FoldChange)
if ("padj" %in% colnames(disease_full)) disease_full$padj <- as.numeric(disease_full$padj)

############################################
# 2) MAP BOTH TABLES TO GENE SYMBOLS
############################################

# Hormone table: could be GPL570 probes or symbols depending on how you saved it
if (looks_like_gpl570_probe(hormone_full$gene)) {
  cat("Hormone gene IDs look like GPL570 probes. Mapping to SYMBOL...\n")
  hormone_full$symbol <- map_gpl570_to_symbol(hormone_full$gene)
} else {
  cat("Hormone gene IDs look like symbols. Cleaning...\n")
  hormone_full$symbol <- clean_symbol_vec(hormone_full$gene)
}

# Disease table: could be Ensembl or symbols
if (looks_like_ensembl(disease_full$gene)) {
  cat("Disease gene IDs look like Ensembl. Mapping to SYMBOL...\n")
  disease_full$symbol <- map_ensembl_to_symbol(disease_full$gene)
} else {
  cat("Disease gene IDs look like symbols. Cleaning...\n")
  disease_full$symbol <- clean_symbol_vec(disease_full$gene)
}

# Drop NA symbols
hormone_full <- hormone_full %>% filter(!is.na(symbol))
disease_full <- disease_full %>% filter(!is.na(symbol))

############################################
# 3) COLLAPSE TO ONE ROW PER SYMBOL (best row)
############################################

# Hormone: keep smallest adj.P.Val per symbol
hormone_gene <- hormone_full %>%
  group_by(symbol) %>%
  slice_min(adj.P.Val, n = 1, with_ties = FALSE) %>%
  ungroup()

# Disease: keep smallest padj per symbol (and require finite)
disease_gene <- disease_full %>%
  filter(is.finite(padj), is.finite(log2FoldChange)) %>%
  group_by(symbol) %>%
  slice_min(padj, n = 1, with_ties = FALSE) %>%
  ungroup()

############################################
# 4) DEFINE PROPER UNIVERSE (INTERSECTION)
############################################

universe <- intersect(hormone_gene$symbol, disease_gene$symbol)
cat("Universe size:", length(universe), "\n")

if (length(universe) < 1000) {
  cat("Warning: universe is small. Printing examples to debug:\n")
  cat("Hormone symbols example:\n"); print(head(hormone_gene$symbol, 10))
  cat("Disease symbols example:\n"); print(head(disease_gene$symbol, 10))
}

############################################
# 5) BUILD SYMMETRIC TOP SETS (TOP500 BY SIGN + P)
############################################

n <- 500

hormone_up <- hormone_gene %>%
  filter(symbol %in% universe, logFC > 0) %>%
  arrange(adj.P.Val) %>%
  head(n) %>%
  pull(symbol)

hormone_down <- hormone_gene %>%
  filter(symbol %in% universe, logFC < 0) %>%
  arrange(adj.P.Val) %>%
  head(n) %>%
  pull(symbol)

disease_up <- disease_gene %>%
  filter(symbol %in% universe, log2FoldChange > 0) %>%
  arrange(padj) %>%
  head(n) %>%
  pull(symbol)

disease_down <- disease_gene %>%
  filter(symbol %in% universe, log2FoldChange < 0) %>%
  arrange(padj) %>%
  head(n) %>%
  pull(symbol)

############################################
# 6) FISHER ENRICHMENT
############################################

fisher_enrich <- function(A, B, universe) {
  A <- intersect(unique(A), universe)
  B <- intersect(unique(B), universe)
  
  a <- length(intersect(A, B))
  b <- length(setdiff(A, B))
  c <- length(setdiff(B, A))
  d <- length(setdiff(universe, union(A, B)))
  
  mat <- matrix(c(a, b, c, d), nrow = 2, byrow = TRUE)
  ft <- fisher.test(mat, alternative = "greater")
  
  data.frame(
    overlap = a,
    A_size = length(A),
    B_size = length(B),
    universe = length(universe),
    odds_ratio = unname(ft$estimate),
    p_value = ft$p.value,
    stringsAsFactors = FALSE
  )
}

res_up_down <- fisher_enrich(hormone_up, disease_down, universe)
res_down_up <- fisher_enrich(hormone_down, disease_up, universe)

res_up_down$comparison <- "Luteal_UP vs Disease_DOWN"
res_down_up$comparison <- "Luteal_DOWN vs Disease_UP"

final_results <- rbind(res_up_down, res_down_up)
final_results <- final_results[, c("comparison", setdiff(colnames(final_results), "comparison"))]

############################################
# 7) SAVE
############################################

dir.create("results/integration", showWarnings = FALSE, recursive = TRUE)

write.csv(final_results, "results/integration/hormone_disease_enrichment.csv", row.names = FALSE)

write.csv(data.frame(gene = intersect(hormone_up, disease_down)),
          "results/integration/luteal_up_disease_down_genes.csv",
          row.names = FALSE)

write.csv(data.frame(gene = intersect(hormone_down, disease_up)),
          "results/integration/luteal_down_disease_up_genes.csv",
          row.names = FALSE)

cat("\nFinal enrichment results:\n")
print(final_results)

