############################################
# Phase I FINAL: Probe-level ranking
# RNA-seq + Microarray + WGCNA
############################################

library(AnnotationDbi)
library(hgu133plus2.db)

options(stringsAsFactors = FALSE)

# ---------------------------
# 1. Load inputs
# ---------------------------

rna_de <- read.csv(
  "results/de/GSE135485_deseq2_results.csv",
  stringsAsFactors = FALSE
)

micro_de <- read.csv(
  "results/de/GSE7305_limma_results.csv",
  stringsAsFactors = FALSE
)

geneInfo <- read.csv(
  "results/wgcna/GSE7305_geneInfo.csv",
  stringsAsFactors = FALSE
)

wgcna_disease <- read.csv(
  "results/wgcna/GSE7305_disease_module_genes.csv",
  stringsAsFactors = FALSE
)

wgcna_luteal <- read.csv(
  "results/wgcna/GSE7305_luteal_module_genes.csv",
  stringsAsFactors = FALSE
)

# Safety checks
stopifnot("gene" %in% colnames(geneInfo))
stopifnot("X" %in% colnames(micro_de))

# ---------------------------
# 2. Significant sets
# ---------------------------

rna_sig <- rna_de[
  !is.na(rna_de$padj) &
    rna_de$padj < 0.05 &
    abs(rna_de$log2FoldChange) > 1,
]

rna_symbols <- unique(rna_sig$gene)
cat("RNA-seq significant SYMBOLS:", length(rna_symbols), "\n")

micro_sig <- micro_de[
  !is.na(micro_de$adj.P.Val) &
    micro_de$adj.P.Val < 0.05 &
    abs(micro_de$logFC) > 1,
]

micro_probes <- unique(micro_sig$X)
cat("Microarray significant PROBES:", length(micro_probes), "\n")

wgcna_disease_probes <- unique(wgcna_disease$gene)
wgcna_luteal_probes  <- unique(wgcna_luteal$gene)

cat("WGCNA disease probes:", length(wgcna_disease_probes), "\n")

# ---------------------------
# 3. Map RNA-seq SYMBOLS → PROBES
# ---------------------------

rna_map <- AnnotationDbi::select(
  hgu133plus2.db,
  keys = rna_symbols,
  keytype = "SYMBOL",
  columns = "PROBEID"
)

rna_probes <- unique(rna_map$PROBEID[!is.na(rna_map$PROBEID)])
cat("RNA-seq mapped PROBES:", length(rna_probes), "\n")

# ---------------------------
# 4. Candidate probe set (PROBE SPACE)
# ---------------------------

candidate_probes <- Reduce(
  intersect,
  list(rna_probes, micro_probes, wgcna_disease_probes)
)

cat("Candidate PROBES after intersection:", length(candidate_probes), "\n")

# Fallback if strict intersection is empty
if (length(candidate_probes) == 0) {
  cat("Fallback: RNA-seq mapped + WGCNA disease probes\n")
  candidate_probes <- intersect(rna_probes, wgcna_disease_probes)
}

# ---------------------------
# 5. Rank probes using ALL disease modules
# ---------------------------

rank_df <- geneInfo[geneInfo$gene %in% candidate_probes, , drop = FALSE]

kME_cols <- grep("^kME_", colnames(rank_df), value = TRUE)

rank_df[kME_cols] <- lapply(
  rank_df[kME_cols],
  function(x) suppressWarnings(as.numeric(x))
)

rank_df$max_kME <- apply(
  abs(as.matrix(rank_df[, kME_cols, drop = FALSE])),
  1,
  max,
  na.rm = TRUE
)

rank_df$luteal_associated <- rank_df$gene %in% wgcna_luteal_probes

rank_df <- rank_df[
  order(rank_df$max_kME, decreasing = TRUE),
]

cat("Ranked probes:", nrow(rank_df), "\n")

# ---------------------------
# 6. Map PROBES → SYMBOLS
# ---------------------------

probe_symbol_map <- AnnotationDbi::select(
  hgu133plus2.db,
  keys = rank_df$gene,
  keytype = "PROBEID",
  columns = "SYMBOL"
)

final_ranked <- merge(
  rank_df,
  probe_symbol_map,
  by.x = "gene",
  by.y = "PROBEID",
  all.x = TRUE
)

final_ranked <- final_ranked[
  order(final_ranked$max_kME, decreasing = TRUE),
]

# ---------------------------
# 7. Save outputs
# ---------------------------

dir.create("results/phase1", recursive = TRUE, showWarnings = FALSE)

write.csv(
  rank_df,
  "results/phase1/Phase1_ranked_probes.csv",
  row.names = FALSE
)

write.csv(
  final_ranked,
  "results/phase1/Phase1_ranked_probes_with_symbols.csv",
  row.names = FALSE
)

cat("Phase I ranking COMPLETE.\n")

# 1) Remove probes that map to multiple symbols (optional but recommended)
# keep only rows where each PROBEID has exactly 1 SYMBOL
probe_map_counts <- aggregate(SYMBOL ~ gene, data = final_ranked, FUN = function(x) length(unique(na.omit(x))))
colnames(probe_map_counts)[2] <- "nSymbols"

final_ranked2 <- merge(final_ranked, probe_map_counts, by = "gene", all.x = TRUE)
final_ranked2 <- final_ranked2[final_ranked2$nSymbols == 1, ]

# 2) For each SYMBOL, keep the best probe (highest max_kME)
final_ranked2 <- final_ranked2[order(final_ranked2$SYMBOL, -final_ranked2$max_kME), ]
gene_ranked <- final_ranked2[!duplicated(final_ranked2$SYMBOL), ]

# 3) Save gene level ranking
dir.create("results/phase1", recursive = TRUE, showWarnings = FALSE)
write.csv(gene_ranked, "results/phase1/Phase1_ranked_genes_genelevel.csv", row.names = FALSE)

# Quick view
head(gene_ranked[, c("SYMBOL", "gene", "max_kME", "luteal_associated")], 15)
cat("Gene level candidates:", nrow(gene_ranked), "\n")