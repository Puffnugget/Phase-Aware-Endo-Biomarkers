library(hgu133plus2.db)
library(AnnotationDbi)

# Load limma results
micro_de <- read.csv(
  "results/de/GSE7305_limma_results.csv",
  stringsAsFactors = FALSE
)

# Ensure probe IDs are character
micro_de$X <- as.character(micro_de$X)

# Keep only valid probes
valid_probes <- micro_de$X[
  micro_de$X %in% keys(hgu133plus2.db, keytype = "PROBEID")
]

# Map probes to gene symbols
probe2gene <- AnnotationDbi::select(
  hgu133plus2.db,
  keys = valid_probes,
  columns = "SYMBOL",
  keytype = "PROBEID"
)

# Merge mapping back to limma results
micro_de_mapped <- merge(
  micro_de,
  probe2gene,
  by.x = "X",
  by.y = "PROBEID"
)

# Remove probes without gene symbols
micro_de_mapped <- micro_de_mapped[
  !is.na(micro_de_mapped$SYMBOL),
]

write.csv(
  micro_de_mapped,
  "results/de/GSE7305_limma_results_genes.csv",
  row.names = FALSE
)

cat("Mapped probes to genes:", nrow(micro_de_mapped), "\n")
####
wgcna <- read.csv(
  "results/wgcna/GSE7305_disease_module_genes.csv",
  stringsAsFactors = FALSE
)

wgcna$gene <- as.character(wgcna$gene)

valid_probes <- wgcna$gene[
  wgcna$gene %in% keys(hgu133plus2.db, keytype = "PROBEID")
]

probe2gene <- AnnotationDbi::select(
  hgu133plus2.db,
  keys = valid_probes,
  columns = "SYMBOL",
  keytype = "PROBEID"
)

wgcna_mapped <- merge(
  wgcna,
  probe2gene,
  by.x = "gene",
  by.y = "PROBEID"
)

wgcna_mapped <- wgcna_mapped[
  !is.na(wgcna_mapped$SYMBOL),
]

write.csv(
  wgcna_mapped,
  "results/wgcna/GSE7305_disease_module_genes_symbols.csv",
  row.names = FALSE
)

