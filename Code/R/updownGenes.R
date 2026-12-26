############################################
# Phase II – Disease signature (UP/DOWN)
############################################

rna_de <- read.csv(
  "results/de/GSE135485_deseq2_results.csv",
  stringsAsFactors = FALSE
)

# Ensure numeric
rna_de$log2FoldChange <- as.numeric(rna_de$log2FoldChange)
rna_de$padj <- as.numeric(rna_de$padj)

# Keep valid rows only
rna_de2 <- rna_de[
  is.finite(rna_de$log2FoldChange) &
    is.finite(rna_de$padj),
]

# ---------------------------
# Tier 1 (preferred)
# ---------------------------
up_genes   <- rna_de2$gene[
  rna_de2$padj < 0.10 & rna_de2$log2FoldChange >  0.5
]

down_genes <- rna_de2$gene[
  rna_de2$padj < 0.10 & rna_de2$log2FoldChange < -0.5
]

cat("Tier 1 → up:", length(unique(up_genes)),
    "down:", length(unique(down_genes)), "\n")

# ---------------------------
# Tier 2 fallback
# ---------------------------
if (length(unique(down_genes)) == 0) {
  cat("Tier 1 produced 0 down genes. Relaxing thresholds...\n")
  
  up_genes <- rna_de2$gene[
    rna_de2$padj < 0.20 & rna_de2$log2FoldChange >  0.3
  ]
  
  down_genes <- rna_de2$gene[
    rna_de2$padj < 0.20 & rna_de2$log2FoldChange < -0.3
  ]
  
  cat("Tier 2 → up:", length(unique(up_genes)),
      "down:", length(unique(down_genes)), "\n")
}

# ---------------------------
# Rank-based fallback (last resort)
# ---------------------------
if (length(unique(down_genes)) == 0) {
  cat("Still 0 down genes. Using rank-based fallback.\n")
  
  up_genes <- head(
    rna_de2[order(-rna_de2$log2FoldChange), "gene"],
    100
  )
  
  down_genes <- head(
    rna_de2[order(rna_de2$log2FoldChange), "gene"],
    100
  )
}

# Final unique lists
up_genes   <- unique(up_genes)
down_genes <- unique(down_genes)

# ---------------------------
# Save
# ---------------------------
dir.create("results/phase2", recursive = TRUE, showWarnings = FALSE)

write.csv(
  data.frame(gene = up_genes),
  "results/phase2/up_genes.csv",
  row.names = FALSE
)

write.csv(
  data.frame(gene = down_genes),
  "results/phase2/down_genes.csv",
  row.names = FALSE
)

cat("Final disease signature saved:\n")
cat(" UP genes:", length(up_genes), "\n")
cat(" DOWN genes:", length(down_genes), "\n")

