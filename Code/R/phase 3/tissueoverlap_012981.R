library(readxl)

# -----------------------------
# 1. Load and clean data
# -----------------------------
tissue_proteins <- read_excel("~/ACSEF_Endo2025/Code/R/phase 3/supplementary material.xlsx")

colnames(tissue_proteins) <- make.names(colnames(tissue_proteins))


# -----------------------------
# 2. Significant proteins (p < 0.05 + strong effect)
# -----------------------------
sig_proteins <- tissue_proteins[
  tissue_proteins$bbinomial.PValue < 0.05 &
    abs(tissue_proteins$log.Ratio) > 1,
]


# -----------------------------
# 3. Extract gene list
# -----------------------------
tissue_genes <- unique(na.omit(sig_proteins$Gene.Name))


# -----------------------------
# 4. Overlap with frozen candidate list
# -----------------------------
overlap <- intersect(candidate_genes, tissue_genes)

length(overlap)
overlap


# -----------------------------
# 5. Check direction of overlapping proteins
# -----------------------------
sig_proteins[
  sig_proteins$Gene.Name %in% overlap,
  c("Gene.Name", "log.Ratio")
]


# -----------------------------
# 6. Split proteins by direction (strong effect only)
# NOTE:
# log.Ratio < 0  → higher in endometriosis
# log.Ratio > 0  → higher in controls
# -----------------------------
protein_up_endo <- tissue_proteins[
  tissue_proteins$bbinomial.PValue < 0.05 &
    tissue_proteins$log.Ratio < -1,
]

protein_down_endo <- tissue_proteins[
  tissue_proteins$bbinomial.PValue < 0.05 &
    tissue_proteins$log.Ratio > 1,
]


# -----------------------------
# 7. Count them
# -----------------------------
nrow(protein_up_endo)
nrow(protein_down_endo)

# -----------------------------
# SAVE RESULTS
# -----------------------------

# 1. Save all significant proteins (strong effect)
write.csv(
  sig_proteins,
  "tissue_significant_proteins_strong.csv",
  row.names = FALSE
)

# 2. Save overlap gene list
write.csv(
  data.frame(Gene = overlap),
  "tissue_overlap_genes.csv",
  row.names = FALSE
)

# 3. Save overlap rows with stats
overlap_rows <- sig_proteins[
  sig_proteins$Gene.Name %in% overlap,
]

write.csv(
  overlap_rows,
  "tissue_overlap_rows.csv",
  row.names = FALSE
)

# 4. Save proteins up in endometriosis
write.csv(
  protein_up_endo,
  "tissue_proteins_up_in_endo.csv",
  row.names = FALSE
)

# 5. Save proteins down in endometriosis
write.csv(
  protein_down_endo,
  "tissue_proteins_down_in_endo.csv",
  row.names = FALSE
)



multiomic_genes <- unique(c(overlap_serum_up,
                            overlap_serum_down,
                            overlap))  # tissue overlap

write.csv(data.frame(Gene = multiomic_genes),
          "multiomic_candidate_genes.csv",
          row.names = FALSE)


translational_candidates <- c("MMP2","EFNA1","CRYAB","GRB7")

write.csv(data.frame(Gene=translational_candidates),
          "results/protein_gene_overlap/translational_shortlist.csv",
          row.names=FALSE)

