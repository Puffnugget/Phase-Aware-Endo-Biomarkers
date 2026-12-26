############################################################
# PHASE III: Proteomic Integration Pipeline
############################################################

library(readxl)

dir.create("results/protein_gene_overlap", recursive = TRUE, showWarnings = FALSE)

############################################################
# 1. LOAD TISSUE PROTEOMICS DATA
############################################################

tissue_proteins <- read_excel(
  "~/ACSEF_Endo2025/Code/R/phase 3/supplementary material.xlsx"
)

colnames(tissue_proteins) <- make.names(colnames(tissue_proteins))

############################################################
# 2. SIGNIFICANT TISSUE PROTEINS
############################################################

sig_proteins <- tissue_proteins[
  tissue_proteins$bbinomial.PValue < 0.05 &
    abs(tissue_proteins$log.Ratio) > 1,
]

tissue_genes <- toupper(unique(na.omit(sig_proteins$Gene.Name)))

############################################################
# 3. OVERLAP WITH TRANSCRIPTOMIC CANDIDATES
############################################################

candidate_genes <- read.csv(
  "~/ACSEF_Endo2025/results/final_candidates/candidate_genes.csv",
  stringsAsFactors = FALSE
)[,1]

candidate_genes <- toupper(unique(na.omit(candidate_genes)))

overlap <- intersect(candidate_genes, tissue_genes)

cat("Tissue overlap:", length(overlap), "\n")

############################################################
# 4. CHECK PROTEIN DIRECTION
############################################################

sig_proteins[
  sig_proteins$Gene.Name %in% overlap,
  c("Gene.Name","log.Ratio")
]

############################################################
# 5. SPLIT TISSUE PROTEINS BY DIRECTION
############################################################

protein_up_endo <- tissue_proteins[
  tissue_proteins$bbinomial.PValue < 0.05 &
    tissue_proteins$log.Ratio < -1,
]

protein_down_endo <- tissue_proteins[
  tissue_proteins$bbinomial.PValue < 0.05 &
    tissue_proteins$log.Ratio > 1,
]

cat("Tissue proteins up in endometriosis:", nrow(protein_up_endo), "\n")
cat("Tissue proteins down in endometriosis:", nrow(protein_down_endo), "\n")

############################################################
# 6. SAVE TISSUE RESULTS
############################################################

write.csv(sig_proteins,
          "results/protein_gene_overlap/tissue_significant_proteins_strong.csv",
          row.names=FALSE)

write.csv(data.frame(Gene=overlap),
          "results/protein_gene_overlap/tissue_overlap_genes.csv",
          row.names=FALSE)

overlap_rows <- sig_proteins[
  sig_proteins$Gene.Name %in% overlap,
]

write.csv(overlap_rows,
          "results/protein_gene_overlap/tissue_overlap_rows.csv",
          row.names=FALSE)

write.csv(protein_up_endo,
          "results/protein_gene_overlap/tissue_proteins_up_in_endo.csv",
          row.names=FALSE)

write.csv(protein_down_endo,
          "results/protein_gene_overlap/tissue_proteins_down_in_endo.csv",
          row.names=FALSE)

############################################################
# 7. LOAD SERUM PROTEOMICS DATA
############################################################

serum <- read_excel(
  "~/ACSEF_Endo2025/Code/R/phase 3/Endometriosis Proteomic Analysis Tables (1).xlsx",
  skip=1
)

colnames(serum) <- make.names(colnames(serum))

serum$Gene.Name <- sub(".*GN=([^ ]+).*", "\\1", serum$Description)
serum$Gene.Name <- toupper(serum$Gene.Name)

############################################################
# 8. FILTER SIGNIFICANT SERUM PROTEINS
############################################################

serum_sig <- serum[!is.na(serum$ttest) & serum$ttest < 0.05, ]

cat("Significant serum proteins:", nrow(serum_sig), "\n")

serum_sig$Mean <- as.numeric(serum_sig$Mean)

############################################################
# 9. SPLIT BY FOLD CHANGE
############################################################

serum_up_endo   <- serum_sig[serum_sig$Mean > 1, ]
serum_down_endo <- serum_sig[serum_sig$Mean < -1, ]

cat("Serum proteins up in endometriosis:", nrow(serum_up_endo), "\n")
cat("Serum proteins down in endometriosis:", nrow(serum_down_endo), "\n")

############################################################
# 10. CLEAN DISEASE SIGNATURE
############################################################

disease_up <- read.csv(
  "~/ACSEF_Endo2025/results/phase2/up_genes.csv",
  stringsAsFactors=FALSE
)[,1]

disease_down <- read.csv(
  "~/ACSEF_Endo2025/results/phase2/down_genes.csv",
  stringsAsFactors=FALSE
)[,1]

disease_up_clean <- toupper(unique(trimws(na.omit(disease_up))))
disease_down_clean <- toupper(unique(trimws(na.omit(disease_down))))

serum_up_clean <- toupper(unique(trimws(serum_up_endo$Gene.Name)))
serum_down_clean <- toupper(unique(trimws(serum_down_endo$Gene.Name)))

############################################################
# 11. COMPUTE SERUM OVERLAPS
############################################################

overlap_serum_up <- intersect(disease_up_clean, serum_up_clean)
overlap_serum_down <- intersect(disease_down_clean, serum_down_clean)

# overall overlap ignoring direction
serum_genes <- unique(serum$Gene.Name)
disease_genes <- unique(c(disease_up_clean, disease_down_clean))
overlap_serum_all <- intersect(disease_genes, serum_genes)

cat("Serum overlap up:", length(overlap_serum_up), "\n")
cat("Serum overlap down:", length(overlap_serum_down), "\n")
cat("Total serum overlap:", length(overlap_serum_all), "\n")

############################################################
# 12. SAVE SERUM RESULTS
############################################################

write.csv(data.frame(Gene=overlap_serum_up),
          "results/protein_gene_overlap/overlap_serum_up_genes.csv",
          row.names=FALSE)

write.csv(data.frame(Gene=overlap_serum_down),
          "results/protein_gene_overlap/overlap_serum_down_genes.csv",
          row.names=FALSE)

write.csv(data.frame(Gene=overlap_serum_all),
          "results/protein_gene_overlap/overlap_serum_all_genes.csv",
          row.names=FALSE)

############################################################
# 13. MULTIOMIC CANDIDATE GENES
############################################################

multiomic_genes <- unique(c(
  overlap_serum_all,
  overlap
))

write.csv(data.frame(Gene=multiomic_genes),
          "results/protein_gene_overlap/multiomic_candidate_genes.csv",
          row.names=FALSE)

cat("Multiomic candidate genes:", length(multiomic_genes), "\n")

############################################################
# 14. TRANSLATIONAL SHORTLIST
############################################################

translational_candidates <- c("MMP2","EFNA1","CRYAB","GRB7")

write.csv(data.frame(Gene=translational_candidates),
          "results/protein_gene_overlap/translational_shortlist.csv",
          row.names=FALSE)

cat("Pipeline complete\n")

