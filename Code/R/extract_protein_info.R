############################
# 1. Standardize Gene Names
############################

rna_de$gene <- toupper(rna_de$gene)
tissue_proteins$Gene.Name <- toupper(tissue_proteins$Gene.Name)
serum_sig$Gene.Name <- toupper(serum_sig$Gene.Name)

translational_candidates <- toupper(translational_candidates)

############################
# 3. Tissue Proteomics Subset
############################

tissue_subset <- tissue_proteins[
  tissue_proteins$Gene.Name %in% translational_candidates,
  c("Gene.Name","log.Ratio","bbinomial.PValue")
]

colnames(tissue_subset) <- c("Gene",
                             "Tissue_Protein_logFC",
                             "Tissue_Protein_p")

############################
# 4. Serum Proteomics Subset
############################

serum_subset <- serum_sig[
  serum_sig$Gene.Name %in% translational_candidates,
  c("Gene.Name","Mean","ttest")
]

colnames(serum_subset) <- c("Gene",
                            "Serum_log2FC",
                            "Serum_p")

############################
# 5. Merge All Layers
############################

master_table <- Reduce(function(x, y) merge(x, y, by="Gene", all=TRUE),
                       list(rna_subset,
                            tissue_subset,
                            serum_subset))

############################
# 6. Add Secreted Annotation
############################

master_table$Secreted <- ifelse(master_table$Gene %in% c("MMP2","EFNA1","CRYAB"),
                                "Yes",
                                "Membrane")

############################
# 7. Save Final Table
############################

write.csv(master_table,
          "phase3_master_evidence_table.csv",
          row.names = FALSE)

master_table

