run_enrichment <- function(input_file, output_prefix, gene_col = 1) {
  
  cat("Processing:", input_file, "\n")
  
  df <- read.csv(input_file, stringsAsFactors = FALSE)
  
  genes_sym <- unique(na.omit(df[, gene_col]))
  
  cat("SYMBOL genes:", length(genes_sym), "\n")
  
  # convert SYMBOL → ENTREZ
  gene_map <- bitr(
    genes_sym,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
  )
  
  entrez_genes <- unique(na.omit(gene_map$ENTREZID))
  
  cat("Mapped ENTREZ:", length(entrez_genes), "\n")
  
  ego_bp <- enrichGO(
    gene = entrez_genes,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.10,
    readable = TRUE
  )
  
  er_react <- enrichPathway(
    gene = entrez_genes,
    organism = "human",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.10,
    readable = TRUE
  )
  
  out_dir <- paste0("results/enrichment/", output_prefix)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  write.csv(as.data.frame(ego_bp),
            paste0(out_dir, "/GO_BP.csv"),
            row.names = FALSE)
  
  write.csv(as.data.frame(er_react),
            paste0(out_dir, "/Reactome.csv"),
            row.names = FALSE)
  
  png(paste0(out_dir, "/GO_dotplot.png"), width = 1200, height = 900, res = 200)
  print(dotplot(ego_bp, showCategory = 20) +
          ggtitle(paste("GO BP enrichment:", output_prefix)))
  dev.off()
  
  png(paste0(out_dir, "/Reactome_dotplot.png"), width = 1200, height = 900, res = 200)
  print(dotplot(er_react, showCategory = 20) +
          ggtitle(paste("Candidate Genes - Pathway Enrichment:")))
  dev.off()
  
  cat("Finished:", output_prefix, "\n\n")
}


run_enrichment(
  "~/ACSEF_Endo2025/tissue_proteins_up_in_endo.csv",
  "tissue_up",
  gene_col = 2
)

run_enrichment(
  "results/protein_gene_overlap/tissue_proteins_down_in_endo.csv",
  "tissue_down",
  gene_col = 2
)

run_enrichment(
  "~/ACSEF_Endo2025/results/protein_gene_overlap/tissue_significant_proteins_strong.csv",
  "tissue_overlap",
  gene_col = 2
)

run_enrichment(
  "~/ACSEF_Endo2025/results/final_candidates/candidate_genes.csv",
  "candidate",
  gene_col=1
)
