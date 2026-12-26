# ------------------------------------------------
# Multi-module hub gene heatmap, aligned correctly
# ------------------------------------------------

library(pheatmap)
library(AnnotationDbi)
library(hgu133plus2.db)

dir.create("results/hub_plots", recursive = TRUE, showWarnings = FALSE)

# 1. Compute GS and MM
GS <- cor(datExpr, traitData$Endometriosis, use = "p")
MM <- cor(datExpr, MEs, use = "p")

# 2. Choose modules
modules_to_plot <- colnames(MEs)[c(22, 115, 187, 209)]
top_per_module <- 5

# 3. Collect hub probes with module labels in one table
hub_meta <- data.frame()

for (m in modules_to_plot) {
  df <- data.frame(
    probe = colnames(datExpr),
    MM = as.numeric(MM[, m]),
    GS = as.numeric(GS[, 1]),
    Module = m,
    stringsAsFactors = FALSE
  )
  
  df <- df[complete.cases(df), ]
  df$hubScore <- abs(df$MM) * abs(df$GS)
  df <- df[order(df$hubScore, decreasing = TRUE), ]
  df <- head(df, top_per_module)
  
  hub_meta <- rbind(hub_meta, df[, c("probe", "Module", "hubScore")])
}

# 4. Map probes to gene symbols
hub_meta$Gene <- mapIds(
  hgu133plus2.db,
  keys = hub_meta$probe,
  column = "SYMBOL",
  keytype = "PROBEID",
  multiVals = "first"
)

# 5. Remove unmapped and duplicate gene symbols, while keeping module labels aligned
hub_meta <- hub_meta[!is.na(hub_meta$Gene), ]
hub_meta <- hub_meta[!duplicated(hub_meta$Gene), ]

# 6. Order rows by module
hub_meta$Module <- factor(hub_meta$Module, levels = modules_to_plot)
hub_meta <- hub_meta[order(hub_meta$Module), ]

# 7. Build expression matrix from the ordered metadata
expr_multi <- datExpr[, hub_meta$probe]
expr_multi <- t(expr_multi)
rownames(expr_multi) <- hub_meta$Gene

# 8. Order columns by disease for a cleaner split
sample_order <- order(traitData$Endometriosis)
expr_multi <- expr_multi[, sample_order]

annotation_col <- data.frame(
  Disease = factor(
    traitData$Endometriosis[sample_order],
    levels = c(0, 1),
    labels = c("Control", "Endometriosis")
  )
)
rownames(annotation_col) <- colnames(expr_multi)

# 9. Row annotation from the same aligned metadata
annotation_row <- data.frame(Module = hub_meta$Module)
rownames(annotation_row) <- rownames(expr_multi)

# 10. Add row gaps between modules
module_sizes <- table(hub_meta$Module)
gaps_row <- cumsum(module_sizes)
gaps_row <- gaps_row[-length(gaps_row)]

# 11. Colors
ann_colors <- list(
  Disease = c(Control = "steelblue", Endometriosis = "firebrick"),
  Module = c(
    ME7 = "#00BA38",
    ME201 = "#F8766D",
    ME38 = "#619CFF",
    ME123 = "#C77CFF"
  )
)

# 12. Plot
png(
  "results/hub_plots/hub_gene_heatmap_modules_aligned.png",
  width = 2200,
  height = 1800,
  res = 200
)

pheatmap(
  expr_multi,
  scale = "row",
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  annotation_row = annotation_row,
  annotation_col = annotation_col,
  annotation_colors = ann_colors,
  gaps_row = gaps_row,
  show_colnames = FALSE,
  color = colorRampPalette(c("blue", "white", "red"))(100),
  main = "Hub Genes Across WGCNA Modules"
)

dev.off()

heatmap_matrix <- t(scale(t(expr_multi)))
write.csv(
  heatmap_matrix,
  "results/hub_plots/heatmap_scaled_values.csv"
)


