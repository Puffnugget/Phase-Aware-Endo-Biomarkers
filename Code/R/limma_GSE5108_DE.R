############################################
# Limma Differential Expression Analysis
# Using Pre-Downloaded GEO Series Matrix
############################################

library(limma)
library(Biobase)
library(hgu133plus2.db)
library(pheatmap)

# ---------------------------
# 1. Load Series Matrix File
# ---------------------------

# Path to series matrix file
series_matrix_file <- "Data/Raw/GSE5108/GSE5108_Series_Matrix.txt"

# Parse the series matrix file
# This reads the custom GEO format
con <- file(series_matrix_file, "r")
lines <- readLines(con)
close(con)

# Find where expression data starts (after "!series_matrix_table_begin")
start_idx <- which(grepl("!series_matrix_table_begin", lines)) + 1
end_idx <- which(grepl("!series_matrix_table_end", lines)) - 1

# Extract expression data
expr_lines <- lines[start_idx:end_idx]

# Parse into matrix
expr_data <- read.table(
  text = expr_lines,
  header = TRUE,
  sep = "\t",
  row.names = 1,
  quote = "",
  check.names = FALSE
)

# Convert to numeric matrix
expr_matrix <- as.matrix(expr_data)

cat("Expression matrix dimensions:", dim(expr_matrix), "\n")

# ---------------------------
# 2. Extract Sample Metadata
# ---------------------------

# Extract sample names
sample_names_line <- lines[grepl("!Sample_geo_accession", lines)]
sample_names <- strsplit(sample_names_line, "\t")[[1]][-1]  # Remove first element

# Extract characteristics
char_lines <- lines[grepl("!Sample_characteristics_ch1", lines)]

# Create sample info data frame
sample_info <- data.frame(
  sample_id = sample_names,
  stringsAsFactors = FALSE
)

# View characteristics to understand structure
cat("Sample characteristic lines:\n")
print(substr(char_lines[1], 1, 200))  # Print first 200 chars

# ---------------------------
# 3. Parse Sample Characteristics
# ---------------------------

# Get the characteristics line (first one contains all sample info)
char_line <- char_lines[1]

# Split by tabs to get individual sample characteristics
char_split <- strsplit(char_line, "\t")[[1]]
# Remove the first element (column name)
char_split <- char_split[-1]

# Remove quotes
char_split <- gsub('"', '', char_split)

# View a few examples
cat("\nSample characteristics examples:\n")
print(char_split[1:3])

# Function to extract group from characteristics string
extract_group <- function(char_string) {
  if (grepl("endometrial biopsy|eutopic endometrium", char_string, ignore.case = TRUE)) {
    return("Control")
  } else if (grepl("endometriosis", char_string, ignore.case = TRUE)) {
    return("Endometriosis")
  } else {
    return("Unknown")
  }
}

# Apply to all samples
sample_info$group <- sapply(char_split, extract_group)

# Convert to factor with Control as reference
sample_info$group <- factor(
  sample_info$group,
  levels = c("Control", "Endometriosis")
)

# Function to extract cycle phase
extract_phase <- function(char_string) {
  if (grepl("proliferative", char_string, ignore.case = TRUE)) {
    if (grepl("late proliferative", char_string, ignore.case = TRUE)) {
      return("Late_Proliferative")
    } else if (grepl("early proliferative", char_string, ignore.case = TRUE)) {
      return("Early_Proliferative")
    } else {
      return("Proliferative")
    }
  } else if (grepl("secretory", char_string, ignore.case = TRUE)) {
    if (grepl("early secretory", char_string, ignore.case = TRUE)) {
      return("Early_Secretory")
    } else if (grepl("mid.?secretory", char_string, ignore.case = TRUE)) {
      return("Mid_Secretory")
    } else if (grepl("late secretory", char_string, ignore.case = TRUE)) {
      return("Late_Secretory")
    } else {
      return("Secretory")
    }
  } else if (grepl("luteal", char_string, ignore.case = TRUE)) {
    return("Luteal")
  } else {
    return("Unknown_Phase")
  }
}

sample_info$cycle_phase <- sapply(char_split, extract_phase)

# Function to extract disease severity
extract_severity <- function(char_string) {
  if (grepl("severe endometriosis", char_string, ignore.case = TRUE)) {
    return("Severe")
  } else if (grepl("moderate endometriosis", char_string, ignore.case = TRUE)) {
    return("Moderate")
  } else if (grepl("mild endometriosis", char_string, ignore.case = TRUE)) {
    return("Mild")
  } else if (grepl("minimal endometriosis", char_string, ignore.case = TRUE)) {
    return("Minimal")
  } else if (grepl("endometrial biopsy|eutopic", char_string, ignore.case = TRUE)) {
    return("Control")
  } else {
    return(NA)
  }
}

sample_info$severity <- sapply(char_split, extract_severity)

# Display sample grouping
cat("\n=== SAMPLE GROUPING ===\n")
print(data.frame(
  sample_id = sample_info$sample_id,
  group = sample_info$group,
  cycle_phase = sample_info$cycle_phase,
  severity = sample_info$severity
))

cat("\nGroup counts:\n")
print(table(sample_info$group))

cat("\nCycle phase distribution:\n")
print(table(sample_info$cycle_phase))

cat("\nDisease severity distribution:\n")
print(table(sample_info$severity, useNA = "ifany"))

# Check if any samples are "Unknown"
if (any(sample_info$group == "Unknown")) {
  warning("Some samples could not be classified!")
  print(sample_info[sample_info$group == "Unknown", ])
}

# ---------------------------
# 4. Check Data Preprocessing
# ---------------------------

# Check if log2 transformed
qx <- as.numeric(quantile(expr_matrix, c(0., 0.25, 0.5, 0.75, 0.99, 1.0), na.rm = TRUE))
LogC <- (qx[5] > 100) || (qx[6] - qx[1] > 50 && qx[2] > 0)

if (LogC) {
  cat("\nData is not log2 transformed. Applying log2...\n")
  expr_matrix[which(expr_matrix <= 0)] <- NA
  expr_matrix <- log2(expr_matrix)
} else {
  cat("\nData appears log2 transformed.\n")
}

# Create output directory
dir.create("results/limma", recursive = TRUE, showWarnings = FALSE)

# Save sample metadata
write.csv(
  sample_info,
  "results/limma/sample_metadata.csv",
  row.names = FALSE
)

# Visualize distribution
png("results/limma/boxplot_expression.png", width = 1000, height = 600)
par(mar = c(8, 4, 4, 2))
boxplot(
  expr_matrix,
  las = 2,
  main = "Expression Distribution",
  ylab = "Log2 Expression",
  cex.axis = 0.7
)
dev.off()

# ---------------------------
# 5. Design Matrix
# ---------------------------

# Ensure column names match sample order
stopifnot(all(sample_info$sample_id == colnames(expr_matrix)))

# Create design matrix (no intercept model)
design <- model.matrix(~0 + sample_info$group)
colnames(design) <- levels(sample_info$group)
rownames(design) <- sample_info$sample_id

cat("\n=== DESIGN MATRIX ===\n")
print(design)

# Verify balance
cat("\nSamples per group:\n")
print(colSums(design))

# ---------------------------
# 6. Fit Linear Model
# ---------------------------

# Fit model
fit <- lmFit(expr_matrix, design)

# Define contrast
contrast_matrix <- makeContrasts(
  Endo_vs_Control = Endometriosis - Control,
  levels = design
)

cat("\nContrast matrix:\n")
print(contrast_matrix)

# Apply contrasts
fit2 <- contrasts.fit(fit, contrast_matrix)

# Empirical Bayes moderation
fit2 <- eBayes(fit2)

# ---------------------------
# 7. Extract Results
# ---------------------------

# Get top table (all genes)
results <- topTable(
  fit2,
  coef = "Endo_vs_Control",
  number = Inf,
  adjust.method = "BH",
  sort.by = "P"
)

# Add probe IDs as column
results$ProbeID <- rownames(results)

# Summary
cat("\n=== DIFFERENTIAL EXPRESSION SUMMARY ===\n")
cat("Total probes tested:", nrow(results), "\n")
cat("Significant (padj < 0.05):", sum(results$adj.P.Val < 0.05, na.rm = TRUE), "\n")
cat("Upregulated (FC > 2, padj < 0.05):", 
    sum(results$adj.P.Val < 0.05 & results$logFC > 1, na.rm = TRUE), "\n")
cat("Downregulated (FC < 0.5, padj < 0.05):", 
    sum(results$adj.P.Val < 0.05 & results$logFC < -1, na.rm = TRUE), "\n")

# ---------------------------
# 8. Skip Annotations (Will convert manually later)
# ---------------------------

cat("\nSkipping automatic annotation - will convert probe IDs to HUGO symbols manually later\n")

# Keep just the probe IDs in results
results <- results[, c(
  "ProbeID",
  "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B"
)]

# Sort by p-value
results <- results[order(results$P.Value), ]
# ---------------------------
# 9. Save Results
# ---------------------------
# Save up/down gene lists (with probe IDs for now)
up_probes <- sig_results[sig_results$logFC > 1, "ProbeID"]
up_probes <- na.omit(unique(up_probes))

down_probes <- sig_results[sig_results$logFC < -1, "ProbeID"]
down_probes <- na.omit(unique(down_probes))

write.csv(
  data.frame(probe = up_probes),
  "results/limma/GSE5108_up_probes.csv",
  row.names = FALSE
)

write.csv(
  data.frame(probe = down_probes),
  "results/limma/GSE5108_down_probes.csv",
  row.names = FALSE
)

cat("\nProbe lists for manual conversion:\n")
cat("Up probes:", length(up_probes), "\n")
cat("Down probes:", length(down_probes), "\n")
# ---------------------------
# 10. Visualization
# ---------------------------

# Volcano plot
png("results/limma/volcano_plot.png", width = 800, height = 600)
plot(
  results$logFC,
  -log10(results$P.Value),
  pch = 20,
  cex = 0.5,
  col = "gray",
  main = "Endometriosis vs Control",
  xlab = "log2 Fold Change",
  ylab = "-log10 P-value"
)
# Highlight significant genes
sig_idx <- results$adj.P.Val < 0.05 & abs(results$logFC) > 1
points(
  results$logFC[sig_idx],
  -log10(results$P.Value[sig_idx]),
  pch = 20,
  col = "red",
  cex = 0.5
)
abline(h = 2.68, col = "blue", lty = 2)
abline(v = c(-1, 1), col = "blue", lty = 2)
legend("topright", 
       legend = c("Significant", "Not significant"),
       col = c("red", "gray"),
       pch = 20)
dev.off()

# MA plot
png("results/limma/ma_plot.png", width = 800, height = 600)
plotMA(fit2, main = "MA Plot: Endometriosis vs Control")
dev.off()

# Heatmap of top 50 genes
top_genes <- head(results[!is.na(results$SYMBOL), ], 50)$ProbeID
heatmap_data <- expr_matrix[top_genes, ]

# Add row labels with gene symbols
rownames(heatmap_data) <- results[match(top_genes, results$ProbeID), "SYMBOL"]

# Prepare annotation for heatmap
annotation_col <- data.frame(
  Group = sample_info$group,
  Phase = sample_info$cycle_phase,
  row.names = sample_info$sample_id
)

png("results/limma/heatmap_top50.png", width = 1000, height = 1200)
pheatmap(
  heatmap_data,
  scale = "row",
  annotation_col = annotation_col,
  show_rownames = TRUE,
  fontsize_row = 8,
  main = "Top 50 DE Genes"
)
dev.off()

cat("\n✓ Analysis complete!\n")
cat("Results saved to results/limma/\n")
cat("\nOutput files:\n")
cat("  - sample_metadata.csv\n")
cat("  - GSE5108_de_results_all.csv\n")
cat("  - GSE5108_de_results_significant.csv\n")
cat("  - GSE5108_up_genes.csv\n")
cat("  - GSE5108_down_genes.csv\n")
cat("  - boxplot_expression.png\n")
cat("  - volcano_plot.png\n")
cat("  - ma_plot.png\n")
cat("  - heatmap_top50.png\n")

