library(GEOquery)
library(stringr)

dir.create("Data/Processed", showWarnings = FALSE)

# Download and parse GEO series (gets the phenoData)
gse <- getGEO("GSE7305", GSEMatrix = TRUE)
gse <- gse[[1]]
pheno <- pData(gse)

# Keep columns we care about (names vary, so we search)
colnames(pheno)

# Condition: disease vs normal
# In this dataset, titles/characteristics usually contain "Disease" or "Normal"
condition <- ifelse(
  grepl("Disease", pheno$title, ignore.case = TRUE) | grepl("Disease", pheno$source_name_ch1, ignore.case = TRUE),
  "Endometriosis",
  "Control"
)

# Phase: pull from description text you found
# Often stored in 'description' or 'characteristics_ch1' depending on GEO formatting
phase_text <- paste(pheno$description, collapse = " ")
# But per-sample extraction needs the actual column, so try both:
phase <- rep(NA_character_, nrow(pheno))

if ("description" %in% colnames(pheno)) {
  phase <- ifelse(grepl("Follicular", pheno$description, ignore.case = TRUE), "Follicular",
                  ifelse(grepl("Luteal", pheno$description, ignore.case = TRUE), "Luteal", NA))
}

if (all(is.na(phase))) {
  # fallback: search all columns for the phrase
  alltxt <- apply(pheno, 1, paste, collapse = " | ")
  phase <- ifelse(grepl("Menstrual phase - Follicular", alltxt, ignore.case = TRUE), "Follicular",
                  ifelse(grepl("Menstrual phase - Luteal", alltxt, ignore.case = TRUE), "Luteal", NA))
}

meta <- data.frame(
  sample = rownames(pheno),           # GSM IDs
  condition = condition,
  phase = phase,
  stringsAsFactors = FALSE
)

# Clean factors
meta$condition <- factor(meta$condition, levels = c("Control", "Endometriosis"))
meta$phase <- factor(meta$phase, levels = c("Follicular", "Luteal"))

# Sanity checks
print(table(meta$condition, useNA = "ifany"))
print(table(meta$phase, useNA = "ifany"))
print(table(meta$condition, meta$phase, useNA = "ifany"))

write.csv(meta, "Data/Processed/GSE7305_metadata.csv", row.names = FALSE)
cat("Saved: Data/Processed/GSE7305_metadata.csv\n")
