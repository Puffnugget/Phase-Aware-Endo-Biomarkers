luteal_up <- read.csv("results/hormone/GSE6364_luteal_up.csv", stringsAsFactors=FALSE)[,1]
luteal_down <- read.csv("results/hormone/GSE6364_luteal_down.csv", stringsAsFactors=FALSE)[,1]

luteal_up_genes <- mapIds(
  hgu133plus2.db,
  keys=luteal_up,
  column="SYMBOL",
  keytype="PROBEID",
  multiVals="first"
)

luteal_down_genes <- mapIds(
  hgu133plus2.db,
  keys=luteal_down,
  column="SYMBOL",
  keytype="PROBEID",
  multiVals="first"
)

luteal_up_genes <- unique(na.omit(luteal_up_genes))
luteal_down_genes <- unique(na.omit(luteal_down_genes))

endo_up <- read.csv(
  "results/protein_gene_overlap/tissue_proteins_up_in_endo.csv",
  stringsAsFactors = FALSE
)[,2]

endo_down <- read.csv(
  "results/protein_gene_overlap/tissue_proteins_down_in_endo.csv",
  stringsAsFactors = FALSE
)[,2]

endo_up <- unique(na.omit(endo_up))
endo_down <- unique(na.omit(endo_down))

endo_up <- unique(na.omit(endo_up))
endo_down <- unique(na.omit(endo_down))

hormone_endo_up <- intersect(endo_up, luteal_up_genes)
hormone_endo_down <- intersect(endo_down, luteal_down_genes)

length(hormone_endo_up)
length(hormone_endo_down)

write.csv(
  hormone_endo_up,
  "results/hormone/hormone_endo_up_overlap.csv",
  row.names=FALSE
)

write.csv(
  hormone_endo_down,
  "results/hormone/hormone_endo_down_overlap.csv",
  row.names=FALSE
)
