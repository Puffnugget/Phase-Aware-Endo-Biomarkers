install.packages("cmapR")
library(cmapR)

ncs <- parse_gctx("~/ACSEF_Endo2025/Code/R/clue_info/clue/ncs.gct")
mat <- ncs@mat
scores <- mat[,1]
pert_info <- ncs@rdesc
colnames(pert_info)

results <- data.frame(
  compound = pert_info$pert_iname,
  score = scores
)

results <- results[order(results$score), ]  # most negative first

head(results, 20)

results_full <- data.frame(
  compound = pert_info$pert_iname,
  score = scores,
  pert_type = pert_info$pert_type,
  moa = pert_info$moa
)

# Keep only small molecules
results_cp <- results_full[results_full$pert_type == "trt_cp", ]

# Sort by most negative NCS
results_cp <- results_cp[order(results_cp$score), ]

head(results_cp, 20)


library(dplyr)

results_unique <- results_cp %>%
  group_by(compound) %>%
  summarise(
    best_score = min(score),
    moa = dplyr::first(moa)
  ) %>%
  arrange(best_score)

head(results_unique, 20)

