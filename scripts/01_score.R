# Score SACT per cell in every cohort of config/cohorts.yml.
# Output: results/cells_<cohort>.csv.gz (cell, donor, timepoint, score)
# Usage: Rscript scripts/01_score.R [cohort ...]   (no argument = all cohorts)
source("R/sact.R")
cfg <- load_config(); genes <- load_signature(cfg); set.seed(cfg$seed)
todo <- commandArgs(TRUE); if (!length(todo)) todo <- names(cfg$cohorts)
dir.create("results", showWarnings = FALSE)

for (nm in todo) {
  co <- cfg$cohorts[[nm]]
  cells <- score_cohort(co, genes, cfg$method)
  fwrite(cells, sprintf("results/cells_%s.csv.gz", nm))
  cat(sprintf("%s: %d cells, %d donors\n", nm, nrow(cells), uniqueN(cells$donor)))
}
