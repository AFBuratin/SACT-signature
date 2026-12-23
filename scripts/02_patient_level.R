# Patient-level SACT: freeze each cohort's cut-off, then % SACT-high per donor x timepoint.
# Input:  results/cells_<cohort>.csv.gz
# Output: results/cutoffs.csv   (commit this: it is the frozen definition of SACT-high)
#         results/patient_level.csv
source("R/sact.R")
cfg <- load_config()

out <- Filter(Negate(is.null), lapply(names(cfg$cohorts), function(nm) {
  f <- sprintf("results/cells_%s.csv.gz", nm); if (!file.exists(f)) return(NULL)
  cells <- fread(f)
  cut <- unname(quantile(cells$score, cfg$high_quantile))
  list(cohort = nm, cutoff = cut,
       pl = patient_level(cells, cut, cfg$min_cells)[, cohort := nm])
}))

cuts <- rbindlist(lapply(out, function(o) data.table(cohort = o$cohort, method = cfg$method, quantile = cfg$high_quantile,
                                                     cutoff = o$cutoff, signature_version = cfg$signature_version)))
fwrite(cuts, "results/cutoffs.csv")
pl <- rbindlist(lapply(out, `[[`, "pl")); setcolorder(pl, "cohort")
fwrite(pl, "results/patient_level.csv")
print(cuts)
cat(nrow(pl), "donor x timepoint rows written\n")
