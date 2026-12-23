# Test patient-level SACT against outcome, per cohort and pooled.
# High SACT is expected in patients who relapse / progress (outcome = 1).
# Pooled test uses within-cohort percentile ranks, a permutation stratified by cohort,
# and a logistic model with a cohort term.
# Output: results/outcome_tests.csv
source("R/sact.R")
cfg <- load_config(); set.seed(cfg$seed)
pl <- fread("results/patient_level.csv")

d <- rbindlist(lapply(names(cfg$cohorts), function(nm) {
  co <- cfg$cohorts[[nm]]
  if (is.null(co$clinical) || is.null(co$outcome_timepoint)) return(NULL)
  clin <- fread(co$clinical)[, .(donor = as.character(donor), outcome)]
  merge(pl[cohort == nm & timepoint == co$outcome_timepoint], clin, by = "donor")
}))
if (!nrow(d)) stop("No cohort has clinical + outcome_timepoint set in config/cohorts.yml")
d[, nr := outcome == 1]

strat_perm <- function(x, y, g, B = 20000) {
  stat <- function(yy) sum(tapply(seq_along(x), g, function(i) mean(rank(x[i])[yy[i]]) - mean(rank(x[i])[!yy[i]])) * as.numeric(table(g)), na.rm = TRUE)
  obs <- stat(y); perm <- replicate(B, stat(ave(y, g, FUN = sample)))
  min(1, (sum(perm >= obs) + 1) / (B + 1) * 2)
}

res <- rbindlist(lapply(c("pct_high", "mean_score"), function(v) {
  per <- d[, .(n = .N, events = sum(nr), auc = auc_of(get(v), nr),
               p_wilcox = wilcox.test(get(v) ~ nr, exact = FALSE)$p.value), by = cohort]
  if (uniqueN(d$cohort) > 1) {
    d[, r := (rank(get(v)) - 0.5) / .N, by = cohort]
    fit <- glm(nr ~ scale(r) + cohort, binomial, d); fit0 <- glm(nr ~ cohort, binomial, d)
    per <- rbind(per, data.table(cohort = "pooled", n = nrow(d), events = sum(d$nr), auc = auc_of(d$r, d$nr),
                                 p_wilcox = NA, p_stratified = strat_perm(d$r, d$nr, d$cohort),
                                 OR_per_SD = exp(coef(fit)[2]), p_logistic = anova(fit0, fit, test = "LRT")[2, "Pr(>Chi)"]), fill = TRUE)
  }
  per[, measure := v]
}), fill = TRUE)
setcolorder(res, "measure")
fwrite(res, "results/outcome_tests.csv")
print(res[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)])
