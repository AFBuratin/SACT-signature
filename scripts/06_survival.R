# Optional: Kaplan-Meier + Cox for cohorts whose clinical csv has time-to-event columns.
# Clinical csv columns: donor, time (days from infusion), event (1 = progression/relapse/death, 0 = censored).
# Landmark: patients are scored at outcome_timepoint, so only those still event-free at
# landmark_days (config, default 0) are kept and time is counted from there (avoids immortal-time bias).
# Split: % SACT-high above vs at/below the cohort median. Cox: per SD of % SACT-high.
# Cohorts with fewer than min_patients (default 10) are skipped: a KM on a handful of patients
# cannot reach a meaningful p-value.
# Output: results/survival_tests.csv, results/km_<cohort>.png
source("R/sact.R")
suppressPackageStartupMessages({ library(survival); library(ggplot2) })
cfg <- load_config()
pl <- fread("results/patient_level.csv")

res <- rbindlist(lapply(names(cfg$cohorts), function(nm) {
  co <- cfg$cohorts[[nm]]
  if (is.null(co$clinical) || is.null(co$outcome_timepoint)) return(NULL)
  clin <- fread(co$clinical)
  if (!all(c("time", "event") %in% names(clin))) return(NULL)
  lm <- if (is.null(co[["landmark_days"]])) 0 else co[["landmark_days"]]
  d <- merge(pl[cohort == nm & timepoint == co$outcome_timepoint],
             clin[, .(donor = as.character(donor), time, event)], by = "donor")
  d <- d[!is.na(time) & !is.na(event) & time > lm][, time := (time - lm) / 30.44]
  min_n <- if (is.null(co[["min_patients"]])) 10 else co[["min_patients"]]
  if (nrow(d) < min_n) { message(nm, ": ", nrow(d), " patients, below min_patients (", min_n, "); skipped"); return(NULL) }

  d[, group := factor(ifelse(pct_high > median(pct_high), "SACT-high (above median)", "SACT-low"),
                      c("SACT-low", "SACT-high (above median)"))]
  lr <- survdiff(Surv(time, event) ~ group, d); p_lr <- 1 - pchisq(lr$chisq, 1)
  cx <- summary(coxph(Surv(time, event) ~ scale(pct_high), d))$coefficients

  km <- survfit(Surv(time, event) ~ group, d)
  kd <- data.table(time = km$time, surv = km$surv, censor = km$n.censor > 0,
                   group = rep(sub("group=", "", names(km$strata)), km$strata))
  kd <- rbind(data.table(time = 0, surv = 1, censor = FALSE, group = levels(d$group)), kd)
  g <- ggplot(kd, aes(time, surv, colour = group)) + geom_step(linewidth = .8) +
    geom_point(data = kd[censor == TRUE], shape = 3, size = 2) +
    scale_colour_manual(values = c("SACT-low" = "#1f77b4", "SACT-high (above median)" = "#C8A400"), name = NULL) +
    annotate("text", x = Inf, y = 1, hjust = 1.05, vjust = 1, size = 3.4,
             label = sprintf("log-rank p = %.3f\nHR per SD = %.2f\nn = %d, %d events", p_lr, exp(cx[1, 1]), nrow(d), sum(d$event))) +
    labs(x = sprintf("Months from %s", if (lm > 0) paste0("day-", lm, " landmark") else "infusion"), y = "Event-free",
         title = sprintf("%s, %s: %% SACT-high", nm, co$outcome_timepoint)) +
    ylim(0, 1) + theme_classic(base_size = 11) + theme(legend.position = "bottom")
  ggsave(sprintf("results/km_%s.png", nm), g, width = 12, height = 10, units = "cm", dpi = 300)

  data.table(cohort = nm, timepoint = co$outcome_timepoint, landmark_days = lm, n = nrow(d), events = sum(d$event),
             logrank_p = p_lr, HR_per_SD = exp(cx[1, 1]), HR_low = exp(cx[1, 1] - 1.96 * cx[1, 3]),
             HR_high = exp(cx[1, 1] + 1.96 * cx[1, 3]), cox_p = cx[1, 5])
}))
if (!nrow(res)) stop("No cohort has a clinical csv with time + event columns (and enough patients)")
fwrite(res, "results/survival_tests.csv")
print(res[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)])
