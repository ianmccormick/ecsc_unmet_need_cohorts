# =============================================================================
# tools/investigate_msm_bias.R — does the msm recover the simulated truth?
# Fits only the main msm (separate death intensities) on large simulated
# cohorts under scenarios that switch off measurement noise and/or undated
# deaths. Truth (simulate_cohort.R): progression 2->3 = 0.06*exp(0.5a),
# 3->4 = 0.08*..., 4->5 = 0.10*...; death ratios vs no unmet need 1.3, 1.6, 2.0.
#   source("tools/investigate_msm_bias.R")      (LSHTM use; ~20 minutes)
# =============================================================================
source("00_config.R")
for (f in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) source(f)
root <- "test_run/bias"; dir.create(root, recursive = TRUE, showWarnings = FALSE)
scen <- list(
  A_as_before        = list(noise = 0.05, dated = 0.8),
  B_no_noise         = list(noise = 0,    dated = 0.8),
  C_all_dated        = list(noise = 0.05, dated = 1),
  D_no_noise_dated   = list(noise = 0,    dated = 1))
seeds <- getOption("ecsc.bias_seeds", c(11, 12))
n <- getOption("ecsc.bias_n", 6000)
truth <- data.frame(quantity = c("q 2-3 (age 65)", "q 3-4 (age 65)", "ratio 2-6/1-6", "ratio 3-6/1-6", "ratio 4-6/1-6"),
                    truth = c(0.08, 0.10, 1.3, 1.6, 2.0))
# NB simulator states are shifted by one (2 = mild): its 3->4 (0.08) is msm 2->3,
# its 4->5 (0.10) is msm 3->4
res <- list()
for (sn in names(scen)) for (sd in seeds) {
  out <- file.path(root, paste0(sn, "_", sd))
  options(ecsc.sim = c(list(seed = sd, n = n, out = out), scen[[sn]]))
  source("simulate/simulate_cohort.R", local = new.env())
  load_cohort_data <- function() list(exams = read.csv(paste0(out, "_exams.csv"), stringsAsFactors = FALSE),
                                      persons = read.csv(paste0(out, "_persons.csv"), stringsAsFactors = FALSE))
  .checks$rows <- list()
  ad <- build_analysis_data(harmonise(load_cohort_data()))
  md <- build_msm_data(ad); sp <- msm_spec()
  fit <- fit_msm(md, sp)
  if (is.null(fit)) next
  q <- msm::qmatrix.msm(fit, covariates = list(age_c = 0, mild = 0), ci = "none")
  rat <- sapply(2:4, function(s) q[s, 6] / q[1, 6])
  res[[length(res) + 1]] <- data.frame(scenario = sn, seed = sd, quantity = truth$quantity,
                                       estimate = c(q[2, 3], q[3, 4], rat), truth = truth$truth)
  message(sn, " seed ", sd, ": ", paste(round(c(q[2, 3], q[3, 4], rat), 3), collapse = " "))
}
res <- do.call(rbind, res)
summ <- aggregate(estimate ~ scenario + quantity + truth, res, mean)
summ$bias_pct <- round(100 * (summ$estimate / summ$truth - 1), 1)
summ <- summ[order(summ$quantity, summ$scenario), ]
write.csv(res, file.path(root, "bias_by_seed.csv"), row.names = FALSE)
write.csv(summ, file.path(root, "bias_summary.csv"), row.names = FALSE)
print(summ, row.names = FALSE)
