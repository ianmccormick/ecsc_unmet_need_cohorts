# =============================================================================
# pooling/run_pooling.R — LSHTM: pool all cohort returns (not sent to cohorts)
#
# Put each cohort's return in pooling/returns/ as one of:
#   <cohort>_results_<date>.zip   (or the unzipped folder)  — from run_all.R
#   <cohort>.xlsx                                          — completed Excel template
# Optionally list regions in pooling/regions.csv (cohort_id,region) to
# override/supply each cohort's region.
# Then, from the project folder:  source("pooling/run_pooling.R")
# Results go to pooling/results/.
# Packages: metafor, lme4, expm, MASS, Matrix, readxl
# =============================================================================

for (p in c("metafor", "lme4", "expm", "MASS", "Matrix", "readxl"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Please install ", p, call. = FALSE)
for (f in list.files("pooling/R", full.names = TRUE)) source(f)

returns_dir <- getOption("ecsc.returns", "pooling/returns")
outdir <- getOption("ecsc.pool_out", "pooling/results")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
MIN_COHORTS_REGION <- 3

regions <- if (file.exists("pooling/regions.csv")) {
  rg <- read.csv("pooling/regions.csv", stringsAsFactors = FALSE); setNames(rg$region, rg$cohort_id)
} else NULL
returns <- read_all_returns(returns_dir, regions)
if (!length(returns)) stop("No returns found in ", returns_dir)
code_returns <- Filter(function(r) r$source == "code", returns)
w <- function(df, name) if (!is.null(df) && nrow(df)) write.csv(df, file.path(outdir, name), row.names = FALSE, na = "")

# ---- cohort overview (Table 1 across cohorts) ----------------------------------------
overview <- do.call(rbind, lapply(returns, function(r) data.frame(
  cohort = r$cohort_id, region = ifelse(is.null(r$region), "", r$region), source = r$source,
  n_transition_rows = if (is.null(r$transitions)) 0 else nrow(r$transitions),
  msm_converged = isTRUE(r$estimates$msm$main$converged),
  msm_severe_states_merged = isTRUE(r$estimates$msm$main$spec$merge_34))))
w(overview, "cohort_overview.csv")
T1_COLS <- c("cohort_id", "country", "region", "baseline_years", "n_followup_waves", "wave_median_years",
             "mean_followup_years", "examined_baseline_n", "reexamined_n", "died_n", "alive_not_reexamined_n",
             "vital_unknown_n", "date_of_death_available", "va_measure", "lens_grading", "cause_rule")
w(do.call(rbind, lapply(returns, function(r) {
  t1 <- r$cohort; if (is.null(t1)) t1 <- data.frame(row.names = 1)
  if ("cohort" %in% names(t1) && !"cohort_id" %in% names(t1)) t1$cohort_id <- t1$cohort
  for (c in setdiff(T1_COLS, names(t1))) t1[[c]] <- NA
  data.frame(source = r$source, lapply(t1[1, T1_COLS], as.character), check.names = FALSE)
})), "table1_all_cohorts.csv")

# ---- msm: pooled parameters and Table 4 -------------------------------------------------
regional <- function(fun_list, est) {
  rg <- sapply(est, `[[`, "region"); rg <- rg[!is.na(rg) & nzchar(rg)]
  tb <- table(rg); keep <- names(tb)[tb >= MIN_COHORTS_REGION]
  setNames(lapply(keep, function(g) fun_list(est[names(rg)[rg == g]])), keep)
}
msm_est <- msm_cohort_estimates(code_returns, "main")
msm_pooled <- pool_mv(msm_est, MSM_POOL_PARAMS)
w(pooled_param_table(msm_pooled, "global"), "msm_pooled_parameters.csv")
t4 <- msm_table4(msm_pooled)
if (!is.null(t4)) {
  w(t4, "table4_annual_transition_probabilities.csv")
  w(attr(t4, "death_ratio"), "msm_death_intensity_ratios_by_state.csv")
}
msm_reg <- regional(function(e) pool_mv(e, MSM_POOL_PARAMS), msm_est)
for (g in names(msm_reg)) {
  w(pooled_param_table(msm_reg[[g]], g), paste0("msm_pooled_parameters_", g, ".csv"))
  w(msm_table4(msm_reg[[g]]), paste0("table4_annual_transition_probabilities_", g, ".csv"))
}
# per-cohort log-intensities, for forest plots / heterogeneity checks
w(do.call(rbind, lapply(names(msm_est), function(c) data.frame(cohort = c, parameter = names(msm_est[[c]]$b),
  estimate = msm_est[[c]]$b, se = sqrt(diag(msm_est[[c]]$V)), row.names = NULL))), "msm_cohort_parameters.csv")
# sensitivity models pooled the same way
# effect modification by age in msm death: age-specific death ratios
e_ad <- msm_cohort_estimates(code_returns, "age_death")
if (length(e_ad)) {
  p_ad <- pool_mv(e_ad, MSM_AGE_DEATH_PARAMS)
  w(pooled_param_table(p_ad, "age_death"), "msm_pooled_parameters_sens_age_death.csv")
  w(msm_death_ratios_by_age(p_ad), "msm_death_intensity_ratios_by_age_sens.csv")
}
# merged_34 has states 1, 2, 3 = [<6/60], 4 = operated, 5 = died
# (age_spline is reported per cohort only: its age terms are not pooled into Table 4)
sens_params <- list(shared_death = MSM_POOL_PARAMS_SHARED, hmm = MSM_POOL_PARAMS,
                    sex = c(MSM_POOL_PARAMS, "female:1-2"), age50 = MSM_POOL_PARAMS, cause_opacity_only = MSM_POOL_PARAMS,
                    merged_34 = c("logbaseline:1-2", "logbaseline:2-3", "age_c:1-2", "mild:1-2",
                                  "logbaseline:1-5", "logbaseline:2-5", "logbaseline:3-5", "age_c:1-5"))
for (sm in names(sens_params)) {
  e <- if (sm == "merged_34") msm_cohort_estimates_merged(code_returns) else msm_cohort_estimates(code_returns, sm)
  if (length(e)) {
    pr <- intersect(sens_params[[sm]], Reduce(intersect, lapply(e, function(x) names(x$b))))
    ps <- pool_mv(e, pr)
    w(pooled_param_table(ps, sm), paste0("msm_pooled_parameters_sens_", sm, ".csv"))
    if (sm == "shared_death") w(msm_death_ratios(ps), "msm_death_intensity_ratios_sens_shared_death.csv")
  }
}

# Hidden Markov model vs main model on the SAME cohorts (the HMM may not be
# estimable in every cohort), so differences reflect the method, not which
# cohorts are included. Includes Table 4 probabilities from each.
e_hmm <- msm_cohort_estimates(code_returns, "hmm")
if (length(e_hmm)) {
  same <- names(e_hmm)
  e_main_same <- msm_est[intersect(names(msm_est), same)]
  if (length(e_main_same)) {
    p_main <- pool_mv(e_main_same, MSM_POOL_PARAMS); p_hmm <- pool_mv(e_hmm[names(e_main_same)], MSM_POOL_PARAMS)
    t4m <- msm_table4(p_main); t4h <- msm_table4(p_hmm)
    cmp <- rbind(data.frame(model = "main", t4m[, c("transition", "age", "p1", "lcl", "ucl")]),
                 data.frame(model = "hidden Markov", t4h[, c("transition", "age", "p1", "lcl", "ucl")]))
    cmp$cohorts <- length(e_main_same)
    cmp$cohorts_total <- length(msm_est)
    w(cmp[order(cmp$transition, cmp$age, cmp$model), ], "compare_main_vs_hmm_same_cohorts.csv")
  }
}

# ---- binomial regression ----------------------------------------------------------------
glm_preds <- list()
for (spec in c("main_excl_surgery", "main_surgery_event", "spline_excl_surgery", "ipw_excl_surgery", "age50_excl_surgery")) {
  if (spec == "spline_excl_surgery") next      # spline coefficients are not on a common basis; per-cohort predictions only
  ts <- glm_two_stage(code_returns, spec)
  glm_preds <- c(glm_preds, lapply(ts, `[[`, "pred"))
}
for (s in c("exclude", "event")) glm_preds <- c(glm_preds, lapply(glm_one_stage(returns, s), `[[`, "pred"))
w(do.call(rbind, glm_preds), "glm_pooled_annual_rates.csv")

# msm vs regression side by side (model checking, plan section 4.5)
if (!is.null(t4) && length(glm_preds)) {
  gp <- do.call(rbind, glm_preds)
  map <- c(incidence_free = "Incidence: cataract-free -> unmet need [<6/18-6/60]",
           incidence_mild = "Incidence: mild cataract -> unmet need [<6/18-6/60]",
           progression_2_3 = "Progression: [<6/18-6/60] -> [<6/60-3/60]",
           progression_3_4 = "Progression: [<6/60-3/60] -> [<3/60]")
  gp$transition <- map[gp$transition]
  cmp <- rbind(data.frame(analysis = "msm (pooled Q)", t4[, c("transition", "age", "p1", "lcl", "ucl")]),
               data.frame(analysis = gp$analysis, transition = gp$transition, age = gp$age, p1 = gp$p1, lcl = gp$p1_lcl, ucl = gp$p1_ucl))
  w(cmp[order(cmp$transition, cmp$age, cmp$analysis), ], "compare_msm_vs_regression.csv")
}

# ---- mortality: Table 6 --------------------------------------------------------------------
hr <- do.call(rbind, lapply(returns, cohort_log_hr))
w(hr, "mortality_cohort_log_hr.csv")
t6 <- pool_hr(hr)
# msm column: ratio of death intensities by current state (no value for mild,
# which is part of the "no unmet need" state in the multi-state model)
dr <- if (!is.null(t4)) attr(t4, "death_ratio") else NULL
if (!is.null(t6)) {
  t6$msm_death_intensity_ratio <- NA_character_
  if (!is.null(dr)) {
    m <- match(t6$state, dr$state)
    t6$msm_death_intensity_ratio <- ifelse(is.na(m), NA, sprintf("%.2f (%.2f-%.2f), %d cohorts",
                                           dr$ratio[m], dr$lcl[m], dr$ucl[m], dr$cohorts[m]))
  }
  w(t6, "table6_mortality_hazard_ratios.csv")
}
# Sensitivity: effect modification by age (state x continuous age interaction)
ai <- pool_age_interaction(returns)
if (!is.null(ai)) {
  w(ai$terms, "mortality_state_x_age_interaction.csv")
  w(ai$by_age, "mortality_hazard_ratios_by_age_sens.csv")
}

# Sensitivity: ignoring dates of death, in cohorts with individual data and dates
dv <- dates_vs_vital_status(code_returns)
if (!is.null(dv)) {
  w(dv$cohort, "mortality_cohort_log_hr_dates_vs_vital_status.csv")
  w(dv$pooled, "table6_mortality_hazard_ratios_sens_vital_status_only.csv")
}

# Sensitivity: same method (aggregate cloglog) for every cohort. The per-cohort
# file also shows, for code cohorts, how far this differs from their primary HR.
hr_same <- do.call(rbind, lapply(returns, cohort_log_hr_same_method))
w(hr_same, "mortality_cohort_log_hr_same_method.csv")
t6_same <- pool_hr(hr_same)
w(t6_same, "table6_mortality_hazard_ratios_sens_same_method.csv")

if (!is.null(hr)) {
  rg <- unique(hr$region[!is.na(hr$region) & nzchar(hr$region)])
  for (g in rg) if (length(unique(hr$cohort[hr$region == g])) >= MIN_COHORTS_REGION)
    w(pool_hr(hr[hr$region == g, ], g), paste0("table6_mortality_hazard_ratios_", g, ".csv"))
}

saveRDS(list(returns_overview = overview, msm_pooled = msm_pooled, msm_regional = msm_reg, table4 = t4,
             glm = glm_preds, hr = hr, table6 = t6, hr_same_method = hr_same, table6_same_method = t6_same, msm_death_ratio = dr), file.path(outdir, "pooled_results.rds"))
message("Pooled ", length(returns), " cohorts (", length(code_returns), " via code). Results in ", outdir)
