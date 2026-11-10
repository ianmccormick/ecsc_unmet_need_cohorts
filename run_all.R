# =============================================================================
# run_all.R — run the full cohort analysis
#
#   1. Edit 00_config.R
#   2. In R, with the working directory set to this folder:  source("run_all.R")
#   3. Check the files in outputs/<cohort_id>/ and send the .zip to LSHTM
#
# Packages: msm, survival, survey (install.packages(c("msm","survey")) if needed)
# =============================================================================

.run_log <- character()
for (p in c("msm", "survival", "survey")) {
  if (!requireNamespace(p, quietly = TRUE)) stop("Please install package '", p, "': install.packages('", p, "')", call. = FALSE)
}

source(getOption("ecsc.config", "00_config.R"))   # option lets LSHTM run several configs
# quick test run without sensitivity analyses: options(ecsc.quick = TRUE) before sourcing
if (isTRUE(getOption("ecsc.quick"))) settings$run_sensitivity <- FALSE
for (f in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) source(f)

outdir <- file.path("outputs", cohort$cohort_id)
# start each run with an empty results folder, so files from earlier runs are
# not sent by mistake
if (dir.exists(outdir)) unlink(list.files(outdir, full.names = TRUE), recursive = TRUE)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
log_msg("Cohort: ", cohort$cohort_name, " (", cohort$cohort_id, ")")

# ---- 1. load and harmonise -----------------------------------------------------
raw <- load_cohort_data()

# Treat empty or blank text as missing, whatever loader the cohort used
# (read.csv, haven::read_dta and Excel imports can all return "" or spaces)
blank_to_na <- function(df) {
  ch <- vapply(df, is.character, logical(1))
  df[ch] <- lapply(df[ch], function(x) { x <- trimws(x); x[x == ""] <- NA; x })
  df
}
raw$exams   <- blank_to_na(raw$exams)
raw$persons <- blank_to_na(raw$persons)

h   <- harmonise(raw)

# ---- 2. states and analysis datasets --------------------------------------------
ad <- build_analysis_data(h, cause_rule = "main")
log_msg("Analysis sample: ", nrow(ad$persons), " persons; ", nrow(ad$intervals), " intervals")

# ---- 3. descriptive tables -------------------------------------------------------
write_tables(ad, outdir)

# ---- 4. incidence models ---------------------------------------------------------
msm_res <- run_msm_models(ad)
glm_res <- run_glm_models(ad)

# ---- 5. mortality models -----------------------------------------------------------
mort_res <- run_mortality_models(ad)

# ---- 6. sensitivity: alternative cause attribution (any lens opacity) -----------------
alt_res <- NULL
# Only informative if the cohort supplies cause of VI or other eye disease;
# otherwise "any lens opacity" is already the rule and the result is identical.
has_cause_info <- any(!is.na(unlist(h$exams[intersect(c("poor_vision_cause_right", "poor_vision_cause_left",
                                                         "other_pathology_right", "other_pathology_left"), names(h$exams))])))
if (isTRUE(settings$run_sensitivity) && !has_cause_info)
  log_msg("Sensitivity: cause rule skipped (no cause or other eye disease data, so it would match the main analysis)")
if (isTRUE(settings$run_sensitivity) && has_cause_info) {
  log_msg("Sensitivity: cause rule = any lens opacity")
  ad_alt <- build_analysis_data(h, cause_rule = "opacity_only")
  write.csv(suppress_counts(table2(ad_alt), c(OUTCOMES, "total")),
            file.path(outdir, "table2_transitions_cause_opacity_only.csv"), row.names = FALSE, na = "")
  merge <- isTRUE(settings$msm_merge_severe)
  md_alt <- build_msm_data(ad_alt, merge_34 = merge); sp <- msm_spec(merge_34 = merge)
  alt_res <- list(
    msm  = summarise_msm(fit_msm(md_alt, sp, settings$msm_period_cuts), sp, md_alt, "msm_cause_opacity_only"),
    glm  = lapply(GLM_TRANSITIONS, function(tr) fit_glm_one(ad_alt$intervals, tr, "exclude")),
    mort = fit_cloglog(mort_data(ad_alt), "cloglog_cause_opacity_only"))
}

# ---- 7. write model outputs ------------------------------------------------------------
bind <- function(x) { x <- Filter(Negate(is.null), x); if (length(x)) do.call(rbind, x) else NULL }
wcsv <- function(df, name) if (!is.null(df)) write.csv(df, file.path(outdir, name), row.names = FALSE, na = "")

msm_tests <- c("sex_lrt", "death_lrt", "age_death_lrt", "age_spline_lrt")
msm_all <- c(msm_res[setdiff(names(msm_res), c(msm_tests, "deaths_by_last_state"))], list(cause_opacity_only = alt_res$msm))
msm_all <- Filter(function(m) !is.null(m) && !isTRUE(m$failed), msm_all)
wcsv(bind(lapply(msm_all, `[[`, "params")),      "msm_parameters.csv")
wcsv(bind(lapply(msm_all, `[[`, "predictions")), "msm_predictions_Q_P1.csv")
wcsv(bind(lapply(msm_all, `[[`, "death_ratio")), "msm_death_intensity_ratio.csv")
wcsv(bind(msm_res[msm_tests]), "msm_likelihood_ratio_tests.csv")
wcsv(bind(lapply(msm_all, `[[`, "death_ratio_by_age")), "msm_death_intensity_ratio_by_age.csv")
wcsv(msm_res$deaths_by_last_state, "msm_deaths_by_last_state.csv")
# model checks for the main model (plan section 4.5)
wcsv(msm_res$main$model_check, "msm_check_observed_vs_expected.csv")
wcsv(msm_res$main$cuminc_check, "msm_check_cumulative_incidence.csv")

glm_tab <- bind(lapply(glm_res, function(r) {
  se <- sqrt(diag(r$vcov))
  data.frame(spec = r$spec, transition = r$transition, term = names(r$coef), estimate = r$coef, se = se,
             n = r$n, events = r$events, person_years = round(r$person_years, 1), row.names = NULL)
}))
glm_pred <- bind(lapply(glm_res, function(r) cbind(spec = r$spec, transition = r$transition, r$predictions)))
wcsv(glm_tab, "glm_coefficients.csv"); wcsv(glm_pred, "glm_predictions.csv")

mort_tab <- bind(c(lapply(mort_res, `[[`, "table"), list(alt_res$mort$table)))
wcsv(mort_tab, "mortality_hazard_ratios.csv")
wcsv(bind(lapply(mort_res, `[[`, "by_age")), "mortality_hazard_ratios_by_age.csv")

# Full estimates incl. variance-covariance matrices, for pooling at LSHTM
estimates <- list(
  cohort = cohort, settings = settings, created = Sys.time(), r_version = R.version.string,
  msm = lapply(msm_all, function(m) m[c("name", "converged", "minus2loglik", "n_params", "n_obs", "n_subjects",
                                        "params", "opt_par", "covmat", "predictions", "death_ratio", "death_ratio_by_age",
                                        "model_check", "cuminc_check", "spec")]),
  msm_tests = bind(msm_res[msm_tests]),
  msm_deaths_by_last_state = msm_res$deaths_by_last_state,
  glm = lapply(glm_res, function(r) r[c("spec", "transition", "coef", "vcov", "n", "events", "person_years", "predictions")]),
  glm_cause_opacity_only = Filter(Negate(is.null), alt_res$glm),
  mortality = Filter(function(r) !is.null(r$coef), c(lapply(mort_res, function(r) r[c("model", "coef", "vcov", "n", "events")]),
                     list(cloglog_cause_opacity_only = alt_res$mort[c("model", "coef", "vcov", "n", "events")]))),
  wave_days = ad$wave_days)
saveRDS(estimates, file.path(outdir, "model_estimates.rds"))

# Figures (never stop the run if one fails)
make_figures(outdir, estimates)

checks <- unique(bind(.checks$rows))
wcsv(checks, "data_checks.csv")
writeLines(.run_log, file.path(outdir, "run_log.txt"))
writeLines(capture.output(sessionInfo()), file.path(outdir, "session_info.txt"))

zipfile <- file.path("outputs", paste0(cohort$cohort_id, "_results_", format(Sys.Date(), "%Y%m%d"), ".zip"))
ok <- tryCatch({ utils::zip(zipfile, list.files(outdir, full.names = TRUE), flags = "-jq"); TRUE }, error = function(e) FALSE)
log_msg("Done. Outputs in ", outdir, if (ok) paste0("; zipped to ", zipfile) else "; please zip this folder manually")
log_msg("Please review every file before sending.",
        if (settings$disclosure_threshold > 1) paste0(" Counts below ", settings$disclosure_threshold, " are blank in tables.") else "")
