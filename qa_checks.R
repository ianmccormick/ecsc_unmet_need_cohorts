# =============================================================================
# qa_checks.R — run the standard data quality checks only (no models; quick)
#
# Use at the end of data cleaning, and re-run after each fix:
#   options(ecsc.config = "config_mycohort.R")
#   source("qa_checks.R")
#
# Every cohort is checked against the same fixed limits (R/07_qa.R).
# Results:
#   outputs/<cohort_id>/qa_summary.csv     each check and how many were flagged
#   outputs/<cohort_id>/qa_plots.png       distributions to look over
#   outputs/<cohort_id>_qa_local/qa_flagged_ids.csv
#                                          participant IDs for each flag, to
#                                          find and fix records: keep locally
# The same checks run automatically at the start of run_all.R.
# =============================================================================
.run_log <- character()
source(getOption("ecsc.config", "00_config.R"))
for (f in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) source(f)
outdir <- file.path("outputs", cohort$cohort_id)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
log_msg("QA checks for: ", cohort$cohort_name, " (", cohort$cohort_id, ")")

raw <- load_cohort_data()
raw$exams   <- blank_to_na(raw$exams)
raw$persons <- blank_to_na(raw$persons)
h  <- harmonise(raw)
ad <- tryCatch(build_analysis_data(h, cause_rule = "main"), error = function(e) {
  log_msg("Could not classify states (", conditionMessage(e), "); state checks skipped"); NULL })
qa <- run_qa(h, ad, outdir, file.path("outputs", paste0(cohort$cohort_id, "_qa_local")), cohort$cohort_name)
print(qa[qa$n_flagged > 0, ], row.names = FALSE)
