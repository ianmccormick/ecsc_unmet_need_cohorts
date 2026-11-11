# =============================================================================
# tools/make_cohort_bundle.R — zip the pack sent to cohorts (LSHTM use)
# Includes the guide, code, data dictionary, Excel template and simulator;
# excludes pooling/, tools/, data/, outputs/ and the analysis plan.
#   source("tools/make_cohort_bundle.R")  ->  ecsc_unmet_need_cohort_pack_<date>.zip
# =============================================================================
files <- c("README.md", "00_config.R", "run_all.R", "qa_checks.R", "data_dictionary.csv",
           list.files("R", full.names = TRUE), "simulate/simulate_cohort.R",
           "template/ecsc_unmet_need_aggregate_template.xlsx")
missing <- files[!file.exists(files)]
if (length(missing)) stop("Missing: ", paste(missing, collapse = ", "),
                          "\nRun tools/make_excel_template.R first if the template is missing.")
out <- paste0("ecsc_unmet_need_cohort_pack_", format(Sys.Date(), "%Y%m%d"), ".zip")
utils::zip(out, files, flags = "-q")
cat("Wrote", out, "with", length(files), "files\n")
