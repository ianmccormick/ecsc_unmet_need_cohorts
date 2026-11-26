# =============================================================================
# tools/test_pooling.R — end-to-end test (LSHTM use)
# Simulates several cohorts with different rates and follow-up schedules,
# runs the cohort code on each, converts one cohort's tables into the Excel
# template (as a template-route cohort would send), then runs the pooling.
#   source("tools/test_pooling.R")       (several minutes)
# Needs: openxlsx (to fill in the Excel template), plus the cohort and pooling packages
# Everything is written under test_run/ (git-ignored).
# =============================================================================
root <- "test_run"
unlink(root, recursive = TRUE); dir.create(file.path(root, "returns"), recursive = TRUE)

cohorts <- list(
  list(id = "sim_a", region = "ssa", seed = 1, n = 3000, waves = c(0, 5, 10), rate_mult = 1.0),
  list(id = "sim_b", region = "ssa", seed = 2, n = 2500, waves = c(0, 6),     rate_mult = 1.3),
  list(id = "sim_c", region = "ssa", seed = 3, n = 3500, waves = c(0, 4, 8),  rate_mult = 0.8),
  list(id = "sim_d", region = "sa",  seed = 4, n = 3000, waves = c(0, 5),     rate_mult = 1.1)   # template route
)
cfg <- readLines("00_config.R")
for (co in cohorts) {
  message("=== ", co$id)
  options(ecsc.sim = list(seed = co$seed, n = co$n, waves = co$waves, rate_mult = co$rate_mult,
                          out = file.path(root, "data", co$id, "sim")))   # one folder per cohort
  source("simulate/simulate_cohort.R", local = new.env())
  cf <- sub('cohort_id   = "example_cohort"', sprintf('cohort_id   = "%s"', co$id), cfg, fixed = TRUE)
  cf <- sub('region      = ""', sprintf('region      = "%s"', co$region), cf, fixed = TRUE)
  # point the loader at this cohort's folder (its two files are detected automatically)
  cf <- c(cf, sprintf('data_dir <- "%s"', file.path(root, "data", co$id)))
  cfile <- file.path(root, paste0("config_", co$id, ".R")); writeLines(cf, cfile)
  options(ecsc.config = cfile, ecsc.quick = getOption("ecsc.test_quick", TRUE))   # FALSE: include sensitivity analyses
  source("run_all.R")
  od <- file.path("outputs", co$id)
  if (co$id != "sim_d") {
    file.copy(od, file.path(root, "returns"), recursive = TRUE)
  } else {
    # fill the Excel template from this cohort's tables, as a template cohort would
    wb <- openxlsx::loadWorkbook("template/ecsc_unmet_need_aggregate_template.xlsx")
    t1 <- read.csv(file.path(od, "table1_cohort.csv"))
    kv <- c(cohort_id = co$id, cohort_name = co$id, country = "Simland", region = co$region,
            baseline_years = "2010", n_followup_waves = t1$n_followup_waves, wave_median_years = t1$wave_median_years,
            examined_baseline_n = t1$examined_baseline_n, date_of_death_available = "TRUE", va_measure = "",
            lens_grading = "", cause_rule = "", contact_email = "")
    openxlsx::writeData(wb, "cohort", data.frame(value = unname(kv)), startCol = 2, startRow = 2, colNames = FALSE)
    tr <- read.csv(file.path(od, "aggregate_template_age_sex.csv"), check.names = FALSE)
    openxlsx::writeData(wb, "transitions", tr, startRow = 1)
    mo <- read.csv(file.path(od, "mortality_template_age_sex.csv"))
    openxlsx::writeData(wb, "mortality", mo, startRow = 1)
    openxlsx::saveWorkbook(wb, file.path(root, "returns", paste0(co$id, ".xlsx")), overwrite = TRUE)
  }
}
options(ecsc.config = NULL, ecsc.quick = NULL, ecsc.sim = NULL)
options(ecsc.returns = file.path(root, "returns"), ecsc.pool_out = file.path(root, "pooled"))
source("pooling/run_pooling.R")
options(ecsc.returns = NULL, ecsc.pool_out = NULL)
