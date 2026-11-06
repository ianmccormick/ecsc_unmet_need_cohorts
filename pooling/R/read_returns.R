# =============================================================================
# pooling/R/read_returns.R — read what each cohort sent back into one standard
# structure, whichever route they used:
#   "code"     : results folder or .zip from run_all.R (tables + model estimates)
#   "template" : completed Excel template (tables only)
# =============================================================================

read_csv_if <- function(dir, name) {
  f <- file.path(dir, name)
  if (file.exists(f)) read.csv(f, stringsAsFactors = FALSE, check.names = FALSE) else NULL
}

as_num_cols <- function(df, cols) { for (c in intersect(cols, names(df))) df[[c]] <- suppressWarnings(as.numeric(df[[c]])); df }

COUNT_COLS <- c("cataract_free", "mild", "un_618_660", "un_660_360", "un_lt360", "operated", "died",
                "alive_not_reexamined", "vital_unknown", "total", "person_years",
                "interval_years_median", "interval_years_min", "interval_years_max")
MORT_COLS <- c("n", "vital_known_n", "died_n", "vital_unknown_n", "operations_n", "person_years")

read_code_return <- function(path) {
  dir <- path
  if (grepl("\\.zip$", path)) {
    dir <- file.path(tempdir(), sub("\\.zip$", "", basename(path)))
    dir.create(dir, showWarnings = FALSE)
    utils::unzip(path, exdir = dir, junkpaths = TRUE)
  }
  est <- readRDS(file.path(dir, "model_estimates.rds"))
  t1 <- read_csv_if(dir, "table1_cohort.csv")
  list(cohort_id = est$cohort$cohort_id, region = est$cohort$region, source = "code",
       cohort = t1, estimates = est,
       transitions = as_num_cols(read_csv_if(dir, "aggregate_template_age_sex.csv"), COUNT_COLS),
       mortality   = as_num_cols(read_csv_if(dir, "mortality_template_age_sex.csv"), MORT_COLS),
       final_wave_years = max(est$wave_days) / 365.25)
}

read_template_return <- function(path) {
  rd <- function(s) as.data.frame(readxl::read_excel(path, sheet = s))
  coh <- rd("cohort"); kv <- setNames(as.character(coh$value), coh$field)
  tr <- as_num_cols(rd("transitions"), COUNT_COLS)
  tr <- tr[rowSums(!is.na(tr[, intersect(COUNT_COLS, names(tr))])) > 0, ]     # drop empty rows
  mo <- as_num_cols(rd("mortality"), MORT_COLS)
  mo <- mo[!is.na(mo$n), ]
  # final wave from "1:5.1; 2:10.2"
  wm <- suppressWarnings(as.numeric(sub(".*:", "", strsplit(kv[["wave_median_years"]], ";")[[1]])))
  list(cohort_id = kv[["cohort_id"]], region = kv[["region"]], source = "template",
       cohort = as.data.frame(as.list(kv)), estimates = NULL, transitions = tr, mortality = mo,
       final_wave_years = if (length(wm) && !all(is.na(wm))) max(wm, na.rm = TRUE) else NA)
}

# Read every return in a folder: one sub-folder, .zip or .xlsx per cohort
read_all_returns <- function(returns_dir, regions = NULL) {
  items <- list.files(returns_dir, full.names = TRUE)
  out <- list()
  for (it in items) {
    r <- tryCatch({
      if (grepl("\\.xlsx$", it)) read_template_return(it)
      else if (grepl("\\.zip$", it) || dir.exists(it)) read_code_return(it)
      else NULL
    }, error = function(e) { message("Could not read ", basename(it), ": ", conditionMessage(e)); NULL })
    if (!is.null(r)) {
      if (!is.null(regions) && r$cohort_id %in% names(regions)) r$region <- regions[[r$cohort_id]]
      out[[r$cohort_id]] <- r
      message("Read ", r$cohort_id, " (", r$source, ")")
    }
  }
  out
}
