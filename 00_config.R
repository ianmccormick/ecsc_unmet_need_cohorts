# =============================================================================
# 00_config.R  —  THE ONLY FILE YOUR COHORT NEEDS TO EDIT
# =============================================================================
#
# Incidence and progression of unmet need for cataract surgery, and mortality
# associated with unmet need: cohort analysis (eCSC modelling group, LSHTM)
#
# Work through sections 1-7 below. Each section says what to fill in.
# Then run:  source("run_all.R")
#
# Nothing in this file leaves your institution. Only the aggregate tables and
# model estimates written to outputs/<cohort_id>/ are returned to LSHTM, and
# you can inspect every file before sending.
#
# STANDARD NAMES
# The scripts use a fixed set of standard variable names and codes (e.g.
# participantId, right_distance_acuity_pinhole,
# lens_status_right = "lens_status_opacity").
# See data_dictionary.csv for every standard name, its meaning, whether
# it is required, and the allowed values.
# =============================================================================


# -----------------------------------------------------------------------------
# 1. COHORT DETAILS
# -----------------------------------------------------------------------------
cohort <- list(
  cohort_id   = "example_cohort",        # short, no spaces; used in file names
  cohort_name = "Example Eye Study",
  country     = "Countryland",
  region      = "",                      # e.g. GBD region, if known
  baseline_years = "2005-2007",
  contact_email  = ""
)

simulation <- getOption("ecsc.simulation", FALSE) # TRUE = simulate a cohort, FALSE = load your own data (section 2)

# -----------------------------------------------------------------------------
# 2. LOAD YOUR DATA
# -----------------------------------------------------------------------------
# The loader looks in `data_dir` and decides how to read your data:
#
#   OPTION A  two files  -> one row per exam (exams) + one row per person
#   OPTION B  one file   -> WIDE: one row per person, with baseline and
#                           follow-up columns side by side (e.g. va_re_bl,
#                           va_re_fu1). It is reshaped to one row per exam.
#                           (If the single file is already LONG, i.e. the
#                           person id repeats, it is split into exams and
#                           persons instead.)
#
# Normally you only need to edit the settings below. File names can be left
# as NULL to detect them automatically from the files in `data_dir`.

# --- EDIT START -------------------------------------------------------------
if(simulation) {
  data_dir <- "data/simulation_example/"
} else {
  data_dir <- "data/cleaned/"  # relative to the project root, or absolute path
}

# OPTION A: name both files
exams_file   <- NULL      # e.g. "simulated_exams.csv"
persons_file <- NULL      # e.g. "simulated_persons.csv"

# OPTION B: name the wide file - i.e the file containing one row per person with columns for each exam.
wide_file <- NULL         # e.g. "my_cohort.csv"

# Column-name ending that marks each examination in the wide file. Names are
# the exam_wave numbers (0 = baseline). Add one entry per follow-up.
# Example: va_re_bl, va_re_fu1, va_re_fu2
wave_suffixes <- c("0" = "_bl", "1" = "_fu1", "2" = "_fu2")

# --- EDIT END -------------------------------------------------------------

# ---- loader: no edits needed below ------------------------------------------
read_any <- function(f) {
  d <- rio::import(f, stringsAsFactors = FALSE)
  # drop Stata/SPSS value labels so tables from different waves combine cleanly
  d[] <- lapply(d, function(x) if (inherits(x, "haven_labelled")) as.vector(unclass(x)) else x)
  as.data.frame(d, stringsAsFactors = FALSE)
}

list_data_files <- function(dir) {
  ext <- "\\.(csv|tsv|txt|xlsx|xls|dta|sav|rds|parquet)$"
  f <- list.files(dir, pattern = ext, ignore.case = TRUE, full.names = TRUE)
  f[!grepl("^~\\$|^\\.", basename(f))]            # skip Excel lock / hidden files
}

id_column <- function() {
  if (exists("person_map") && !is.na(person_map[["participantId"]]))
    return(person_map[["participantId"]])
  "participantId"
}

# Option A with auto-detection: decide which of two files holds the exams
assign_two_files <- function(files) {
  d <- lapply(files, read_any)
  id <- id_column()
  has_id <- vapply(d, function(x) id %in% names(x), logical(1))
  if (!all(has_id))
    stop("The id column '", id, "' is not in: ",
         paste(basename(files[!has_id]), collapse = ", "),
         "\nSet person_map['participantId'] in section 3, or name the files in ",
         "exams_file / persons_file.", call. = FALSE)
  repeats <- vapply(d, function(x) anyDuplicated(x[[id]]) > 0, logical(1))
  if (sum(repeats) == 1) {
    i <- which(repeats)                                   # ids repeat = exams
  } else if (sum(grepl("exam", basename(files), ignore.case = TRUE)) == 1) {
    i <- grep("exam", basename(files), ignore.case = TRUE)
  } else {
    stop("Cannot tell which file holds the exams. Set exams_file and ",
         "persons_file in section 2.", call. = FALSE)
  }
  log_msg("Option A: exams = ", basename(files[i]), ", persons = ", basename(files[-i]))
  list(exams = d[[i]], persons = d[[-i]])
}

# Option B: reshape one-row-per-person data to one row per exam
wide_to_long <- function(wide, suffixes) {
  id <- id_column()
  if (!id %in% names(wide))
    stop("The id column '", id, "' is not in the wide file. Set ",
         "person_map['participantId'] in section 3.", call. = FALSE)

  pat <- paste0(gsub("([.|()^$*+?\\[\\]\\\\])", "\\\\\\1", suffixes), "$")
  cols_by_wave <- lapply(pat, function(p) grep(p, names(wide), value = TRUE))
  stems <- unique(unlist(Map(function(cols, p) sub(p, "", cols), cols_by_wave, pat)))
  if (!length(cols_by_wave[[1]]))
    stop("No columns end in the baseline suffix '", suffixes[1],
         "'. Check wave_suffixes in section 2.", call. = FALSE)
  empty <- names(suffixes)[lengths(cols_by_wave) == 0]
  if (length(empty)) log_msg("WARNING: no columns found for wave(s) ", paste(empty, collapse = ", "))

  # stems that only record time (days, dates): ignored when deciding whether
  # a follow-up exam actually took place
  time_stems <- if (exists("exam_map")) unname(exam_map[intersect(c("exam_days", "date"), names(exam_map))]) else character(0)
  clinical <- setdiff(stems, time_stems)

  waves <- Map(function(wave, p) {
    out <- data.frame(wide[[id]], exam_wave = as.integer(wave), stringsAsFactors = FALSE)
    names(out)[1] <- id
    for (s in stems) {
      col <- paste0(s, suffixes[[wave]])
      out[[s]] <- if (col %in% names(wide)) wide[[col]] else NA   # not measured at this wave
    }
    if (wave != names(suffixes)[1] && length(clinical)) {
      seen <- rowSums(!is.na(out[clinical]) & out[clinical] != "") > 0
      out <- out[seen, , drop = FALSE]                  # drop people not examined
    }
    out
  }, names(suffixes), pat)

  exams <- do.call(rbind, unname(waves))
  rownames(exams) <- NULL
  wave_cols <- unlist(cols_by_wave)
  persons <- wide[, setdiff(names(wide), wave_cols), drop = FALSE]
  log_msg("Option B: reshaped ", nrow(wide), " people into ", nrow(exams), " exams (",
          paste(table(exams$exam_wave), collapse = " / "), " per wave); exam variables: ",
          paste(stems, collapse = ", "))
  list(exams = exams, persons = persons)
}

load_cohort_data <- function() {
  path <- function(f) if (file.exists(f)) f else file.path(data_dir, f)

  if (!is.null(exams_file) && !is.null(persons_file)) {             # Option A, named
    log_msg("Option A: reading ", exams_file, " and ", persons_file)
    return(list(exams = read_any(path(exams_file)), persons = read_any(path(persons_file))))
  }

  if (!is.null(wide_file)) {
    files <- path(wide_file)
  } else {
    files <- list_data_files(data_dir)
    if (length(files) == 2) return(assign_two_files(files))        # Option A, detected
    if (length(files) != 1)
      stop("Found ", length(files), " data files in '", data_dir, "': ",
           paste(basename(files), collapse = ", "),
           "\nKeep one file (Option B) or two files (Option A) there, or name ",
           "them in section 2.", call. = FALSE)
  }

  d  <- read_any(files)
  id <- id_column()
  if (id %in% names(d) && anyDuplicated(d[[id]])) {                 # single LONG file
    log_msg("One file with repeated ids: treating ", basename(files), " as one row per exam")
    return(list(exams = d, persons = d[!duplicated(d[[id]]), , drop = FALSE]))
  }
  log_msg("Option B: reading ", basename(files), " as one row per person")
  wide_to_long(d, wave_suffixes)                                     # Option B
}

# -----------------------------------------------------------------------------
# 3. MAP YOUR COLUMN NAMES TO THE STANDARD NAMES
# -----------------------------------------------------------------------------
# Format:  standard_name = "your_column_name"
# Delete a line, or set it to NA, if you do not have that variable.
# Required variables are marked [R]. Of the two VA measures marked [R*] you need
# at least one (pinhole or best-corrected); both is best.

exam_map <- c(
  participantId = "participantId",            # [R] study ID (no direct identifiers)
  exam_wave     = "exam_wave",                # [R] 0 = baseline, 1 = first follow-up, ...
  exam_days     = "exam_days",                # [R] days from baseline exam (0 at baseline).
                                              #     If you have dates instead, map `date` and
                                              #     leave this NA: days are calculated for you.
  date          = NA,                         #     exam date (see date_format, section 5)
  exam_status   = "exam_status",              #     examined / not; if absent every row = examined

  right_distance_acuity_presenting     = "right_distance_acuity_presenting",
  left_distance_acuity_presenting      = "left_distance_acuity_presenting",
  right_distance_acuity_pinhole        = "right_distance_acuity_pinhole",        # [R*]
  left_distance_acuity_pinhole         = "left_distance_acuity_pinhole",         # [R*]
  right_distance_acuity_bestcorrected  = "right_distance_acuity_bestcorrected",  # [R*] after refraction
  left_distance_acuity_bestcorrected   = "left_distance_acuity_bestcorrected",   # [R*]

  lens_status_right = "lens_status_right",    # [R] or derive it in section 6
  lens_status_left  = "lens_status_left",     # [R]
  poor_vision_cause_right = "poor_vision_cause_right",   # principal cause per eye, if attributed
  poor_vision_cause_left  = "poor_vision_cause_left",
  other_pathology_right   = "other_pathology_right",     # TRUE if any non-cataract cause of VI
  other_pathology_left    = "other_pathology_left",      #   recorded (used when cause is missing)

  surgery_type_right      = "surgery_type_right",        # to exclude couching
  surgery_type_left       = "surgery_type_left",
  surgery_cataract_right  = "surgery_cataract_right",    # TRUE if eye has had cataract surgery
  surgery_cataract_left   = "surgery_cataract_left",     #   by this exam (any source)
  surgery_days_right      = "surgery_days_right",        # days from baseline to surgery, if known
  surgery_days_left       = "surgery_days_left"
)

person_map <- c(
  participantId      = "participantId",       # [R]
  age                = "age",                 # [R] age in years at BASELINE
  gender             = "gender",              # [R]
  clusterId          = "clusterId",           #     survey cluster (PSU)
  stratumId          = "stratumId",           #     survey stratum
  weight             = "weight",              #     baseline sampling weight
  vital_status_known = "vital_status_known",  # [R] TRUE if vital status at end of follow-up is known
  died               = "died",                # [R] TRUE if died during follow-up
  death_days         = "death_days",          #     days from baseline to death
  death_date         = NA,                    #     ... or date of death (then death_days = NA)
  baseline_date      = NA,                    #     needed only if you give death_date / date
  last_alive_days    = "last_alive_days",     #     days from baseline to last date known alive
  vital_status_days  = NA                     #     days from baseline to the date vital status was
                                              #     checked (alive or dead), e.g. the follow-up visit
                                              #     to each cluster. Used for deaths without a date.
)


# -----------------------------------------------------------------------------
# 4. MAP YOUR CODES TO THE STANDARD CODES
# -----------------------------------------------------------------------------
# Left side = YOUR value (as it appears in your data, as text).
# Right side = standard code. Values not listed are treated as missing
# and reported in the data-check output, so you can see what was missed.

gender_codes <- c(
  "female" = "female",   # e.g. "2" = "female", "F" = "female"
  "male"   = "male"
)

exam_status_codes <- c(
  "exam_status_examined"    = "exam_status_examined",
  "exam_status_unavailable" = "exam_status_unavailable",
  "exam_status_refused"     = "exam_status_refused",
  "exam_status_incapable"   = "exam_status_incapable"
)

# Standard lens status codes. If you grade lenses (e.g. LOCS III) rather than
# record a lens status, leave this as is and use derive_lens_status() in
# section 6 instead.
lens_status_codes <- c(
  "lens_status_normal"                = "lens_status_normal",
  "lens_status_opacity"               = "lens_status_opacity",
  "lens_status_pseudophakia_no_pco"   = "lens_status_pseudophakia_no_pco",
  "lens_status_pseudophakia_with_pco" = "lens_status_pseudophakia_with_pco",
  "lens_status_absent_with_surgery"   = "lens_status_absent_with_surgery",
  "lens_status_absent_no_surgery"     = "lens_status_absent_no_surgery",
  "lens_status_absent"                = "lens_status_absent",
  "lens_status_no_view"               = "lens_status_no_view"
)

# Only three cause codes affect the analysis:
#   poor_vision_cause_cataract_untreated
#   poor_vision_cause_cataract_surgical_complications
#   anything else (map all other causes to "poor_vision_cause_other")
# The detailed cause codes listed below are also recognised.
poor_vision_cause_codes <- c(
  "poor_vision_cause_cataract_untreated"              = "poor_vision_cause_cataract_untreated",
  "poor_vision_cause_cataract_surgical_complications" = "poor_vision_cause_cataract_surgical_complications",
  "poor_vision_cause_not_examined"                    = "poor_vision_cause_not_examined",
  "poor_vision_cause_other"                           = "poor_vision_cause_other",
  "poor_vision_cause_uncorrected_refractive_error"    = "poor_vision_cause_other",
  "poor_vision_cause_aphakia_uncorrected"             = "poor_vision_cause_other",
  "poor_vision_cause_glaucoma"                        = "poor_vision_cause_other",
  "poor_vision_cause_diabetic_retinopathy"            = "poor_vision_cause_other",
  "poor_vision_cause_age_related_macular_degeneration"= "poor_vision_cause_other",
  "poor_vision_cause_other_posterior_segment_disease" = "poor_vision_cause_other",
  "poor_vision_cause_other_corneal_opacity"           = "poor_vision_cause_other",
  "poor_vision_cause_trachomatous_corneal_opacity"    = "poor_vision_cause_other",
  "poor_vision_cause_pterygium"                       = "poor_vision_cause_other",
  "poor_vision_cause_phthisis"                        = "poor_vision_cause_other",
  "poor_vision_cause_onchocerciasis"                  = "poor_vision_cause_other",
  "poor_vision_cause_myopic_degeneration"             = "poor_vision_cause_other",
  "poor_vision_cause_other_globe_or_cns_abnormalities"= "poor_vision_cause_other"
)

surgery_type_codes <- c(
  "surgery_type_iol"      = "surgery_type_iol",
  "surgery_type_non_iol"  = "surgery_type_non_iol",
  "surgery_type_couching" = "surgery_type_couching",
  "surgery_type_no_view"  = "surgery_type_no_view"
)

# Values meaning TRUE / FALSE in logical columns (died, vital_status_known,
# surgery_cataract_*, other_pathology_*). Compared as lower-case text.
true_values  <- c("true", "t", "1", "yes", "y")
false_values <- c("false", "f", "0", "no", "n")


# -----------------------------------------------------------------------------
# 5. VISUAL ACUITY FORMAT AND DATES
# -----------------------------------------------------------------------------
# How VA is stored in your data. One of:
#   "logmar"     numeric logMAR, exact or banded (0 = 6/6, 0.3 = 6/12,
#                0.47 = 6/18, 1.0 = 6/60, 1.3 = 3/60)
#   "decimal"    decimal acuity (1.0 = 6/6, 0.5 = 6/12, 0.1 = 6/60)
#   "snellen"    text fractions such as "6/18" or "20/60"
# Set separately for each measure if they differ.
va_format <- c(
  presenting    = "logmar",
  pinhole       = "logmar",
  bestcorrected = "logmar"
)

# Text codes for vision below the chart (as they appear in your data) and the
# logMAR value to use. All are worse than 3/60, so the exact value does not
# change any state; it only has to be > 1.3.
va_special_codes <- c(
  "CF" = 2.0, "HM" = 2.3, "PL" = 2.7, "NPL" = 3.0
)

date_format <- "%Y-%m-%d"   # used only if you map `date`, `death_date`, `baseline_date`


# -----------------------------------------------------------------------------
# 6. OPTIONAL: DERIVE VARIABLES THAT NEED MORE THAN A RENAME
# -----------------------------------------------------------------------------
# These functions run on exams_raw AFTER renaming to standard names (so any
# columns you did not map keep their original names and can be used here).
# Return the data frame. Leave as is if not needed.

# Example: derive lens_status_* from LOCS III grades. Thresholds are set by the
# cohort and reported in the cohort description; the defaults below are a
# common choice (NO/NC >= 4, C >= 3, PSC >= 2), not a requirement.
derive_lens_status <- function(d) {
  # if (!"lens_status_right" %in% names(d)) {
  #   opac <- function(no, nc, c, p) (no >= 4 | nc >= 4 | c >= 3 | p >= 2)
  #   d$lens_status_right <- ifelse(d$pseudophakic_re, "lens_status_pseudophakia_no_pco",
  #                          ifelse(opac(d$locs_no_re, d$locs_nc_re, d$locs_c_re, d$locs_p_re),
  #                                 "lens_status_opacity", "lens_status_normal"))
  #   d$lens_status_left  <- ... same for left eye ...
  # }
  d
}

# Any other derivation you need (e.g. building other_pathology_* from AMD,
# glaucoma and DR grading columns).
derive_other <- function(d) {
  d
}


# -----------------------------------------------------------------------------
# 7. ANALYSIS SETTINGS
# -----------------------------------------------------------------------------
settings <- list(
  # Small-cell suppression is OFF by default (0). Set a threshold only if your
  # data-sharing agreement requires it, and tell LSHTM: counts from 1 to
  # (disclosure_threshold - 1) are then blanked in the tables, which loses
  # information from exactly the groups with few events.
  disclosure_threshold = 0,

  min_age = 40,                 # include participants aged >= min_age at baseline

  # Description of methods, reported in Table 1 / cohort description
  va_measure_description   = "Pinhole and best-corrected VA, ETDRS chart",
  lens_grading_description = "LOCS III at slit lamp",
  cause_rule_description   = "Principal cause per eye by examining ophthalmologist",

  # ---- Multi-state model options (match the eCSC group's reference script) ----
  # Periods (years since baseline) at which msm intensities may change, for
  # cohorts with long follow-up, e.g. c(5, 10). NULL = constant intensities.
  msm_period_cuts = NULL,
  # TRUE: one surgery intensity shared by all unmet-need states
  msm_share_surgery_unmet = FALSE,
  # TRUE: combine the two most severe unmet-need states (<6/60-3/60 and <3/60)
  # in the multi-state and mortality models. Use this if the run log or data_checks.csv says
  # the main model did not converge or a severe state has too few deaths.
  msm_merge_severe = FALSE,
  # Knots (years) for the linear-spline age sensitivity model
  msm_spline_knots = c(60, 70),
  # Hidden Markov sensitivity model: probability that the observed state is one
  # band away from the true state (NULL = do not fit). With two waves this
  # cannot be estimated, so it is fixed unless hmm_estimate_misc = TRUE.
  hmm_misclassification = 0.05,
  hmm_estimate_misc = FALSE,
  # Simulations for confidence intervals of annual transition probabilities
  n_sim = 1000,

  # Follow-up interval-length categories (years) for the aggregate tables.
  # NULL (default): no split, one set of rows per interval. Only set this if
  # follow-up within a wave spans more than about 3 years (the data checks
  # warn if so), e.g. c(0, 3, 6, 9, 12, Inf). Edges are [lower, upper).
  interval_breaks_years = NULL,

  # Run the sensitivity analyses in the plan (adds run time)
  run_sensitivity = TRUE
)
