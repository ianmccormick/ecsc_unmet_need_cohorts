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
# The scripts use RAAB7 variable names and codes wherever RAAB7 has an
# equivalent (e.g. participantId, right_distance_acuity_pinhole,
# lens_status_right = "lens_status_opacity"). Where RAAB7 has no equivalent
# (follow-up timing, death, best-corrected VA) new names in the same style are
# used. See data_dictionary.csv for every standard name, its meaning, whether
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


# -----------------------------------------------------------------------------
# 2. LOAD YOUR DATA
# -----------------------------------------------------------------------------
# Provide TWO data frames, using any code you like (read.csv, haven::read_dta,
# readxl::read_excel, a database query ...).
#
#  exams_raw   : ONE ROW PER PARTICIPANT PER EXAMINATION, including baseline.
#                Include a row for every baseline participant. Rows for
#                follow-up waves at which the person was not examined may be
#                included (with exam_status not "examined") or left out.
#
#  persons_raw : ONE ROW PER PARTICIPANT in the baseline sample: survey design
#                variables, vital status and death.
#
# Use OPTION A or OPTION B below and delete (or leave commented) the other.

load_cohort_data <- function() {
  # --- EDIT BELOW -----------------------------------------------------------

  # OPTION A: your data are already in two tables (one row per exam, and one
  # row per person). This is what the simulated example data use.
  exams_raw   <- read.csv("data/simulated_exams.csv",   stringsAsFactors = FALSE)
  persons_raw <- read.csv("data/simulated_persons.csv", stringsAsFactors = FALSE)

  # OPTION B: your data are WIDE (one row per person, with baseline and
  # follow-up columns side by side). Build one data frame per examination,
  # using the STANDARD names on the left (as below) so that section 3 needs no
  # changes for these columns. Replace the example names after "wide$" with
  # your own column names, and add any other exam variables you have
  # (presenting VA, best-corrected VA, cause, surgery ...) to every block.
  #
  # wide <- read.csv("data/my_cohort.csv", stringsAsFactors = FALSE)
  #
  # baseline <- data.frame(
  #   participantId = wide$id,
  #   exam_wave     = 0,
  #   exam_days     = 0,
  #   right_distance_acuity_pinhole = wide$pinva_re_bl,
  #   left_distance_acuity_pinhole  = wide$pinva_le_bl,
  #   lens_status_right = wide$lens_re_bl,
  #   lens_status_left  = wide$lens_le_bl,
  #   stringsAsFactors = FALSE)
  #
  # followup1 <- data.frame(
  #   participantId = wide$id,
  #   exam_wave     = 1,
  #   exam_days     = wide$days_to_fu1,      # days from baseline to this exam
  #   right_distance_acuity_pinhole = wide$pinva_re_fu1,
  #   left_distance_acuity_pinhole  = wide$pinva_le_fu1,
  #   lens_status_right = wide$lens_re_fu1,
  #   lens_status_left  = wide$lens_le_fu1,
  #   stringsAsFactors = FALSE)
  #
  # # copy the followup1 block for each further follow-up (exam_wave = 2, ...)
  #
  # exams_raw   <- rbind(baseline, followup1)   # one row per person per exam
  # persons_raw <- wide                         # one row per person
  #
  # In section 3, set exam_map entries for variables you do not have to NA.

  # --- EDIT ABOVE -----------------------------------------------------------
  list(exams = exams_raw, persons = persons_raw)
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

  surgery_type_right      = "surgery_type_right",        # to exclude couching, as in RAAB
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
# Right side = standard RAAB7 code. Values not listed are treated as missing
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

# RAAB7 lens status codes. If you grade lenses (e.g. LOCS III) rather than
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
# You may keep the detailed RAAB7 codes; they are all recognised.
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
#   "logmar"     numeric logMAR (0 = 6/6, 0.3 = 6/12, 1.0 = 6/60)
#   "decimal"    decimal acuity (1.0 = 6/6, 0.5 = 6/12, 0.1 = 6/60)
#   "snellen"    text fractions such as "6/18" or "20/60"
#   "raab"       RAAB banded logMAR (0.3, 0.47, 1, 1.3, 1.8, 3, 4)
# Set separately for each measure if they differ.
va_format <- c(
  presenting    = "raab",
  pinhole       = "raab",
  bestcorrected = "raab"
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
  # Intervals are split by these so that cohorts with variable follow-up can
  # be analysed on comparable intervals. Edges are [lower, upper).
  interval_breaks_years = c(0, 3, 6, 9, 12, Inf),

  # Run the sensitivity analyses in the plan (adds run time)
  run_sensitivity = TRUE
)
