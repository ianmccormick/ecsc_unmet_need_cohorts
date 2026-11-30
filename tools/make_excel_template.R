# =============================================================================
# tools/make_excel_template.R — build the fill-in spreadsheet for cohorts that
# cannot run the R code (LSHTM use; cohorts receive the .xlsx).
# Column names match the CSVs written by run_all.R, so pooling/ reads both.
#   source("tools/make_excel_template.R")   ->  template/ecsc_unmet_need_aggregate_template.xlsx
# Needs: openxlsx
# =============================================================================
library(openxlsx)
source("00_config.R")
for (f in c("R/02_states.R", "R/03_tables.R")) source(f)

AGE_GROUPS <- c("40-49", "50-59", "60-69", "70-79", "80+")
SEXES <- c("female", "male")
br <- settings$interval_breaks_years
if (!length(br)) br <- c(0, 3, 6, 9, 12, Inf)   # example categories, used only if a cohort splits
LENGTHS <- sub("-y$", "+y", paste0(head(br, -1), "-", ifelse(is.infinite(br[-1]), "", br[-1]), "y"))

wb <- createWorkbook()
hdr <- createStyle(textDecoration = "bold", fgFill = "#DCE6F1", border = "bottom", wrapText = TRUE)
inp <- createStyle(fgFill = "#FFF9DB")
wrap <- createStyle(wrapText = TRUE, valign = "top")
title <- createStyle(textDecoration = "bold", fontSize = 14)

# ---- Start here --------------------------------------------------------------
start <- c(
  "Unmet need for cataract surgery: aggregate data template (eCSC modelling group, LSHTM)",
  "",
  "WHICH ROUTE IS RIGHT FOR YOUR COHORT?",
  "1. Can you share de-identified individual participant data with LSHTM?",
  "     YES -> please do (preferred). Use the variable list in data_dictionary.csv. You do not need this spreadsheet.",
  "     NO  -> go to 2.",
  "2. Can someone run R (version 4.1 or later) on the data?",
  "     YES -> please run the R code package instead (README.md). It fills these tables for you AND fits the models locally,",
  "            so your cohort contributes fully to every analysis. You do not need this spreadsheet.",
  "     NO  -> go to 3.",
  "3. Can someone produce cross-tabulations (Stata, SPSS, SAS, Excel)?",
  "     YES -> fill in this spreadsheet, following the 'definitions' sheet exactly.",
  "     NO  -> please contact LSHTM to discuss.",
  "",
  "HOW TO FILL IN THIS SPREADSHEET",
  "- Yellow cells are for you to fill. Do not rename sheets or columns.",
  "- Sheet 'cohort': describe the cohort and methods.",
  "- Sheet 'flow': numbers at each exclusion step.",
  "- Sheet 'transitions': counts of state at the start of each interval by status at the end of it.",
  "     One row per interval x interval-length category x age group x sex x starting state.",
  "     Rows are provided for interval 0-1; copy the block for each further interval (e.g. 1-2).",
  "- Sheet 'mortality': deaths, vital status, operations and person-years by BASELINE state, age group and sex.",
  "- Sheet 'implausible': improvements without surgery AS OBSERVED, before carrying the worst state forward.",
  "- Enter 0 for zero counts; do not leave count cells blank.",
  "",
  "DECISIONS WITHIN THIS ROUTE",
  "- Lens status or grading per eye? NO -> the cohort cannot be used (lens opacity is needed to identify cataract).",
  "- Pinhole or best-corrected VA?    NO -> the cohort cannot be used (presenting VA alone cannot separate cataract from refractive error).",
  "- Dates of death known?            YES -> give person_years in 'mortality'.  NO -> leave person_years blank.",
  "- Cause of VI recorded per eye?    YES -> use it.  NO -> count VI as due to cataract if lens opacity and no other pathology recorded.",
  "- Pinhole and BCVA both measured?  Use the better of the two in each eye.",
  "- Follow-up within a wave spans more than about 3 years?  Split rows by interval_length",
  "     (categories on the 'lists' sheet). Otherwise leave interval_length blank.",
  "- More than one follow-up?         One block of rows per consecutive pair of examinations (0-1, 1-2, ...).",
  "",
  "Return the completed file to LSHTM. Questions: see contact in the data-sharing agreement.")
addWorksheet(wb, "start_here")
writeData(wb, "start_here", data.frame(x = start), colNames = FALSE)
addStyle(wb, "start_here", title, rows = 1, cols = 1)
addStyle(wb, "start_here", createStyle(textDecoration = "bold"), rows = which(start %in% c("WHICH ROUTE IS RIGHT FOR YOUR COHORT?", "HOW TO FILL IN THIS SPREADSHEET", "DECISIONS WITHIN THIS ROUTE")), cols = 1, gridExpand = TRUE)
setColWidths(wb, "start_here", 1, 140)

# ---- definitions ---------------------------------------------------------------
defs <- data.frame(
  item = c("Population", "Exclusions", "VA used", "VA bands", "Operated eye", "Operable eye at threshold T",
           "Unmet need at threshold T (z case)", names(STATE_LABELS)[1:6], "No regression", "Intervals",
           "Interval length", "Outcome at end of interval", "person_years (transitions)",
           "interval_years_* (transitions)"),
  definition = c(
    "Participants examined at baseline, aged 40 or over, sex known",
    "Cataract surgery in either eye before baseline; baseline state not classifiable (no VA in either eye)",
    "Each eye: the better (lower logMAR) of pinhole and best-corrected VA",
    ">=6/12 | <6/12 to >=6/18 | <6/18 to >=6/60 | <6/60 to >=3/60 | <3/60",
    "Aphakia (not couching) or pseudophakia, or no view of lens with cataract surgical complications as cause",
    "Lens opacity AND cataract the cause of VI in that eye AND VA worse than T",
    "VA worse than T in BOTH eyes AND neither eye operated AND at least one eye operable at T",
    "Not an unmet-need case at 6/12 (includes people with VI from other causes)",
    "Unmet need at 6/12 but not at 6/18",
    "Unmet need at 6/18 but not at 6/60",
    "Unmet need at 6/60 but not at 3/60",
    "Unmet need at 3/60",
    "Either eye operated (first eye is enough)",
    "Within each person the state never improves: if an examination looks better than an earlier one, keep the earlier, worse state. Applies to 'transitions' and 'mortality'; 'implausible' reports the states as observed",
    "Each consecutive pair of examinations a person attended (0-1, 1-2; 0-2 if wave 1 was missed). People last examined before the final wave get one further interval to the next wave, with outcome died / alive not re-examined / vital status unknown",
    "Actual years between the two examinations; for people not re-examined, years to the next wave's median examination date",
    "State at the next examination, or: died (died before the next wave, or undated death), alive_not_reexamined, vital_unknown",
    "Sum over the row of years from the start of the interval to re-examination, death, or the next wave",
    "Median, minimum and maximum interval length among those re-examined in the row"),
  stringsAsFactors = FALSE)
defs$item <- ifelse(defs$item %in% names(STATE_LABELS), paste0(defs$item, " = ", STATE_LABELS[defs$item]), defs$item)
addWorksheet(wb, "definitions")
writeData(wb, "definitions", defs, headerStyle = hdr)
setColWidths(wb, "definitions", 1:2, c(45, 120))
addStyle(wb, "definitions", wrap, rows = 2:(nrow(defs) + 1), cols = 1:2, gridExpand = TRUE)

# ---- cohort ------------------------------------------------------------------------
coh <- data.frame(field = c("cohort_id", "cohort_name", "country", "region", "baseline_years", "n_followup_waves",
                            "wave_median_years", "examined_baseline_n", "date_of_death_available",
                            "va_measure", "lens_grading", "cause_rule", "contact_email"),
                  value = "",
                  description = c("Short ID, no spaces", "", "", "GBD region if known", "e.g. 2005-2007",
                                  "Number of follow-up examinations", "e.g. 1:5.1; 2:10.2 (wave: median years from baseline)",
                                  "Analysis sample (after exclusions)", "TRUE / FALSE",
                                  "Chart, pinhole and/or refraction", "e.g. LOCS III, grade thresholds for opacity",
                                  "How cause of VI was attributed", ""))
addWorksheet(wb, "cohort")
writeData(wb, "cohort", coh, headerStyle = hdr)
addStyle(wb, "cohort", inp, rows = 2:(nrow(coh) + 1), cols = 2)
setColWidths(wb, "cohort", 1:3, c(28, 40, 70))

# ---- flow ---------------------------------------------------------------------------
flow <- data.frame(step = c("Baseline sample", "Examined at baseline", "... and aged >= 40", "... and sex known",
                            "... and not operated before baseline", "   excluded: operated before baseline",
                            "... and baseline state classifiable (analysis sample)"), n = NA_integer_)
addWorksheet(wb, "flow")
writeData(wb, "flow", flow, headerStyle = hdr)
addStyle(wb, "flow", inp, rows = 2:(nrow(flow) + 1), cols = 2)
setColWidths(wb, "flow", 1:2, c(55, 12))

# ---- transitions ------------------------------------------------------------------------
tr <- expand.grid(from_state = FROM_STATES, gender = SEXES, age_group = AGE_GROUPS, stringsAsFactors = FALSE)
tr <- data.frame(interval = "0-1", interval_length = "", age_group = tr$age_group, gender = tr$gender,
                 from_state = tr$from_state, stringsAsFactors = FALSE)
for (o in c(OUTCOMES, "total", "person_years", "interval_years_median", "interval_years_min", "interval_years_max"))
  tr[[o]] <- NA_real_
addWorksheet(wb, "transitions")
writeData(wb, "transitions", tr, headerStyle = hdr)
nr <- nrow(tr) + 1
addStyle(wb, "transitions", inp, rows = 2:nr, cols = c(2, 6:ncol(tr)), gridExpand = TRUE)
freezePane(wb, "transitions", firstRow = TRUE, firstCol = FALSE)
setColWidths(wb, "transitions", 1:ncol(tr), c(9, 14, 10, 8, 14, rep(12, ncol(tr) - 5)))

# ---- mortality ----------------------------------------------------------------------------
mo <- expand.grid(baseline_state = FROM_STATES, gender = SEXES, age_group = AGE_GROUPS, stringsAsFactors = FALSE)
mo <- data.frame(age_group = mo$age_group, gender = mo$gender, baseline_state = mo$baseline_state,
                 n = NA_real_, vital_known_n = NA_real_, died_n = NA_real_, vital_unknown_n = NA_real_,
                 operations_n = NA_real_, person_years = NA_real_)
addWorksheet(wb, "mortality")
writeData(wb, "mortality", mo, headerStyle = hdr)
addStyle(wb, "mortality", inp, rows = 2:(nrow(mo) + 1), cols = 4:ncol(mo), gridExpand = TRUE)
setColWidths(wb, "mortality", 1:ncol(mo), c(10, 8, 14, rep(14, ncol(mo) - 3)))

# ---- implausible ---------------------------------------------------------------------------
im <- data.frame(interval = character(), from_state = character(), outcome = character(), n = numeric())
addWorksheet(wb, "implausible")
writeData(wb, "implausible", im, headerStyle = hdr)
setColWidths(wb, "implausible", 1:4, c(10, 16, 16, 8))

# ---- lists + dropdowns ------------------------------------------------------------------------
lists <- list(age_group = AGE_GROUPS, gender = SEXES, state = FROM_STATES, outcome = OUTCOMES,
              interval_length = LENGTHS)
addWorksheet(wb, "lists")
for (i in seq_along(lists)) writeData(wb, "lists", data.frame(lists[[i]]) |> setNames(names(lists)[i]),
                                      startCol = i, headerStyle = hdr)
rng <- function(i, n) paste0("'lists'!$", LETTERS[i], "$2:$", LETTERS[i], "$", n + 1)
dv <- function(sheet, col, rows, li) dataValidation(wb, sheet, cols = col, rows = rows, type = "list",
                                                     value = rng(li, length(lists[[li]])))
dv("transitions", 2, 2:2000, 5); dv("transitions", 3, 2:2000, 1); dv("transitions", 4, 2:2000, 2)
dv("transitions", 5, 2:2000, 3)
dv("mortality", 1, 2:200, 1); dv("mortality", 2, 2:200, 2); dv("mortality", 3, 2:200, 3)
dv("implausible", 2, 2:500, 3); dv("implausible", 3, 2:500, 4)

dir.create("template", showWarnings = FALSE)
out <- "template/ecsc_unmet_need_aggregate_template.xlsx"
saveWorkbook(wb, out, overwrite = TRUE)
cat("Wrote", out, "\n")
