# =============================================================================
# 01_harmonise.R — rename, recode and check cohort data against standard names
# Do not edit: cohort-specific choices belong in 00_config.R
# =============================================================================

log_msg <- function(...) {
  msg <- paste0(format(Sys.time(), "%H:%M:%S"), "  ", paste0(..., collapse = ""))
  message(msg)
  if (exists(".run_log", envir = .GlobalEnv)) assign(".run_log", c(get(".run_log", envir = .GlobalEnv), msg), envir = .GlobalEnv)
}

# Collect data-check findings; written to outputs/<cohort>/data_checks.csv
.checks <- new.env()
.checks$rows <- list()
add_check <- function(check, result, n = NA, detail = "") {
  .checks$rows[[length(.checks$rows) + 1]] <- data.frame(
    check = check, result = result, n = n, detail = detail, stringsAsFactors = FALSE)
}

# Treat empty or blank text as missing, whatever loader the cohort used
# (read.csv, haven::read_dta and Excel imports can all return "" or spaces)
blank_to_na <- function(df) {
  ch <- vapply(df, is.character, logical(1))
  df[ch] <- lapply(df[ch], function(x) { x <- trimws(x); x[x == ""] <- NA; x })
  df
}

# ---- renaming ---------------------------------------------------------------
apply_map <- function(d, map, table_name) {
  # a standard name set to NA in the map means "do not use", even if the data
  # already contain a column with that name
  unused <- names(map)[is.na(map) | !nzchar(map)]
  unused <- setdiff(intersect(unused, names(d)), map[!is.na(map)])
  if (length(unused)) d <- d[, setdiff(names(d), unused), drop = FALSE]
  map <- map[!is.na(map) & nzchar(map)]
  missing_cols <- setdiff(map, names(d))
  if (length(missing_cols)) {
    stop("In ", table_name, " these mapped columns are not in your data: ",
         paste(missing_cols, collapse = ", "),
         "\nCheck the spelling in 00_config.R, section 3.", call. = FALSE)
  }
  out <- d
  # rename mapped columns; keep unmapped columns (for derive_* functions)
  for (std in names(map)) out[[std]] <- d[[map[[std]]]]
  drop <- setdiff(unname(map), names(map))
  out[, setdiff(names(out), drop), drop = FALSE]
}

# ---- recoding ---------------------------------------------------------------
recode_values <- function(x, codes, var) {
  if (is.null(x)) return(NULL)
  xs <- trimws(as.character(x))
  out <- unname(codes[xs])
  unmapped <- unique(xs[!is.na(xs) & nzchar(xs) & is.na(out)])
  if (length(unmapped)) {
    add_check(paste0("Unmapped codes: ", var), "WARNING", sum(xs %in% unmapped),
              paste(head(unmapped, 20), collapse = "; "))
    log_msg("WARNING: ", var, " has values not listed in 00_config.R section 4: ",
            paste(head(unmapped, 10), collapse = ", "), " (set to missing)")
  }
  out
}

to_logical <- function(x, var) {
  if (is.null(x)) return(NULL)
  if (is.logical(x)) return(x)
  xs <- tolower(trimws(as.character(x)))
  out <- ifelse(xs %in% true_values, TRUE, ifelse(xs %in% false_values, FALSE, NA))
  bad <- unique(xs[!is.na(xs) & nzchar(xs) & is.na(out)])
  if (length(bad)) add_check(paste0("Unrecognised TRUE/FALSE values: ", var), "WARNING",
                             sum(xs %in% bad), paste(head(bad, 20), collapse = "; "))
  out
}

# ---- visual acuity ----------------------------------------------------------
# Convert any supported format to logMAR (numeric)
va_to_logmar <- function(x, format, var) {
  if (is.null(x)) return(NULL)
  xs <- toupper(trimws(as.character(x)))
  out <- rep(NA_real_, length(xs))
  special <- xs %in% toupper(names(va_special_codes))
  out[special] <- va_special_codes[match(xs[special], toupper(names(va_special_codes)))]
  rest <- !special & !is.na(xs) & nzchar(xs)
  out[rest] <- switch(format,
    logmar  = suppressWarnings(as.numeric(xs[rest])),
    raab    = suppressWarnings(as.numeric(xs[rest])),
    decimal = -log10(suppressWarnings(as.numeric(xs[rest]))),
    snellen = {
      parts <- strsplit(xs[rest], "/", fixed = TRUE)
      vapply(parts, function(p) {
        if (length(p) != 2) return(NA_real_)
        n <- suppressWarnings(as.numeric(p)); log10(n[2] / n[1])
      }, numeric(1))
    },
    stop("va_format must be one of logmar, decimal, snellen, raab", call. = FALSE))
  bad <- unique(xs[rest & is.na(out)])
  if (length(bad)) add_check(paste0("Unreadable VA values: ", var), "WARNING",
                             sum(xs %in% bad), paste(head(bad, 20), collapse = "; "))
  out
}

# Band logMAR into the RAAB7 categories used by the eCSC definitions.
# Band edges follow the plan's thresholds:  >=6/12 | <6/12-6/18 | <6/18-6/60 |
# <6/60-3/60 | <3/60. A small tolerance absorbs rounding (6/18 = 0.477).
band_va <- function(lm) {
  eps <- 0.01
  out <- rep(NA_real_, length(lm))
  out[!is.na(lm) & lm <= 0.30 + eps]                      <- 0.30
  out[!is.na(lm) & lm >  0.30 + eps & lm <= 0.477 + eps]  <- 0.47
  out[!is.na(lm) & lm >  0.477 + eps & lm <= 1.00 + eps]  <- 1.00
  out[!is.na(lm) & lm >  1.00 + eps & lm <= 1.30 + eps]  <- 1.30
  out[!is.na(lm) & lm >  1.30 + eps]                      <- 1.80
  out
}

# ---- days from baseline -----------------------------------------------------
days_between <- function(date_x, date_base) {
  as.numeric(as.Date(as.character(date_x), format = date_format) -
             as.Date(as.character(date_base), format = date_format))
}

# ---- main ---------------------------------------------------------------------
harmonise <- function(raw) {
  ex <- apply_map(raw$exams,   exam_map,   "exams_raw")
  pe <- apply_map(raw$persons, person_map, "persons_raw")

  # --- required fields
  req_ex <- c("participantId", "exam_wave")
  req_pe <- c("participantId", "age", "gender", "vital_status_known", "died")
  miss <- c(setdiff(req_ex, names(ex)), setdiff(req_pe, names(pe)))
  if (length(miss)) stop("Required variables not mapped: ", paste(miss, collapse = ", "), call. = FALSE)
  if (!any(c("exam_days", "date") %in% names(ex)))
    stop("Map either exam_days or date in exam_map.", call. = FALSE)
  if (!any(grepl("acuity_(pinhole|bestcorrected)$", names(ex))))
    stop("Map at least one of pinhole or best-corrected VA.", call. = FALSE)

  # --- cohort-specific derivations
  ex <- derive_lens_status(ex)
  ex <- derive_other(ex)
  if (!all(c("lens_status_right", "lens_status_left") %in% names(ex)))
    stop("lens_status_right/left must be mapped or derived (section 6).", call. = FALSE)

  ex$participantId <- as.character(ex$participantId)
  pe$participantId <- as.character(pe$participantId)
  ex$exam_wave <- as.integer(ex$exam_wave)

  # --- persons
  pe$gender <- recode_values(pe$gender, gender_codes, "gender")
  pe$age    <- suppressWarnings(as.numeric(pe$age))
  pe$vital_status_known <- to_logical(pe$vital_status_known, "vital_status_known")
  pe$died   <- to_logical(pe$died, "died")
  if ("death_date" %in% names(pe) && !"death_days" %in% names(pe)) {
    if (!"baseline_date" %in% names(pe)) stop("death_date needs baseline_date.", call. = FALSE)
    pe$death_days <- days_between(pe$death_date, pe$baseline_date)
  }
  for (v in c("death_days", "last_alive_days", "vital_status_days", "weight"))
    if (v %in% names(pe)) pe[[v]] <- suppressWarnings(as.numeric(pe[[v]]))
  if (!"clusterId" %in% names(pe)) pe$clusterId <- NA
  if (!"stratumId" %in% names(pe)) pe$stratumId <- NA
  if (!"weight"    %in% names(pe)) pe$weight    <- NA
  if (!"death_days"      %in% names(pe)) pe$death_days      <- NA_real_
  if (!"last_alive_days" %in% names(pe)) pe$last_alive_days <- NA_real_
  if (!"vital_status_days" %in% names(pe)) pe$vital_status_days <- NA_real_
  # unknown vital status cannot be "died"
  pe$died[is.na(pe$vital_status_known) | !pe$vital_status_known] <- NA
  dup <- sum(duplicated(pe$participantId))
  if (dup) stop(dup, " duplicated participantId values in persons_raw.", call. = FALSE)

  # --- exams
  if (!"exam_days" %in% names(ex) || all(is.na(ex$exam_days))) {
    base_date <- ex$date[ex$exam_wave == 0][match(ex$participantId, ex$participantId[ex$exam_wave == 0])]
    ex$exam_days <- days_between(ex$date, base_date)
  }
  ex$exam_days <- suppressWarnings(as.numeric(ex$exam_days))
  ex$exam_status <- if ("exam_status" %in% names(ex))
    recode_values(ex$exam_status, exam_status_codes, "exam_status") else "exam_status_examined"

  for (eye in c("right", "left")) {
    for (m in c("presenting", "pinhole", "bestcorrected")) {
      v <- paste0(eye, "_distance_acuity_", m)
      ex[[paste0(v, "_logmar")]] <- if (v %in% names(ex)) va_to_logmar(ex[[v]], va_format[[m]], v) else NA_real_
    }
    # better of pinhole and best-corrected (lower logMAR), then RAAB band
    pin <- ex[[paste0(eye, "_distance_acuity_pinhole_logmar")]]
    bcv <- ex[[paste0(eye, "_distance_acuity_bestcorrected_logmar")]]
    best <- suppressWarnings(pmin(pin, bcv, na.rm = TRUE))
    ex[[paste0(eye, "_va_best_logmar")]] <- best
    ex[[paste0(eye, "_va_best_source")]] <- ifelse(is.na(best), NA,
      ifelse(!is.na(pin) & !is.na(bcv), ifelse(bcv < pin, "bestcorrected", "pinhole"),
             ifelse(!is.na(pin), "pinhole", "bestcorrected")))
    ex[[paste0(eye, "_va_best")]] <- band_va(best)

    lv <- paste0("lens_status_", eye)
    ex[[lv]] <- recode_values(ex[[lv]], lens_status_codes, lv)
    cv <- paste0("poor_vision_cause_", eye)
    ex[[cv]] <- if (cv %in% names(ex)) recode_values(ex[[cv]], poor_vision_cause_codes, cv) else NA_character_
    sv <- paste0("surgery_type_", eye)
    ex[[sv]] <- if (sv %in% names(ex)) recode_values(ex[[sv]], surgery_type_codes, sv) else NA_character_
    for (lg in c("surgery_cataract_", "other_pathology_")) {
      v <- paste0(lg, eye)
      ex[[v]] <- if (v %in% names(ex)) to_logical(ex[[v]], v) else NA
    }
    v <- paste0("surgery_days_", eye)
    ex[[v]] <- if (v %in% names(ex)) suppressWarnings(as.numeric(ex[[v]])) else NA_real_
  }

  # --- consistency checks
  orphan <- setdiff(unique(ex$participantId), pe$participantId)
  if (length(orphan)) add_check("Exam rows with no person record", "WARNING", length(orphan))
  no_base <- setdiff(pe$participantId, ex$participantId[ex$exam_wave == 0])
  if (length(no_base)) add_check("Persons with no baseline exam row (dropped)", "WARNING", length(no_base))
  dup_ex <- sum(duplicated(ex[, c("participantId", "exam_wave")]))
  if (dup_ex) stop(dup_ex, " duplicated participantId + exam_wave rows in exams_raw.", call. = FALSE)
  neg <- sum(ex$exam_days < 0, na.rm = TRUE)
  if (neg) add_check("Negative exam_days", "WARNING", neg)
  # impossible follow-up times (e.g. a typo in the year of a date) stop the
  # multi-state model converging, so stop here with the IDs to fix
  too_long <- !is.na(ex$exam_days) & ex$exam_days > 50 * 365.25
  if (any(too_long))
    stop("Follow-up time over 50 years for ", sum(too_long), " exam(s), probably a date error. ",
         "Participant IDs: ", paste(head(unique(ex$participantId[too_long]), 20), collapse = ", "),
         ". Please correct these in your data and re-run.", call. = FALSE)
  for (v in c("death_days", "last_alive_days", "vital_status_days")) {
    bad <- !is.na(pe[[v]]) & (pe[[v]] > 50 * 365.25 | pe[[v]] < 0)
    if (any(bad))
      stop(v, " is negative or over 50 years for ", sum(bad), " person(s), probably a date error. ",
           "Participant IDs: ", paste(head(pe$participantId[bad], 20), collapse = ", "),
           ". Please correct these in your data and re-run.", call. = FALSE)
  }
  base_nonzero <- sum(ex$exam_wave == 0 & ex$exam_days != 0, na.rm = TRUE)
  if (base_nonzero) add_check("Baseline rows with exam_days != 0 (set to 0)", "WARNING", base_nonzero)
  ex$exam_days[ex$exam_wave == 0] <- 0
  dd <- pe$died %in% TRUE & is.na(pe$death_days)
  add_check("Deaths without date", "INFO", sum(dd))
  add_check("Vital status unknown", "INFO", sum(!(pe$vital_status_known %in% TRUE)))
  add_check("VA measure used (best of pinhole / BCVA), eye-exams", "INFO", NA,
            paste(names(table(c(ex$right_va_best_source, ex$left_va_best_source))),
                  table(c(ex$right_va_best_source, ex$left_va_best_source)), sep = "=", collapse = "; "))

  pe <- pe[pe$participantId %in% ex$participantId[ex$exam_wave == 0], ]
  ex <- ex[ex$participantId %in% pe$participantId, ]
  log_msg("Harmonised: ", nrow(pe), " persons, ", nrow(ex), " exam rows, waves ",
          paste(sort(unique(ex$exam_wave)), collapse = ","))
  list(exams = ex, persons = pe)
}
