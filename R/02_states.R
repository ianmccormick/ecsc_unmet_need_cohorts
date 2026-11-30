# =============================================================================
# 02_states.R — classify each examination into the eCSC model states
#
# Eye-level and person-level definitions align with the RAAB eCSC definitions:
#   operated eye  : aphakia (not couching) or pseudophakia, or no view of lens
#                   with cataract surgical complications as cause
#                   (+ surgery_cataract_* == TRUE where the cohort records it)
#   operable eye at threshold t : lens opacity AND cataract the cause AND
#                   VA worse than t
# Person-level unmet need uses the eCSC "z case": better eye worse than the
# threshold, neither eye operated, at least one eye operable at that threshold.
# z cases are cumulative; the plan's discrete states are the differences:
#
#   state            msm state   definition
#   cataract_free        1       not z_612 (incl. VI from other causes)
#   mild                 1       z_612 and not z_618   (<6/12 to >=6/18)
#   un_618_660           2       z_618 and not z_660   (<6/18 to >=6/60)
#   un_660_360           3       z_660 and not z_360   (<6/60 to >=3/60)
#   un_lt360             4       z_360                 (<3/60)
#   operated             5       either eye operated (first eye is enough)
#   died                 6
#
# No regression: within a person the state is carried forward at its worst
# level so far (state). The state as classified at each exam is kept in
# state_observed, used only for Table 2 and the implausible-transition check.
#
# VA is the better of pinhole and best-corrected VA in each eye, banded to
# the logMAR categories (0.3, 0.47, 1.0, 1.3, 1.8).
# =============================================================================

STATES6 <- c("cataract_free", "mild", "un_618_660", "un_660_360", "un_lt360", "operated")
STATE_LABELS <- c(
  cataract_free = "No unmet need: cataract-free",
  mild          = "No unmet need: mild cataract (<6/12 to >=6/18)",
  un_618_660    = "Unmet need [<6/18-6/60]",
  un_660_360    = "Unmet need [<6/60-3/60]",
  un_lt360      = "Unmet need [<3/60]",
  operated      = "Operated",
  died          = "Died",
  alive_not_reexamined = "Alive, not re-examined",
  vital_unknown = "Vital status unknown")
MSM_STATE <- c(cataract_free = 1, mild = 1, un_618_660 = 2, un_660_360 = 3, un_lt360 = 4, operated = 5)

# --- cause of VI in an eye ---------------------------------------------------
# cause_rule = "main"         : recorded cause if available; otherwise lens
#                               opacity with no other pathology recorded
#              "opacity_only" : any lens opacity counts (sensitivity analysis)
eye_cataract_cause <- function(cause, lens, other_path, va, rule = "main") {
  opac <- lens %in% "lens_status_opacity"
  recorded <- !is.na(cause) & cause != "poor_vision_cause_not_examined"
  rule_based <- opac & !(other_path %in% TRUE)
  if (rule == "opacity_only") return(opac & !(cause %in% "poor_vision_cause_cataract_surgical_complications"))
  ifelse(recorded, cause %in% "poor_vision_cause_cataract_untreated", rule_based)
}

eye_operated <- function(lens, surg_type, cause, surg_flag) {
  not_couched <- !(surg_type %in% "surgery_type_couching")
  (lens %in% c("lens_status_absent", "lens_status_absent_with_surgery") & not_couched) |
    lens %in% c("lens_status_pseudophakia_no_pco", "lens_status_pseudophakia_with_pco") |
    (lens %in% "lens_status_no_view" & cause %in% "poor_vision_cause_cataract_surgical_complications") |
    surg_flag %in% TRUE
}

# --- person state at each examination ---------------------------------------
classify_exams <- function(ex, cause_rule = "main") {
  examined <- ex$exam_status %in% "exam_status_examined"
  va_r <- ex$right_va_best; va_l <- ex$left_va_best

  cat_r <- eye_cataract_cause(ex$poor_vision_cause_right, ex$lens_status_right, ex$other_pathology_right, va_r, cause_rule)
  cat_l <- eye_cataract_cause(ex$poor_vision_cause_left,  ex$lens_status_left,  ex$other_pathology_left,  va_l, cause_rule)
  op_r <- eye_operated(ex$lens_status_right, ex$surgery_type_right, ex$poor_vision_cause_right, ex$surgery_cataract_right)
  op_l <- eye_operated(ex$lens_status_left,  ex$surgery_type_left,  ex$poor_vision_cause_left,  ex$surgery_cataract_left)

  # If one eye has no VA (e.g. not measurable / missing), use the other eye alone.
  # Comparisons use the banded values; NA eye treated as "worse than any threshold".
  vr <- ifelse(is.na(va_r), Inf, va_r); vl <- ifelse(is.na(va_l), Inf, va_l)
  no_va <- is.na(va_r) & is.na(va_l)

  z <- function(t_better, t_operable) {
    # better eye worse than threshold; neither operated; >=1 eye operable at threshold
    (vr > t_better & vl > t_better) & !op_r & !op_l &
      ((cat_r & vr >= t_operable & !is.na(va_r)) | (cat_l & vl >= t_operable & !is.na(va_l)))
  }
  z612 <- z(0.30, 0.47); z618 <- z(0.47, 1.0); z660 <- z(1.0, 1.3); z360 <- z(1.3, 1.8)

  state <- ifelse(op_r | op_l, "operated",
           ifelse(z360, "un_lt360",
           ifelse(z660, "un_660_360",
           ifelse(z618, "un_618_660",
           ifelse(z612, "mild", "cataract_free")))))
  state[no_va & !(op_r | op_l)] <- NA
  state[!examined] <- NA
  ex$state <- state
  ex$eyes_operated <- (op_r %in% TRUE) + (op_l %in% TRUE)
  ex
}

# --- assemble analysis datasets ------------------------------------------------
# Returns
#  persons : one row per included participant, baseline state, follow-up summary
#  exams   : examined rows with state (after exclusions), used by msm
#  intervals : one row per consecutive pair of examinations (plus a final
#              interval to the next scheduled wave for those not re-examined)
build_analysis_data <- function(h, cause_rule = "main", min_age = settings$min_age) {
  ex <- classify_exams(h$exams, cause_rule)
  pe <- h$persons
  ex <- ex[order(ex$participantId, ex$exam_wave), ]

  # Scheduled wave times: median exam_days among those examined at each wave
  ex_seen <- ex[!is.na(ex$state), ]
  wave_days <- tapply(ex_seen$exam_days, ex_seen$exam_wave, median, na.rm = TRUE)
  waves <- sort(as.integer(names(wave_days)))
  final_wave_days <- max(wave_days)

  # --- exclusions (flow) ---------------------------------------------------------
  base <- ex[ex$exam_wave == 0, ]
  pe$baseline_state <- base$state[match(pe$participantId, base$participantId)]
  flow <- data.frame(step = character(), n = integer(), stringsAsFactors = FALSE)
  addf <- function(s, n) flow[nrow(flow) + 1, ] <<- list(s, n)
  addf("Baseline sample (persons file)", nrow(pe))
  examined_base <- pe$participantId %in% base$participantId[base$exam_status %in% "exam_status_examined"]
  addf("Examined at baseline", sum(examined_base))
  keep <- examined_base
  keep <- keep & !is.na(pe$age) & pe$age >= min_age
  addf(paste0("... and aged >= ", min_age), sum(keep))
  keep <- keep & !is.na(pe$gender)
  addf("... and sex known", sum(keep))
  op_base <- keep & pe$baseline_state %in% "operated"
  keep <- keep & !(pe$baseline_state %in% "operated")
  addf("... and not operated before baseline (excluded n shown next)", sum(keep))
  addf("   excluded: operated before baseline", sum(op_base))
  keep <- keep & !is.na(pe$baseline_state)
  addf("... and baseline state classifiable (analysis sample)", sum(keep))
  pe <- pe[keep, ]
  ex <- ex[ex$participantId %in% pe$participantId, ]

  # --- once operated, always operated (flag reversals) ------------------------------
  ex$operated_cum <- ave(ex$state %in% "operated", ex$participantId, FUN = cummax) == 1
  rev_op <- ex$operated_cum & !is.na(ex$state) & ex$state != "operated"
  if (any(rev_op)) add_check("Operated at earlier exam but not later (set to operated)", "WARNING", sum(rev_op))
  ex$state[rev_op] <- "operated"

  # --- no regression: carry each person's worst state so far forward ------------------
  # Unmet need for cataract surgery cannot resolve without surgery, so an
  # examination that looks better than an earlier one (measurement error,
  # refraction, grading) keeps the earlier, worse state. The observed state is
  # kept in state_observed and reported in Table 2 / implausible transitions.
  ex$state_observed <- ex$state
  rank <- match(ex$state, STATES6)                       # free < mild < ... < operated
  rank_cf <- ave(ifelse(is.na(rank), 0L, rank), ex$participantId, FUN = cummax)
  ex$state <- ifelse(is.na(ex$state), NA, STATES6[pmax(rank_cf, 1L)])
  n_cf <- sum(ex$state != ex$state_observed, na.rm = TRUE)
  add_check("Exams classified better than an earlier exam (worst state carried forward)", "INFO", n_cf)

  # --- person-level follow-up ------------------------------------------------------
  ex_seen <- ex[!is.na(ex$state), ]
  last_exam <- aggregate(cbind(last_wave = exam_wave, last_days = exam_days) ~ participantId, ex_seen, max)
  pe <- merge(pe, last_exam, by = "participantId", all.x = TRUE)
  pe$reexamined <- pe$last_wave > 0
  pe$age_group <- cut(pe$age, c(-Inf, 49, 59, 69, 79, Inf), right = TRUE,
                      labels = c("40-49", "50-59", "60-69", "70-79", "80+"))
  pe$female <- as.integer(pe$gender == "female")
  pe$age_c  <- (pe$age - 65) / 10           # per 10 years, centred at 65

  # vital status category at end of follow-up
  pe$fu_status <- ifelse(!(pe$vital_status_known %in% TRUE), "vital_unknown",
                  ifelse(pe$died %in% TRUE, "died",
                  ifelse(pe$last_wave == max(waves), "reexamined_final", "alive_not_reexamined")))

  # end of follow-up (days) for mortality analyses
  # (alive: last date known alive, else the date vital status was checked,
  #  else the final wave)
  pe$end_days <- ifelse(pe$died %in% TRUE, pe$death_days,
                 ifelse(!is.na(pe$last_alive_days), pe$last_alive_days,
                 ifelse(!is.na(pe$vital_status_days), pe$vital_status_days,
                        pmax(final_wave_days, pe$last_days, na.rm = TRUE))))
  bad_death <- pe$died %in% TRUE & !is.na(pe$death_days) & pe$death_days < pe$last_days
  if (any(bad_death)) add_check("Death date before last examination (death date set to NA)", "WARNING", sum(bad_death))
  pe$death_days[bad_death] <- NA
  pe$end_days[bad_death] <- NA

  # --- intervals between consecutive examinations ----------------------------------
  make_intervals <- function(ex, state_col) {
  ex$state <- ex[[state_col]]
  ex_seen <- ex[!is.na(ex$state), ]
  ex_seen <- ex_seen[order(ex_seen$participantId, ex_seen$exam_wave), ]
  nxt <- function(x) c(x[-1], NA)
  ex_seen$next_wave  <- ave(ex_seen$exam_wave, ex_seen$participantId, FUN = nxt)
  ex_seen$next_days  <- ave(ex_seen$exam_days, ex_seen$participantId, FUN = nxt)
  ex_seen$next_state <- ave(ex_seen$state,     ex_seen$participantId, FUN = nxt)

  iv <- ex_seen[ex_seen$state != "operated", c("participantId", "exam_wave", "exam_days", "state",
                                                "next_wave", "next_days", "next_state")]
  names(iv)[2:4] <- c("from_wave", "from_days", "from_state")
  # final interval for those whose last exam was not the final wave
  last_row <- is.na(iv$next_wave)
  later_wave <- vapply(iv$from_wave, function(w) { lw <- waves[waves > w]; if (length(lw)) lw[1] else NA_integer_ }, integer(1))
  iv$next_wave[last_row] <- later_wave[last_row]
  iv <- iv[!is.na(iv$next_wave), ]
  m <- match(iv$participantId, pe$participantId)
  final <- is.na(iv$next_state)
  iv$outcome <- iv$next_state
  iv$outcome[final] <- pe$fu_status[m][final]
  iv$outcome[final & iv$outcome == "reexamined_final"] <- "alive_not_reexamined"  # cannot happen; safety
  # Final interval outcome is status at the NEXT scheduled wave: a dated death
  # after that wave means the person was alive but not re-examined at it
  # (the death itself is counted in the mortality tables). Undated deaths stay "died".
  next_wave_days <- wave_days[as.character(iv$next_wave)]
  late_death <- final & iv$outcome == "died" & !is.na(pe$death_days[m]) & pe$death_days[m] > next_wave_days
  iv$outcome[late_death] <- "alive_not_reexamined"
  iv$to_days <- ifelse(!final, iv$next_days,
                ifelse(iv$outcome == "died" & !is.na(pe$death_days[m]), pe$death_days[m], next_wave_days))
  iv$t_years <- (iv$to_days - iv$from_days) / 365.25
  iv$t_years[!is.na(iv$t_years) & iv$t_years <= 0] <- NA
  iv$interval <- paste0(iv$from_wave, "-", iv$next_wave)
  # Interval-length category from the scheduled interval: the actual gap for
  # those re-examined, the gap to the next wave's median date otherwise (so
  # deaths are not pushed into shorter categories by time to death)
  iv$t_scheduled <- ifelse(!final, iv$next_days, next_wave_days) - iv$from_days
  iv$t_scheduled <- iv$t_scheduled / 365.25
  br <- settings$interval_breaks_years
  if (length(br)) {
    lab <- paste0(head(br, -1), "-", ifelse(is.infinite(br[-1]), "", br[-1]), "y")
    lab <- sub("-y$", "+y", lab)
    iv$interval_length <- as.character(cut(iv$t_scheduled, br, labels = lab, right = FALSE))
  } else {
    iv$interval_length <- "all"                       # default: no split by length
    # warn if follow-up within an interval is very spread out (re-examined only)
    for (k in unique(iv$interval)) {
      tt <- iv$t_years[iv$interval == k & iv$outcome %in% STATES6 & !is.na(iv$t_years)]
      msg <- paste0("Follow-up in interval ", k, " spans more than 3 years")
      done <- any(vapply(.checks$rows, function(r) identical(r$check, msg), logical(1)))
      if (length(tt) && diff(range(tt)) > 3 && !done)
        add_check(msg, "WARNING", length(tt),
                  sprintf("%.1f to %.1f years; consider setting interval_breaks_years (config section 7)",
                          min(tt), max(tt)))
    }
  }
  iv$age_start <- pe$age[m] + iv$from_days / 365.25
  iv$age_group <- pe$age_group[m]
  iv$gender <- pe$gender[m]; iv$female <- pe$female[m]
  iv$age_c <- (iv$age_start - 65) / 10
  iv$clusterId <- pe$clusterId[m]; iv$stratumId <- pe$stratumId[m]; iv$weight <- pe$weight[m]
  iv$from_msm <- MSM_STATE[iv$from_state]
  iv$to_msm   <- ifelse(iv$outcome %in% names(MSM_STATE), MSM_STATE[iv$outcome], NA)
  iv$mild     <- as.integer(iv$from_state == "mild")

  # implausible: improvement by >=1 msm level without surgery
  iv$implausible <- !is.na(iv$to_msm) & iv$to_msm < iv$from_msm & iv$to_msm != 5
  iv
  }
  iv     <- make_intervals(ex, "state")           # worst state carried forward: models
  iv_obs <- make_intervals(ex, "state_observed")  # as observed: Table 2 and data checks

  list(persons = pe, exams = ex, intervals = iv, intervals_observed = iv_obs, flow = flow,
       wave_days = wave_days, waves = waves, final_wave_days = final_wave_days)
}

# --- msm long data -------------------------------------------------------------------
# One row per observation: examined exams (panel), surgery dates (panel),
# death (exact if dated), and censoring at last date known alive.
build_msm_data <- function(ad, merge_34 = FALSE) {
  pe <- ad$persons; ex <- ad$exams
  ex <- ex[!is.na(ex$state), ]
  ex <- ex[order(ex$participantId, ex$exam_days), ]
  d <- data.frame(participantId = ex$participantId, days = ex$exam_days,
                  state = MSM_STATE[ex$state], obstype = 1L, mild = as.integer(ex$state == "mild"),
                  stringsAsFactors = FALSE)
  # surgery date, if known and before the exam that first shows operated
  first_op <- ex[ex$state == "operated", ]
  first_op <- first_op[!duplicated(first_op$participantId), ]
  sd <- suppressWarnings(pmin(first_op$surgery_days_right, first_op$surgery_days_left, na.rm = TRUE))
  prev_days <- vapply(seq_len(nrow(first_op)), function(i) {
    p <- ex$exam_days[ex$participantId == first_op$participantId[i] & ex$exam_days < first_op$exam_days[i]]
    if (length(p)) max(p) else NA_real_ }, numeric(1))
  ok <- !is.na(sd) & !is.na(prev_days) & sd > prev_days & sd < first_op$exam_days
  if (any(ok)) d <- rbind(d, data.frame(participantId = first_op$participantId[ok], days = sd[ok],
                                        state = 5, obstype = 1L, mild = 0L))
  # deaths
  dead <- pe[pe$died %in% TRUE, ]
  # undated deaths: known only to be dead by the date vital status was checked
  # (vital_status_days), or by the final wave if that date is not given
  dd <- ifelse(!is.na(dead$death_days), dead$death_days,
        ifelse(!is.na(dead$vital_status_days), dead$vital_status_days, ad$final_wave_days))
  dd <- ifelse(dd <= dead$last_days, NA, dd)
  d <- rbind(d, data.frame(participantId = dead$participantId, days = dd, state = 6,
                           obstype = ifelse(!is.na(dead$death_days), 3L, 1L), mild = 0L)[!is.na(dd), ])
  # censoring: alive, known alive after last exam
  al <- pe[pe$died %in% FALSE & !is.na(pe$end_days) & pe$end_days > pe$last_days, ]
  last_state <- tapply(d$state, d$participantId, function(s) tail(s, 1))
  ls <- last_state[al$participantId]
  d <- rbind(d, data.frame(participantId = al$participantId, days = al$end_days,
                           state = ifelse(ls == 5, 98, 99), obstype = 1L, mild = 0L))
  d <- d[order(d$participantId, d$days, d$state), ]
  d <- d[!duplicated(d[, c("participantId", "days")]), ]
  m <- match(d$participantId, pe$participantId)
  d$years  <- d$days / 365.25
  d$age_c  <- pe$age_c[m]           # baseline age (plan: age at baseline)
  d$female <- pe$female[m]
  d$age    <- pe$age[m]
  d$clusterId <- pe$clusterId[m]
  # mild is a time-varying covariate on incidence (q12) only. msm uses the value
  # at the start of each interval, so values on death/censor rows are unused.
  if (merge_34) {
    d$state[d$state == 4] <- 3
    d$state[d$state == 5] <- 4; d$state[d$state == 6] <- 5
  }
  d
}
