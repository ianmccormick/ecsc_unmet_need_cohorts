# =============================================================================
# 03_tables.R — descriptive and aggregate tables (plan Tables 1, 2, 5 and the
# aggregate-data template), with optional small-cell suppression (off by default)
# =============================================================================

OUTCOMES <- c(STATES6[STATES6 != "operated"], "operated", "died", "alive_not_reexamined", "vital_unknown")
FROM_STATES <- c("cataract_free", "mild", "un_618_660", "un_660_360", "un_lt360")

# ---- disclosure control (only if the provider sets disclosure_threshold > 1) ----
# Primary: counts 1..(k-1) -> NA. Secondary: if a row (within the given
# count columns) has exactly one suppressed cell, also suppress the smallest
# remaining non-zero cell so the first cannot be recovered from the total.
suppress_counts <- function(df, count_cols, k = settings$disclosure_threshold) {
  if (k <= 1 || !nrow(df)) return(df)
  m <- as.matrix(df[, count_cols, drop = FALSE])
  prim <- !is.na(m) & m > 0 & m < k
  m[prim] <- NA
  for (i in seq_len(nrow(m))) {
    if (sum(prim[i, ]) == 1) {
      cand <- which(!is.na(m[i, ]) & m[i, ] > 0)
      if (length(cand)) m[i, cand[which.min(m[i, cand])]] <- NA
    }
  }
  df[, count_cols] <- m
  # blank percentages whose count was suppressed (e.g. died_pct for died_n)
  for (cc in count_cols) {
    pc <- sub("_n$", "_pct", cc)
    if (pc != cc && pc %in% names(df)) df[[pc]][is.na(df[[cc]])] <- NA
  }
  df$suppressed <- rowSums(is.na(m)) > 0
  df
}

pct <- function(n, d) ifelse(d > 0, round(100 * n / d, 1), NA)

# ---- Table 1: cohort characteristics -------------------------------------------------
table1 <- function(ad) {
  pe <- ad$persons
  n <- nrow(pe)
  has_dates <- any(pe$died %in% TRUE & !is.na(pe$death_days))
  data.frame(
    cohort = cohort$cohort_id, country = cohort$country, region = cohort$region,
    baseline_years = cohort$baseline_years,
    n_followup_waves = length(ad$waves) - 1,
    wave_median_years = paste(names(ad$wave_days), round(ad$wave_days / 365.25, 1), sep = ":", collapse = "; "),
    mean_followup_years = round(mean(pe$end_days[pe$vital_status_known %in% TRUE], na.rm = TRUE) / 365.25, 2),
    examined_baseline_n = n,
    reexamined_n = sum(pe$reexamined, na.rm = TRUE), reexamined_pct = pct(sum(pe$reexamined, na.rm = TRUE), n),
    died_n = sum(pe$fu_status == "died"), died_pct = pct(sum(pe$fu_status == "died"), n),
    alive_not_reexamined_n = sum(pe$fu_status == "alive_not_reexamined" & !pe$reexamined),
    alive_not_reexamined_pct = pct(sum(pe$fu_status == "alive_not_reexamined" & !pe$reexamined), n),
    vital_unknown_n = sum(pe$fu_status == "vital_unknown"), vital_unknown_pct = pct(sum(pe$fu_status == "vital_unknown"), n),
    date_of_death_available = has_dates,
    va_measure = settings$va_measure_description,
    lens_grading = settings$lens_grading_description,
    cause_rule = settings$cause_rule_description,
    stringsAsFactors = FALSE)
}

# ---- Table 2: transitions by baseline (start-of-interval) state -----------------------
transition_counts <- function(iv, by = character()) {
  iv$from_state <- factor(iv$from_state, FROM_STATES)
  iv$outcome    <- factor(iv$outcome, OUTCOMES)
  f <- as.formula(paste("~", paste(c(by, "from_state", "outcome"), collapse = " + ")))
  tab <- as.data.frame(xtabs(f, data = iv), stringsAsFactors = FALSE)
  wide <- reshape(tab, idvar = c(by, "from_state"), timevar = "outcome", direction = "wide")
  names(wide) <- sub("^Freq\\.", "", names(wide))
  for (o in OUTCOMES) if (!o %in% names(wide)) wide[[o]] <- 0
  wide$total <- rowSums(wide[, OUTCOMES])
  wide <- wide[wide$total > 0 | !length(by), ]
  wide$from_state <- factor(wide$from_state, FROM_STATES)
  wide <- wide[do.call(order, wide[, c(by, "from_state"), drop = FALSE]), ]
  rownames(wide) <- NULL
  wide
}

add_interval_summary <- function(wide, iv, by) {
  key <- c(by, "from_state")
  # interval length among those re-examined (offset for the binomial models);
  # person-years over everyone in the row (to re-examination, death or next wave)
  re <- iv[iv$outcome %in% STATES6 & !is.na(iv$t_years), c(key, "t_years")]
  s <- if (nrow(re)) do.call(data.frame, aggregate(t_years ~ ., data = re, FUN = function(x)
    c(median = median(x), min = min(x), max = max(x)))) else NULL
  if (!is.null(s)) names(s) <- sub("^t_years\\.", "interval_years_", names(s))
  py <- aggregate(t_years ~ ., data = iv[!is.na(iv$t_years), c(key, "t_years")], FUN = sum)
  names(py)[names(py) == "t_years"] <- "person_years"
  out <- merge(wide, py, by = key, all.x = TRUE, sort = FALSE)
  if (!is.null(s)) out <- merge(out, s, by = key, all.x = TRUE, sort = FALSE)
  out[do.call(order, out[, key, drop = FALSE]), ]
}

table2 <- function(ad) {
  iv <- ad$intervals_observed   # as observed, including implausible cells
  wide <- transition_counts(iv, by = "interval")
  wide <- add_interval_summary(wide, iv, "interval")
  wide
}

# Section 8 aggregate template: one row per interval x interval-length category
# x age group x sex x state. Uses the model states (worst state carried
# forward), so it is the input for the aggregate-data models at LSHTM.
TEMPLATE_KEYS <- c("interval", "interval_length", "age_group", "gender")
aggregate_template <- function(ad) {
  iv <- ad$intervals
  iv$age_group <- as.character(iv$age_group)
  wide <- transition_counts(iv, by = TEMPLATE_KEYS)
  wide <- add_interval_summary(wide, iv, TEMPLATE_KEYS)
  wide$person_years <- round(wide$person_years, 1)
  wide
}

# Cumulative incidence and progression proportions (per interval; not model inputs)
incidence_progression <- function(ad) {
  iv <- ad$intervals_observed
  seen <- iv[iv$outcome %in% STATES6, ]
  sev <- c(cataract_free = 1, mild = 1, un_618_660 = 2, un_660_360 = 3, un_lt360 = 4)
  res <- lapply(split(seen, seen$interval), function(d) {
    rows <- lapply(FROM_STATES, function(s) {
      x <- d[d$from_state == s, ]
      worse <- !(x$outcome %in% "operated") & sev[x$outcome] > sev[s]
      data.frame(interval = d$interval[1], from_state = s,
                 measure = if (sev[s] == 1) "cumulative incidence of unmet need (<6/18)" else "progression to any more severe state",
                 reexamined_n = nrow(x),
                 events_n = sum(worse, na.rm = TRUE),
                 operated_n = sum(x$outcome == "operated"),
                 proportion_excl_operated = round(sum(worse, na.rm = TRUE) / sum(x$outcome != "operated"), 4),
                 median_interval_years = round(median(x$t_years, na.rm = TRUE), 2))
    })
    do.call(rbind, rows)
  })
  do.call(rbind, res)
}

# Baseline characteristics by follow-up status (loss to follow-up comparison)
ltfu_comparison <- function(ad) {
  pe <- ad$persons
  pe$status <- ifelse(pe$reexamined, "reexamined", pe$fu_status)
  pe$status[pe$status == "reexamined_final"] <- "reexamined"
  pe$baseline_state <- factor(pe$baseline_state, FROM_STATES)
  one <- function(var) {
    t <- as.data.frame.matrix(table(pe[[var]], pe$status))
    data.frame(variable = var, level = rownames(t), t, row.names = NULL, check.names = FALSE)
  }
  out <- rbind(one("age_group"), one("gender"), one("baseline_state"))
  ages <- aggregate(age ~ status, pe, function(a) round(c(mean = mean(a), sd = sd(a)), 1))
  attr(out, "age_summary") <- ages
  out
}

implausible_transitions <- function(ad) {
  iv <- ad$intervals_observed[ad$intervals_observed$implausible, ]
  if (!nrow(iv)) return(data.frame(interval = character(), from_state = character(), outcome = character(), n = integer()))
  aggregate(n ~ interval + from_state + outcome, data = transform(iv, n = 1), sum)
}

# ---- Mortality tables --------------------------------------------------------------
table5 <- function(ad, by = character()) {
  pe <- ad$persons
  pe$baseline_state <- factor(pe$baseline_state, FROM_STATES)
  has_dates <- any(pe$died %in% TRUE & !is.na(pe$death_days))
  grp <- c(by, "baseline_state")
  sp <- split(pe, pe[, grp, drop = FALSE], drop = TRUE)
  rows <- lapply(sp, function(x) {
    known <- x$vital_status_known %in% TRUE
    py_ok <- known & !(x$died %in% TRUE & is.na(x$death_days))
    py <- if (has_dates) sum(x$end_days[py_ok], na.rm = TRUE) / 365.25 else NA
    deaths_dated <- sum(x$died %in% TRUE & !is.na(x$death_days))
    out <- x[1, grp, drop = FALSE]
    cbind(out, data.frame(n = nrow(x), vital_known_n = sum(known),
                          died_n = sum(x$died %in% TRUE), died_pct = pct(sum(x$died %in% TRUE), sum(known)),
                          vital_unknown_n = sum(!known), vital_unknown_pct = pct(sum(!known), nrow(x)),
                          person_years = round(py, 1),
                          deaths_per_1000py = if (has_dates) round(1000 * deaths_dated / py, 2) else NA))
  })
  out <- do.call(rbind, rows); rownames(out) <- NULL
  out[do.call(order, out[, grp, drop = FALSE]), ]
}

# Deaths and cataract operations during follow-up by baseline state and age group
events_by_state_age <- function(ad) {
  pe <- ad$persons; iv <- ad$intervals
  ops <- unique(iv$participantId[iv$outcome == "operated"])
  pe$operated_fu <- pe$participantId %in% ops
  pe$baseline_state <- factor(pe$baseline_state, FROM_STATES)
  a <- aggregate(cbind(n = 1, deaths = died %in% TRUE, operations = operated_fu,
                       person_years = ifelse(vital_status_known %in% TRUE, end_days / 365.25, NA)) ~
                   baseline_state + age_group + gender, data = pe, FUN = sum, na.action = na.pass)
  a$person_years <- round(a$person_years, 1)
  a
}

# Mortality template (same columns as the Excel 'mortality' sheet):
# baseline state x age group x sex; person-years only where deaths are dated
mortality_template <- function(ad) {
  pe <- ad$persons; iv <- ad$intervals
  ops <- unique(iv$participantId[iv$outcome == "operated"])
  has_dates <- any(pe$died %in% TRUE & !is.na(pe$death_days))
  pe$baseline_state <- factor(pe$baseline_state, FROM_STATES)
  pe$age_group <- factor(as.character(pe$age_group), c("40-49", "50-59", "60-69", "70-79", "80+"))
  grid <- expand.grid(baseline_state = FROM_STATES, gender = c("female", "male"),
                      age_group = levels(pe$age_group), stringsAsFactors = FALSE)
  rows <- lapply(seq_len(nrow(grid)), function(i) {
    x <- pe[pe$baseline_state == grid$baseline_state[i] & pe$gender == grid$gender[i] &
              pe$age_group == grid$age_group[i], ]
    known <- x$vital_status_known %in% TRUE
    py_ok <- known & !(x$died %in% TRUE & is.na(x$death_days))
    data.frame(age_group = grid$age_group[i], gender = grid$gender[i], baseline_state = grid$baseline_state[i],
               n = nrow(x), vital_known_n = sum(known), died_n = sum(x$died %in% TRUE),
               vital_unknown_n = sum(!known), operations_n = sum(x$participantId %in% ops),
               person_years = if (has_dates) round(sum(x$end_days[py_ok], na.rm = TRUE) / 365.25, 1) else NA)
  })
  out <- do.call(rbind, rows)
  out[out$n > 0, ]
}

write_tables <- function(ad, outdir, suffix = "") {
  k <- settings$disclosure_threshold
  w <- function(df, name, count_cols) {
    if (length(count_cols)) df <- suppress_counts(df, intersect(count_cols, names(df)), k)
    write.csv(df, file.path(outdir, paste0(name, suffix, ".csv")), row.names = FALSE, na = "")
  }
  w(ad$flow, "table0_flow", character())
  w(table1(ad), "table1_cohort", character())
  w(table2(ad), "table2_transitions", c(OUTCOMES, "total"))
  w(aggregate_template(ad), "aggregate_template_age_sex", c(OUTCOMES, "total"))
  w(incidence_progression(ad), "incidence_progression_descriptive", c("reexamined_n", "events_n", "operated_n"))
  lt <- ltfu_comparison(ad)
  w(lt, "ltfu_comparison", setdiff(names(lt), c("variable", "level")))
  write.csv(attr(lt, "age_summary"), file.path(outdir, paste0("ltfu_age_summary", suffix, ".csv")), row.names = FALSE)
  w(implausible_transitions(ad), "implausible_transitions", "n")
  w(table5(ad), "table5_mortality_by_state", c("n", "vital_known_n", "died_n", "vital_unknown_n"))
  w(table5(ad, by = c("age_group", "gender")), "table5_mortality_by_state_age_sex", c("n", "vital_known_n", "died_n", "vital_unknown_n"))
  w(events_by_state_age(ad), "events_by_state_age_sex", c("n", "deaths", "operations"))
  w(mortality_template(ad), "mortality_template_age_sex", c("n", "vital_known_n", "died_n", "vital_unknown_n", "operations_n"))
}
