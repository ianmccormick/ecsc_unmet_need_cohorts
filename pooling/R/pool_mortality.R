# =============================================================================
# pooling/R/pool_mortality.R — hazard ratios by baseline state (ref: cataract-free)
#   code cohorts     : Cox (age time scale) if dates of death, else cloglog
#   template cohorts : Poisson on deaths with log person-years offset, adjusted
#                      for age group and sex; if no person-years, binomial
#                      cloglog on vital status with offset log(follow-up)
# Pooled with random-effects meta-analysis of log HRs (plan Table 6).
# Sensitivity: every cohort analysed with the same aggregate cloglog model.
# =============================================================================

HR_STATES <- c("mild", "un_618_660", "un_660_360", "un_lt360", "un_lt660")   # un_lt660 = severe states merged
# collapse the aggregate mortality table if the cohort merged the severe states
merge_mortality_rows <- function(mo, r) {
  if (!isTRUE(r$estimates$settings$msm_merge_severe)) return(mo)
  mo$baseline_state[mo$baseline_state %in% c("un_660_360", "un_lt360")] <- "un_lt660"
  num <- intersect(c("n", "vital_known_n", "died_n", "vital_unknown_n", "operations_n", "person_years"), names(mo))
  aggregate(mo[, num], mo[, c("age_group", "gender", "baseline_state")], function(x) if (all(is.na(x))) NA else sum(x, na.rm = TRUE))
}

# Aggregate models fitted to the age x sex x baseline-state mortality table
# (returned by every route). use_py = NA: Poisson if person-years available,
# else cloglog. use_py = FALSE: always cloglog (the same-method sensitivity).
aggregate_log_hr <- function(r, use_py = NA) {
  mo <- r$mortality
  if (is.null(mo) || !nrow(mo)) return(NULL)
  mo <- mo[!is.na(mo$died_n) & !is.na(mo$vital_known_n) & mo$vital_known_n > 0, ]
  mo <- merge_mortality_rows(mo, r)
  mo$baseline_state <- factor(mo$baseline_state, c("cataract_free", HR_STATES))
  if (is.na(use_py)) use_py <- all(!is.na(mo$person_years)) && sum(mo$person_years) > 0
  fit <- tryCatch({
    if (use_py) glm(died_n ~ baseline_state + age_group + gender + offset(log(person_years)),
                    family = quasipoisson, data = mo[mo$person_years > 0, ])
    else {
      if (is.na(r$final_wave_years)) stop("no follow-up time")
      glm(cbind(died_n, vital_known_n - died_n) ~ baseline_state + age_group + gender + offset(rep(log(r$final_wave_years), nrow(mo))),
          family = quasibinomial(link = "cloglog"), data = mo)
    }
  }, error = function(e) { message(r$cohort_id, ": mortality model failed: ", conditionMessage(e)); NULL })
  if (is.null(fit)) return(NULL)
  nm <- paste0("baseline_state", HR_STATES); nm <- nm[nm %in% names(coef(fit)) & !is.na(coef(fit)[nm])]
  data.frame(cohort = r$cohort_id, region = r$region, state = sub("baseline_state", "", nm),
             log_hr = coef(fit)[nm], se = sqrt(diag(vcov(fit))[nm]),
             method = if (use_py) "poisson_aggregate" else "cloglog_aggregate", row.names = NULL)
}

# Primary: best available estimate per cohort
#   code cohorts: Cox (dates of death) else cloglog, both on individual data
#   template cohorts: Poisson (person-years) else cloglog, on the aggregate table
cohort_log_hr <- function(r) {
  if (r$source == "code") {
    m <- r$estimates$mortality
    pick <- if (!is.null(m$cox_main)) m$cox_main else m$cloglog_main
    if (is.null(pick)) return(NULL)
    nm <- paste0("baseline_state", HR_STATES); nm <- nm[nm %in% names(pick$coef)]
    return(data.frame(cohort = r$cohort_id, region = r$region, state = sub("baseline_state", "", nm),
                      log_hr = pick$coef[nm], se = sqrt(diag(pick$vcov)[nm]), method = pick$model, row.names = NULL))
  }
  aggregate_log_hr(r)
}

# Sensitivity: the same method for every cohort, i.e. binomial cloglog on vital
# status from the aggregate mortality table, adjusted for age group and sex.
# It is the only method all cohorts can support (Poisson needs person-years).
cohort_log_hr_same_method <- function(r) aggregate_log_hr(r, use_py = FALSE)

pool_hr <- function(hr, group = NULL) {
  out <- list()
  for (s in HR_STATES) {
    d <- hr[hr$state == s & is.finite(hr$se), ]
    if (!nrow(d)) next
    fit <- if (nrow(d) > 1) tryCatch(metafor::rma(yi = d$log_hr, sei = d$se, method = "REML"),
                                     error = function(e) metafor::rma(yi = d$log_hr, sei = d$se, method = "DL")) else NULL
    b <- if (is.null(fit)) d$log_hr else as.numeric(coef(fit)); se <- if (is.null(fit)) d$se else fit$se
    out[[s]] <- data.frame(group = if (is.null(group)) "global" else group, state = s,
                           hr = exp(b), lcl = exp(b - 1.96 * se), ucl = exp(b + 1.96 * se),
                           cohorts = nrow(d), i2 = if (is.null(fit)) NA else round(fit$I2, 1))
  }
  do.call(rbind, out)
}

# ---- effect modification by age (sensitivity) ------------------------------------
# Per cohort: main effect b_s and state x age interaction g_s (age per 10 years,
# centred at 65). Code cohorts: Cox (or cloglog) on individual data. Template
# cohorts: the aggregate model with age-group midpoints as continuous age.
INT_AGES <- c(55, 65, 75, 85)
AGE_MID_M <- c("40-49" = 45, "50-59" = 55, "60-69" = 65, "70-79" = 75, "80+" = 85)

cohort_age_interaction <- function(r) {
  if (r$source == "code") {
    m <- r$estimates$mortality
    pick <- if (!is.null(m$cox_state_x_age)) m$cox_state_x_age else m$cloglog_state_x_age
    if (is.null(pick)) return(NULL)
    return(list(b = pick$coef, V = pick$vcov, method = pick$model))
  }
  mo <- r$mortality
  if (is.null(mo) || !nrow(mo)) return(NULL)
  mo <- mo[!is.na(mo$died_n) & !is.na(mo$vital_known_n) & mo$vital_known_n > 0, ]
  mo <- merge_mortality_rows(mo, r)
  mo$baseline_state <- factor(mo$baseline_state, c("cataract_free", HR_STATES))
  mo$age_c <- (AGE_MID_M[mo$age_group] - 65) / 10
  use_py <- all(!is.na(mo$person_years)) && sum(mo$person_years) > 0
  fit <- tryCatch({
    if (use_py) glm(died_n ~ baseline_state * age_c + gender + offset(log(person_years)),
                    family = quasipoisson, data = mo[mo$person_years > 0, ])
    else glm(cbind(died_n, vital_known_n - died_n) ~ baseline_state * age_c + gender + offset(rep(log(r$final_wave_years), nrow(mo))),
             family = quasibinomial(link = "cloglog"), data = mo)
  }, error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  list(b = coef(fit), V = vcov(fit), method = if (use_py) "poisson_aggregate" else "cloglog_aggregate")
}

# Pool (b_s, g_s) per state across cohorts; return the pooled interaction term
# (test of effect modification) and age-specific HRs at 55-85
pool_age_interaction <- function(returns) {
  ci <- Filter(Negate(is.null), lapply(returns, cohort_age_interaction))
  if (!length(ci)) return(NULL)
  terms <- list(); by_age <- list()
  for (st in HR_STATES) {
    pn <- c(paste0("baseline_state", st), paste0("baseline_state", st, ":age_c"))
    el <- lapply(ci, function(x) if (all(pn %in% names(x$b)) && all(is.finite(x$b[pn]))) list(b = x$b, V = x$V) else NULL)
    el <- Filter(Negate(is.null), el)
    p <- pool_mv(el, pn)
    if (is.null(p)) next
    g <- p$b[[pn[2]]]; se_g <- sqrt(p$V[pn[2], pn[2]])
    terms[[st]] <- data.frame(state = st, interaction_per_10y = g, se = se_g, ratio_of_hr_per_10y = exp(g),
                              p = 2 * pnorm(-abs(g / se_g)), cohorts = p$k)
    for (a in INT_AGES) {
      x <- c(1, (a - 65) / 10)
      l <- sum(x * p$b[pn]); se <- sqrt(as.numeric(t(x) %*% p$V[pn, pn] %*% x))
      by_age[[length(by_age) + 1]] <- data.frame(state = st, age = a, hr = exp(l), lcl = exp(l - 1.96 * se),
                                                 ucl = exp(l + 1.96 * se), cohorts = p$k)
    }
  }
  list(terms = do.call(rbind, terms), by_age = do.call(rbind, by_age))
}

# ---- ignoring dates of death (sensitivity) -----------------------------------------
# Cohorts with individual-level data AND dates of death: Cox HR (primary) vs
# cloglog on vital status at follow-up only, pooled over the same cohorts so
# any difference reflects only ignoring the dates.
dates_vs_vital_status <- function(returns) {
  rows <- list()
  for (r in returns) {
    m <- r$estimates$mortality
    if (r$source != "code" || is.null(m$cox_main) || is.null(m$cloglog_main)) next
    for (mod in c("cox_main", "cloglog_main")) {
      x <- m[[mod]]; nm <- paste0("baseline_state", HR_STATES); nm <- nm[nm %in% names(x$coef)]
      rows[[length(rows) + 1]] <- data.frame(cohort = r$cohort_id, region = r$region, state = sub("baseline_state", "", nm),
        log_hr = x$coef[nm], se = sqrt(diag(x$vcov)[nm]), method = mod, row.names = NULL)
    }
  }
  if (!length(rows)) return(NULL)
  d <- do.call(rbind, rows)
  pooled <- rbind(cbind(analysis = "Cox, dates of death", pool_hr(d[d$method == "cox_main", ])),
                  cbind(analysis = "cloglog, vital status only", pool_hr(d[d$method == "cloglog_main", ])))
  list(cohort = d, pooled = pooled[order(pooled$state, pooled$analysis), ])
}
