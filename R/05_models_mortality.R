# =============================================================================
# 05_models_mortality.R — association between baseline state and mortality
#   Cox regression, age as time scale  (cohorts with dates of death)
#   Binomial cloglog with offset log(t) (vital status at follow-up; all cohorts)
# Reference: cataract-free. Adjusted for age and sex only (plan section 5.2).
# Standard errors are robust to clustering.
# =============================================================================

MORT_STATES_MERGED <- c("cataract_free", "mild", "un_618_660", "un_lt660")
mort_data <- function(ad, unknown = c("exclude", "all_died", "all_survived")) {
  unknown <- match.arg(unknown)
  pe <- ad$persons
  # msm_merge_severe = TRUE: the two most severe states are combined here too
  if (isTRUE(settings$msm_merge_severe)) {
    st <- as.character(pe$baseline_state); st[st %in% c("un_660_360", "un_lt360")] <- "un_lt660"
    pe$baseline_state <- factor(st, MORT_STATES_MERGED)
  } else pe$baseline_state <- factor(pe$baseline_state, FROM_STATES)
  unk <- !(pe$vital_status_known %in% TRUE)
  if (unknown == "exclude") pe <- pe[!unk, ]
  else {
    # bounds: assume all with unknown vital status died / survived to the end of
    # follow-up (so their last-known-alive date, often baseline, is not used)
    pe$died[unk] <- unknown == "all_died"; pe$vital_status_known[unk] <- TRUE
    pe$last_alive_days[unk] <- NA
  }
  # Time to ascertainment of vital status: last date known alive, otherwise the
  # date vital status was checked, else the final wave (deaths without a date likewise)
  pe$t_vs <- ifelse(!is.na(pe$last_alive_days) & !(pe$died %in% TRUE), pe$last_alive_days,
             ifelse(!is.na(pe$vital_status_days), pe$vital_status_days, ad$final_wave_days)) / 365.25
  pe$cluster <- ifelse(is.na(pe$clusterId), pe$participantId, pe$clusterId)
  pe
}

tidy_coef <- function(est, V, model, n, events, terms_keep = "baseline_state") {
  se <- sqrt(diag(V))
  keep <- grepl(paste(terms_keep, collapse = "|"), names(est))
  data.frame(model = model, term = names(est)[keep], log_hr = est[keep], se = se[keep],
             hr = exp(est[keep]), lcl = exp(est[keep] - 1.96 * se[keep]), ucl = exp(est[keep] + 1.96 * se[keep]),
             n = n, events = events, row.names = NULL)
}


# Effect modification by age: one state x age interaction term per state, with
# age at baseline continuous (per 10 years, centred at 65). The log HR for state
# s at age a is  b_s + g_s * (a - 65) / 10.  Age-specific HRs are reported at
# 55, 65, 75 and 85.
INT_AGES <- c(55, 65, 75, 85)
age_specific_hr <- function(coef, V, model) {
  rows <- list()
  for (st in setdiff(union(FROM_STATES, MORT_STATES_MERGED), "cataract_free")) {
    b <- paste0("baseline_state", st); g <- paste0("baseline_state", st, ":age_c")
    if (!all(c(b, g) %in% names(coef))) next
    for (a in INT_AGES) {
      x <- c(1, (a - 65) / 10)
      lhr <- sum(x * coef[c(b, g)]); se <- sqrt(as.numeric(t(x) %*% V[c(b, g), c(b, g)] %*% x))
      rows[[length(rows) + 1]] <- data.frame(model = model, state = st, age = a, log_hr = lhr, se = se,
        hr = exp(lhr), lcl = exp(lhr - 1.96 * se), ucl = exp(lhr + 1.96 * se))
    }
  }
  do.call(rbind, rows)
}

fit_cox <- function(pe, model, interaction = FALSE) {
  d <- pe[!(pe$died %in% TRUE & is.na(pe$death_days)) & !is.na(pe$end_days) & pe$end_days > 0, ]
  if (sum(d$died) < 5) return(NULL)
  # age in completed years -> mid-year
  age0 <- if (all(d$age == round(d$age))) d$age + 0.5 else d$age
  d$age_in <- age0; d$age_out <- age0 + d$end_days / 365.25
  # age is the time scale; the interaction uses age at baseline. The age_c
  # main effect is needed so that the interaction terms are differences from
  # cataract-free (without it R fits a separate age slope within every state)
  f <- if (interaction) survival::Surv(age_in, age_out, died) ~ baseline_state * age_c + female + cluster(cluster)
       else survival::Surv(age_in, age_out, died) ~ baseline_state + female + cluster(cluster)
  fit <- tryCatch(survival::coxph(f, data = d), error = function(e) { log_msg("cox failed: ", conditionMessage(e)); NULL })
  if (is.null(fit)) return(NULL)
  list(model = model, coef = coef(fit), vcov = vcov(fit), n = fit$n, events = fit$nevent,
       table = tidy_coef(coef(fit), vcov(fit), model, fit$n, fit$nevent),
       by_age = if (interaction) age_specific_hr(coef(fit), vcov(fit), model) else NULL)
}

fit_cloglog <- function(pe, model, interaction = FALSE) {
  d <- pe[!is.na(pe$t_vs) & pe$t_vs > 0, ]
  d$died <- as.integer(d$died %in% TRUE)
  if (sum(d$died) < 5) return(NULL)
  d$log_t <- log(d$t_vs)
  f <- if (interaction) died ~ baseline_state * age_c + female + offset(log_t)
       else died ~ baseline_state + age_c + female + offset(log_t)
  des <- survey::svydesign(ids = ~cluster, data = d, weights = ~1)
  fit <- tryCatch(survey::svyglm(f, design = des, family = quasibinomial(link = "cloglog")),
                  error = function(e) { log_msg("cloglog failed: ", conditionMessage(e)); NULL })
  if (is.null(fit)) return(NULL)
  list(model = model, coef = coef(fit), vcov = vcov(fit), n = nrow(d), events = sum(d$died),
       table = tidy_coef(coef(fit), vcov(fit), model, nrow(d), sum(d$died)),
       by_age = if (interaction) age_specific_hr(coef(fit), vcov(fit), model) else NULL)
}

run_mortality_models <- function(ad) {
  res <- list()
  pe <- mort_data(ad)
  has_dates <- any(pe$died %in% TRUE & !is.na(pe$death_days))
  if (has_dates) res$cox_main <- fit_cox(pe, "cox_main")
  res$cloglog_main <- fit_cloglog(pe, "cloglog_main")
  if (isTRUE(settings$run_sensitivity)) {
    res$cloglog_unknown_all_died     <- fit_cloglog(mort_data(ad, "all_died"), "cloglog_unknown_all_died")
    res$cloglog_unknown_all_survived <- fit_cloglog(mort_data(ad, "all_survived"), "cloglog_unknown_all_survived")
    if (has_dates) res$cox_state_x_age <- fit_cox(pe, "cox_state_x_age", interaction = TRUE)
    else res$cloglog_state_x_age <- fit_cloglog(pe, "cloglog_state_x_age", interaction = TRUE)
    pe50 <- pe[pe$age >= 50, ]
    if (has_dates) res$cox_age50 <- fit_cox(pe50, "cox_age50plus")
    res$cloglog_age50 <- fit_cloglog(pe50, "cloglog_age50plus")
  }
  res <- Filter(Negate(is.null), res)
  log_msg("Mortality models fitted: ", paste(names(res), collapse = ", "))
  res
}
