# =============================================================================
# pooling/R/pool_incidence.R
#   1. msm: random-effects meta-analysis of log-intensities and covariate
#      effects (cohorts that ran the code), then pooled Q -> P(1) = expm(Q)
#      at ages 55/65/75/85 (plan Table 4)
#   2. binomial regression: (a) two-stage pooling of per-cohort coefficients,
#      (b) one-stage mixed model on aggregate counts from ALL cohorts
# =============================================================================

PRED_AGES <- c(55, 65, 75, 85)
MSM_POOL_PARAMS <- c("logbaseline:1-2", "logbaseline:2-3", "logbaseline:3-4", "age_c:1-2", "mild:1-2",
                     "logbaseline:1-6", "logbaseline:2-6", "logbaseline:3-6", "logbaseline:4-6", "age_c:1-6")
# shared-death model: 3-6 and 4-6 are constrained equal to 2-6
MSM_POOL_PARAMS_SHARED <- setdiff(MSM_POOL_PARAMS, c("logbaseline:3-6", "logbaseline:4-6"))

# ---- random-effects meta-analysis -------------------------------------------------
# Multivariate (within-cohort covariance kept, between-cohort heterogeneity per
# parameter, struct = "DIAG"); falls back to univariate REML per parameter.
pool_mv <- function(est_list, params) {
  est_list <- Filter(function(e) all(params %in% names(e$b)), est_list)
  k <- length(est_list)
  if (k == 0) return(NULL)
  if (k == 1) {
    e <- est_list[[1]]
    return(list(b = e$b[params], V = e$V[params, params, drop = FALSE], k = 1, tau2 = setNames(rep(0, length(params)), params),
                i2 = setNames(rep(NA, length(params)), params), method = "single cohort"))
  }
  long <- do.call(rbind, lapply(names(est_list), function(c)
    data.frame(cohort = c, param = params, yi = est_list[[c]]$b[params], stringsAsFactors = FALSE)))
  long$param <- factor(long$param, params)
  V <- as.matrix(Matrix::bdiag(lapply(est_list, function(e) e$V[params, params, drop = FALSE])))
  fit <- tryCatch(metafor::rma.mv(yi, V, mods = ~ param - 1, random = ~ param | cohort, struct = "DIAG",
                                  data = long, method = "REML"), error = function(e) NULL)
  uni <- lapply(params, function(p) {
    y <- sapply(est_list, function(e) e$b[[p]]); v <- sapply(est_list, function(e) e$V[p, p])
    tryCatch(metafor::rma(yi = y, vi = v, method = "REML"), error = function(e) metafor::rma(yi = y, vi = v, method = "DL"))
  })
  names(uni) <- params
  i2 <- sapply(uni, function(u) u$I2)
  if (!is.null(fit)) {
    b <- setNames(as.numeric(coef(fit)), params); Vb <- vcov(fit); dimnames(Vb) <- list(params, params)
    return(list(b = b, V = Vb, k = k, tau2 = setNames(fit$tau2, params), i2 = i2, method = "multivariate REML"))
  }
  b <- sapply(uni, function(u) as.numeric(coef(u))); Vb <- diag(sapply(uni, function(u) as.numeric(vcov(u))))
  dimnames(Vb) <- list(params, params)
  list(b = b, V = Vb, k = k, tau2 = sapply(uni, `[[`, "tau2"), i2 = i2, method = "univariate REML")
}

# ---- msm ---------------------------------------------------------------------------
# Merged-state results: each cohort's merged_34 sensitivity model, or its main
# model if it merged the severe states (msm_merge_severe = TRUE)
msm_cohort_estimates_merged <- function(returns) {
  out <- msm_cohort_estimates(returns, "merged_34")
  for (r in returns) {
    m <- r$estimates$msm$main
    if (!is.null(m) && isTRUE(m$spec$merge_34) && isTRUE(m$converged) && !is.null(m$covmat)) {
      one <- msm_cohort_estimates(list(list(cohort_id = r$cohort_id, region = r$region,
                                            estimates = list(msm = list(merged_34 = m)))), "merged_34")
      out[[r$cohort_id]] <- one[[1]]
    }
  }
  out
}

msm_cohort_estimates <- function(returns, model = "main") {
  out <- list()
  for (r in returns) {
    m <- r$estimates$msm[[model]]
    if (is.null(m) || !isTRUE(m$converged) || is.null(m$covmat)) next
    # cohorts that merged the severe states have different state numbers: they
    # are pooled with the merged-state results, not with the main model
    if (model != "merged_34" && isTRUE(m$spec$merge_34)) next
    p <- m$params
    p <- p[!duplicated(p$parameter), ]
    b <- setNames(p$estimate, p$parameter)
    V <- m$covmat[p$index, p$index, drop = FALSE]; dimnames(V) <- list(p$parameter, p$parameter)
    out[[r$cohort_id]] <- list(b = b, V = V, region = r$region)
  }
  out
}

# Annual transition probabilities from the pooled unmet-need part of Q
# (surgery and death omitted, as in the plan), with Monte Carlo CIs
msm_table4 <- function(pooled, n_sim = 4000) {
  if (is.null(pooled)) return(NULL)
  sims <- MASS::mvrnorm(n_sim, pooled$b, pooled$V)
  P1 <- function(th, age, mild) {
    a <- (age - 65) / 10
    q12 <- exp(th[["logbaseline:1-2"]] + th[["age_c:1-2"]] * a + th[["mild:1-2"]] * mild)
    q23 <- exp(th[["logbaseline:2-3"]] + th[["age_c:1-2"]] * a)     # age effect shared across progression
    q34 <- exp(th[["logbaseline:3-4"]] + th[["age_c:1-2"]] * a)
    Q <- matrix(0, 4, 4); Q[1, 2] <- q12; Q[2, 3] <- q23; Q[3, 4] <- q34; diag(Q) <- -rowSums(Q)
    P <- expm::expm(Q)
    c(free_to_2 = if (mild == 0) P[1, 2] else NA, mild_to_2 = if (mild == 1) P[1, 2] else NA,
      p_2_3 = P[2, 3], p_3_4 = P[3, 4])
  }
  rows <- list()
  for (age in PRED_AGES) {
    for (mild in 0:1) {
      est <- P1(pooled$b, age, mild)
      draws <- t(apply(sims, 1, function(s) P1(setNames(s, names(pooled$b)), age, mild)))
      for (nm in names(est)) if (!is.na(est[[nm]])) {
        if (mild == 1 && nm %in% c("p_2_3", "p_3_4")) next
        rows[[length(rows) + 1]] <- data.frame(age = age, transition = nm, p1 = est[[nm]],
          lcl = quantile(draws[, nm], 0.025), ucl = quantile(draws[, nm], 0.975), row.names = NULL)
      }
    }
  }
  t4 <- do.call(rbind, rows)
  t4$transition <- factor(t4$transition, c("free_to_2", "mild_to_2", "p_2_3", "p_3_4"),
    c("Incidence: cataract-free -> unmet need [<6/18-6/60]", "Incidence: mild cataract -> unmet need [<6/18-6/60]",
      "Progression: [<6/18-6/60] -> [<6/60-3/60]", "Progression: [<6/60-3/60] -> [<3/60]"))
  t4 <- t4[order(t4$transition, t4$age), ]
  attr(t4, "death_ratio") <- msm_death_ratios(pooled)
  t4
}

# Ratio of death intensities, each unmet-need state vs no unmet need, from the
# pooled log baseline intensities (age effect on death is shared, so the ratio
# is the same at every age)
msm_death_ratios <- function(pooled) {
  if (is.null(pooled)) return(NULL)
  st <- c("2" = "un_618_660", "3" = "un_660_360", "4" = "un_lt360")
  do.call(rbind, lapply(names(st), function(s) {
    p <- paste0("logbaseline:", s, "-6")
    if (!p %in% names(pooled$b)) p <- "logbaseline:2-6"          # shared-death model
    d <- pooled$b[[p]] - pooled$b[["logbaseline:1-6"]]
    vd <- pooled$V[p, p] + pooled$V["logbaseline:1-6", "logbaseline:1-6"] - 2 * pooled$V[p, "logbaseline:1-6"]
    data.frame(state = st[[s]], ratio = exp(d), lcl = exp(d - 1.96 * sqrt(vd)), ucl = exp(d + 1.96 * sqrt(vd)),
               cohorts = pooled$k)
  }))
}

# Age-varying death ratios from the msm sensitivity model with a separate age
# effect on unmet-need death: ratio_s(a) = exp(lb_s - lb_1 + (g_un - g_1)(a-65)/10)
MSM_AGE_DEATH_PARAMS <- c("logbaseline:1-6", "logbaseline:2-6", "logbaseline:3-6", "logbaseline:4-6", "age_c:1-6", "age_c:2-6")
msm_death_ratios_by_age <- function(pooled) {
  if (is.null(pooled) || !all(MSM_AGE_DEATH_PARAMS %in% names(pooled$b))) return(NULL)
  st <- c("2" = "un_618_660", "3" = "un_660_360", "4" = "un_lt360")
  do.call(rbind, lapply(names(st), function(s) do.call(rbind, lapply(PRED_AGES, function(a) {
    x <- setNames(rep(0, length(pooled$b)), names(pooled$b))
    x[paste0("logbaseline:", s, "-6")] <- 1; x["logbaseline:1-6"] <- -1
    x["age_c:2-6"] <- (a - 65) / 10; x["age_c:1-6"] <- -(a - 65) / 10
    l <- sum(x * pooled$b); se <- sqrt(as.numeric(t(x) %*% pooled$V %*% x))
    data.frame(state = st[[s]], age = a, ratio = exp(l), lcl = exp(l - 1.96 * se), ucl = exp(l + 1.96 * se), cohorts = pooled$k)
  }))))
}

pooled_param_table <- function(pooled, label) {
  if (is.null(pooled)) return(NULL)
  se <- sqrt(diag(pooled$V))
  data.frame(analysis = label, parameter = names(pooled$b), estimate = pooled$b, se = se,
             lcl = pooled$b - 1.96 * se, ucl = pooled$b + 1.96 * se, tau2 = pooled$tau2[names(pooled$b)],
             i2 = pooled$i2[names(pooled$b)], cohorts = pooled$k, method = pooled$method, row.names = NULL)
}

# ---- binomial regression ---------------------------------------------------------------
GLM_DEF <- list(
  incidence_free  = list(from = "cataract_free", event = c("un_618_660", "un_660_360", "un_lt360")),
  incidence_mild  = list(from = "mild",          event = c("un_618_660", "un_660_360", "un_lt360")),
  progression_2_3 = list(from = "un_618_660",    event = c("un_660_360", "un_lt360")),
  progression_3_4 = list(from = "un_660_360",    event = c("un_lt360")))
LIVING <- c("cataract_free", "mild", "un_618_660", "un_660_360", "un_lt360")
AGE_MID <- c("40-49" = 45, "50-59" = 55, "60-69" = 65, "70-79" = 75, "80+" = 85)

predict_rates <- function(b, V, label, extra = list()) {
  nd <- expand.grid(age = PRED_AGES, female = 0.5)
  X <- cbind(1, (nd$age - 65) / 10, nd$female)
  lp <- as.numeric(X %*% b[c("(Intercept)", "age_c", "female")])
  se <- sqrt(rowSums((X %*% V[c("(Intercept)", "age_c", "female"), c("(Intercept)", "age_c", "female")]) * X))
  data.frame(analysis = label, age = nd$age, rate = exp(lp), rate_lcl = exp(lp - 1.96 * se), rate_ucl = exp(lp + 1.96 * se),
             p1 = 1 - exp(-exp(lp)), p1_lcl = 1 - exp(-exp(lp - 1.96 * se)), p1_ucl = 1 - exp(-exp(lp + 1.96 * se)), extra)
}

glm_two_stage <- function(returns, spec = "main_excl_surgery") {
  res <- list()
  for (tn in names(GLM_DEF)) {
    el <- list()
    for (r in returns) {
      g <- r$estimates$glm[[paste(spec, tn, sep = "__")]]
      if (!is.null(g)) el[[r$cohort_id]] <- list(b = g$coef, V = g$vcov)
    }
    p <- pool_mv(el, c("(Intercept)", "age_c", "female"))
    if (!is.null(p)) res[[tn]] <- list(pooled = p, pred = predict_rates(p$b, p$V, paste0("two-stage ", spec),
                                                                          list(transition = tn, cohorts = p$k)))
  }
  res
}

# One-stage: aggregate rows (interval x length x age group x sex) from every
# cohort; cloglog binomial with offset log(median interval) and a random
# cohort intercept. Age = midpoint of the age group.
glm_one_stage <- function(returns, surgery = c("exclude", "event")) {
  surgery <- match.arg(surgery)
  rows <- list()
  for (r in returns) {
    tr <- r$transitions; if (is.null(tr) || !nrow(tr)) next
    for (tn in names(GLM_DEF)) {
      d <- tr[tr$from_state == GLM_DEF[[tn]]$from, ]
      ev_cols <- GLM_DEF[[tn]]$event; if (surgery == "event") ev_cols <- c(ev_cols, "operated")
      den_cols <- if (surgery == "exclude") LIVING else c(LIVING, "operated")
      ev <- rowSums(d[, ev_cols, drop = FALSE]); den <- rowSums(d[, den_cols, drop = FALSE])
      ok <- !is.na(ev) & !is.na(den) & den > 0 & !is.na(d$interval_years_median) & d$interval_years_median > 0
      if (!any(ok)) next
      rows[[length(rows) + 1]] <- data.frame(cohort = r$cohort_id, transition = tn, events = ev[ok], n = den[ok],
        t = d$interval_years_median[ok], age_c = (AGE_MID[d$age_group[ok]] - 65) / 10,
        female = as.integer(d$gender[ok] == "female"))
    }
  }
  if (!length(rows)) return(NULL)
  dat <- do.call(rbind, rows)
  res <- list()
  for (tn in names(GLM_DEF)) {
    d <- dat[dat$transition == tn, ]
    if (sum(d$events) < 5) next
    k <- length(unique(d$cohort))
    f <- if (k > 1) cbind(events, n - events) ~ age_c + female + offset(log(t)) + (1 | cohort)
         else cbind(events, n - events) ~ age_c + female + offset(log(t))
    fit <- tryCatch(suppressMessages(if (k > 1) lme4::glmer(f, data = d, family = binomial(link = "cloglog"))
                    else glm(f, data = d, family = binomial(link = "cloglog"))), error = function(e) NULL)
    if (is.null(fit)) next
    b <- if (k > 1) lme4::fixef(fit) else coef(fit)
    if (!all(c("(Intercept)", "age_c", "female") %in% names(b)) || anyNA(b)) {
      message("one-stage ", tn, " (surgery ", surgery, "): covariates not estimable, skipped"); next
    }
    V <- as.matrix(vcov(fit)); dimnames(V) <- list(names(b), names(b))
    res[[tn]] <- list(b = b, V = V, cohorts = k,
                      tau = if (k > 1) as.data.frame(lme4::VarCorr(fit))$sdcor[1] else 0,
                      pred = predict_rates(b, V, paste0("one-stage, surgery ", surgery),
                                           list(transition = tn, cohorts = k)))
  }
  res
}
