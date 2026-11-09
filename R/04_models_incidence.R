# =============================================================================
# 04_models_incidence.R — multi-state (msm) and binomial regression models
# Only coefficients, variance-covariance matrices and model predictions are
# returned; no individual-level data.
# =============================================================================

PRED_AGES <- c(55, 65, 75, 85)

# ---- msm specification ----------------------------------------------------------
# States (main): 1 no unmet need, 2 [<6/18-6/60], 3 [<6/60-3/60], 4 [<3/60],
#                5 operated, 6 died.     merge_34: 3 = [<6/60], 4 operated, 5 died
# Structure follows the plan and the colleague's 04_msm.R (options matched):
#  - adjacent progression only (no regression); surgery from any living state;
#    death from every living state
#  - one death intensity shared by "no unmet need" and "operated"; unmet-need
#    states each have their own (separate_death = TRUE, main) or share one
#  - optional: one surgery intensity shared by the unmet-need states
#    (settings$msm_share_surgery_unmet)
#  - age at baseline (per 10 years, centred at 65), optionally with linear-spline
#    terms (knots settings$msm_spline_knots), with one effect shared by the
#    progression transitions, one by surgery and one by death
#  - mild on incidence (1-2) only
#  - sex on surgery and death in every model (one effect each), as adjustment;
#    the sex model adds sex on progression, to test whether men and women
#    progress at different rates (sex_on_progression = TRUE)
# age_death_by_unmet = TRUE (sensitivity): unmet-need death gets its own age
# effect, so the ratio of death intensities can change with age.
msm_spec <- function(merge_34 = FALSE, allow_regression = FALSE, sex_on_progression = FALSE,
                     separate_death = TRUE, age_death_by_unmet = FALSE, spline_knots = NULL,
                     share_surgery_unmet = isTRUE(settings$msm_share_surgery_unmet)) {
  un <- if (merge_34) 2:3 else 2:4
  op <- max(un) + 1; dead <- op + 1; ns <- dead
  Q <- matrix(0, ns, ns)
  for (s in c(1, un)) {
    if (s < max(un)) Q[s, s + 1] <- 0.05                    # progression
    if (allow_regression && s > 1) Q[s, s - 1] <- 0.02       # regression
    Q[s, op] <- 0.02; Q[s, dead] <- 0.02                     # surgery, death
  }
  Q[op, dead] <- 0.02
  tr <- which(t(Q) > 0, arr.ind = TRUE)[, 2:1, drop = FALSE]   # row-wise order
  tr <- tr[order(tr[, 1], tr[, 2]), , drop = FALSE]
  lab <- paste0(tr[, 1], "-", tr[, 2])
  # baseline constraints
  grp <- seq_along(lab)
  death_none <- lab %in% c(paste0("1-", dead), paste0(op, "-", dead))
  death_un   <- lab %in% paste0(un, "-", dead)
  surg_un    <- lab %in% paste0(un, "-", op)
  grp[death_none] <- min(grp[death_none])
  if (!separate_death) grp[death_un] <- min(grp[death_un])
  if (share_surgery_unmet) grp[surg_un] <- min(grp[surg_un])
  qconstraint <- as.integer(factor(grp, levels = unique(grp)))
  # covariates
  prog <- paste0(c(1, un[-length(un)]), "-", c(un))
  deaths <- lab[death_none | death_un]
  surg <- lab[tr[, 2] == op]
  cov_tr <- lab[lab %in% c(prog, surg, deaths)]            # transition order
  aterms <- age_term_names(spline_knots)
  covs <- lapply(cov_tr, function(l) {
    terms <- aterms
    if (l == "1-2") terms <- c(terms, "mild")
    if (l %in% c(surg, deaths) || (sex_on_progression && l %in% prog)) terms <- c(terms, "female")
    as.formula(paste("~", paste(terms, collapse = " + ")))
  })
  names(covs) <- cov_tr
  type_grp <- ifelse(cov_tr %in% prog, "prog", ifelse(cov_tr %in% surg, "surg", "death"))
  age_grp <- type_grp
  if (age_death_by_unmet) age_grp[cov_tr %in% lab[death_un]] <- "death_unmet"
  age_con <- as.integer(factor(age_grp, levels = unique(age_grp)))
  constraint <- setNames(rep(list(age_con), length(aterms)), aterms)
  # sex: one effect shared by surgery transitions and one by death transitions
  # (all models); the sex model adds one shared by the progression transitions
  fem <- if (sex_on_progression) rep(TRUE, length(cov_tr)) else cov_tr %in% c(surg, deaths)
  constraint$female <- as.integer(factor(type_grp[fem], levels = unique(type_grp[fem])))
  list(Q = Q, labels = lab, qconstraint = qconstraint, covariates = covs, constraint = constraint,
       n_states = ns, dead = dead, op = op, un = un, prog = prog, age_death_by_unmet = age_death_by_unmet,
       spline_knots = spline_knots, sex = TRUE, merge_34 = merge_34)
}

# Age terms: linear, plus linear-spline terms max(age - knot, 0) / 10
age_term_names <- function(knots) c("age_c", if (length(knots)) paste0("age_s", seq_along(knots)))
add_age_terms <- function(d, knots) {
  for (k in seq_along(knots)) d[[paste0("age_s", k)]] <- pmax(d$age - knots[k], 0) / 10
  d
}
# Covariate values for predictions at a given age
msm_cov <- function(spec, age, mild = 0, female = 0.5) {
  v <- list(age_c = (age - 65) / 10)
  for (k in seq_along(spec$spline_knots)) v[[paste0("age_s", k)]] <- max(age - spec$spline_knots[k], 0) / 10
  v$mild <- mild
  if (isTRUE(spec$sex)) v$female <- female
  v
}

# ---- fitting -------------------------------------------------------------------
# hidden = TRUE: hidden Markov model allowing misclassification of the observed
# state by one band among the living unmet-need states (1-4); probabilities
# fixed at `misc` unless estimate_misc (with two waves they are not identifiable).
# Starting values: crude estimates, with zeros for rare transitions set to 0.001.
fit_msm <- function(md, spec, pci = NULL, hidden = FALSE, misc = 0.05, estimate_misc = FALSE) {
  if (!requireNamespace("msm", quietly = TRUE)) stop("Package msm is needed: install.packages('msm')", call. = FALSE)
  md <- add_age_terms(md, spec$spline_knots)
  if (hidden) md <- md[!md$state %in% c(98, 99), ]          # censored rows are not used in the HMM
  md <- md[order(md$participantId, md$years), ]
  md <- md[md$participantId %in% md$participantId[duplicated(md$participantId)], ]   # >= 2 observations
  # censoring codes: 99 = alive, state unknown (any living state); 98 = alive
  # after surgery. Only pass codes present in the data (avoids msm warnings).
  cens <- c(99, 98); cst <- list(seq_len(spec$op), spec$op)
  keep <- cens %in% md$state
  cens <- cens[keep]; cst <- cst[keep]
  if (!length(cens)) { cens <- NULL; cst <- NULL }
  Q0 <- tryCatch(msm::crudeinits.msm(state ~ years, subject = participantId, data = md, qmatrix = spec$Q,
                                     censor = if (!hidden) cens, censor.states = if (!hidden) cst),
                 error = function(e) spec$Q)
  Q0[spec$Q > 0 & Q0 <= 0] <- 0.001
  args <- list(formula = state ~ years, subject = quote(participantId), data = md, qmatrix = Q0,
               obstype = md$obstype, qconstraint = spec$qconstraint, covariates = spec$covariates,
               constraint = spec$constraint, pci = pci,
               center = FALSE,   # baseline intensities at age 65, mild = 0: common reference for pooling
               control = list(maxit = 10000, fnscale = max(1000, nrow(md))))
  if (!hidden && length(cens)) { args$censor <- cens; args$censor.states <- if (length(cens) == 1) cst[[1]] else cst }
  if (hidden) {
    nl <- max(spec$un)                                        # living unmet-need states 1..nl
    E <- matrix(0, spec$n_states, spec$n_states)
    for (i in 1:nl) for (j in 1:nl) if (abs(i - j) == 1) E[i, j] <- misc
    args$ematrix <- E
    b <- md$state[!duplicated(md$participantId)]
    args$initprobs <- c(tabulate(b, nl) / length(b), rep(0, spec$n_states - nl))
    args$est.initprobs <- TRUE
    if (!estimate_misc) {
      # Fix the misclassification probabilities. msm's fixedpars counts unique,
      # non-auxiliary parameters excluding structurally-zero covariate effects;
      # get that layout from one likelihood evaluation (as in the colleague's 04_msm.R).
      a0 <- args; a0$fixedpars <- TRUE
      f0 <- tryCatch(do.call(msm::msm, a0), error = function(e) NULL)
      if (is.null(f0)) { log_msg("HMM set-up failed"); return(NULL) }
      pd <- f0$paramdata
      real <- setdiff(seq_along(pd$plabs), union(which(pd$plabs %in% msm:::.msm.AUXPARS), pd$duppars))
      inds <- rep(1, length(real))
      cc <- abs(f0$qcmodel$constr); cri <- as.vector(f0$qcmodel$cri)
      inds[f0$qmodel$ndpars + cc[!duplicated(cc)]] <- cri[!duplicated(cc)]
      short <- real[inds == 1]
      args$fixedpars <- which(pd$plabs[short] == "p")
    }
  }
  fit <- tryCatch(do.call(msm::msm, args), error = function(e) { log_msg("msm failed: ", conditionMessage(e)); NULL })
  if (!is.null(fit) && (is.null(fit$covmat) || isTRUE(fit$opt$convergence != 0) || !isTRUE(fit$foundse)))
    log_msg("WARNING: msm did not converge or Hessian not positive definite; estimates returned but check.")
  fit
}

# ---- summaries -------------------------------------------------------------------
# Extract everything needed centrally from one msm fit. If `ad` is given, also
# the model checks (observed vs expected by baseline state; predicted vs
# observed cumulative incidence).
summarise_msm <- function(fit, spec, md, name, ad = NULL) {
  if (is.null(fit)) return(list(name = name, failed = TRUE))
  # one model's problems should never stop the run: record it as failed
  tryCatch(summarise_msm_(fit, spec, md, name, ad), error = function(e) {
    log_msg("WARNING: could not summarise ", name, ": ", conditionMessage(e))
    list(name = name, failed = TRUE)
  })
}
summarise_msm_ <- function(fit, spec, md, name, ad = NULL) {
  pd <- fit$paramdata
  # parameter order in msm: log baseline intensity per transition, then each
  # covariate effect per transition (zeros fixed where a covariate is not used)
  nt <- length(spec$labels)
  covn <- setdiff(names(fit$Qmatrices), c("logbaseline", "baseline"))
  plab <- c(paste0("logbaseline:", spec$labels), paste0(rep(covn, each = nt), ":", rep(spec$labels, length(covn))))
  plab <- c(plab, rep("other", max(0, length(pd$params) - length(plab))))[seq_along(pd$params)]
  # index = position in fit$covmat (which covers all parameters, fixed included)
  est <- data.frame(model = name, parameter = plab, index = seq_along(pd$params), estimate = pd$params,
                    se = if (!is.null(fit$covmat)) sqrt(pmax(diag(fit$covmat), 0)) else NA,
                    constraint_group = pd$constr, fixed = seq_along(pd$params) %in% pd$fixedpars,
                    stringsAsFactors = FALSE)
  est <- est[!est$constraint_group %in% est$constraint_group[est$fixed], ]
  # Q and P(1) at prediction ages, sex-averaged (female = 0.5 where used), mild = 0 and 1
  B <- if (!is.null(settings$n_sim)) settings$n_sim else 1000
  preds <- list()
  for (a in PRED_AGES) for (mild in 0:1) {
    cv <- msm_cov(spec, a, mild)
    # if standard errors are not available (Hessian not positive definite),
    # keep point estimates and leave the intervals blank
    has_se <- isTRUE(fit$foundse)
    q <- tryCatch(msm::qmatrix.msm(fit, covariates = cv, ci = if (has_se) "delta" else "none"), error = function(e) NULL)
    p <- if (has_se) tryCatch(msm::pmatrix.msm(fit, t = 1, covariates = cv, ci = "normal", B = B), error = function(e) NULL) else NULL
    if (is.null(p)) p <- tryCatch(list(estimates = msm::pmatrix.msm(fit, t = 1, covariates = cv, ci = "none")), error = function(e) NULL)
    if (!is.null(q)) {
      qe <- if (is.list(q)) q$estimates else q
      cell <- function(m, i, j) if (is.null(m)) NA_real_ else m[i, j]
      for (l in spec$labels) {
        ij <- as.integer(strsplit(l, "-")[[1]])
        preds[[length(preds) + 1]] <- data.frame(model = name, age = a, mild = mild, transition = l,
          q = qe[ij[1], ij[2]], q_se = cell(if (is.list(q)) q$SE, ij[1], ij[2]),
          q_lcl = cell(if (is.list(q)) q$L, ij[1], ij[2]), q_ucl = cell(if (is.list(q)) q$U, ij[1], ij[2]),
          p1 = cell(p$estimates, ij[1], ij[2]), p1_lcl = cell(p$L, ij[1], ij[2]), p1_ucl = cell(p$U, ij[1], ij[2]))
      }
    }
  }
  # Ratio of death intensities for each unmet-need state vs no unmet need
  d <- spec$dead
  ratio_at <- function(s, a) {
    qr <- tryCatch(msm::qratio.msm(fit, ind1 = c(s, d), ind2 = c(1, d), covariates = msm_cov(spec, a, 0)),
                   error = function(e) NULL)
    if (is.null(qr)) return(NULL)
    g <- function(k) if (k %in% names(qr)) qr[[k]] else NA_real_
    data.frame(model = name, from_state = s, ratio = g("estimate"), se = g("se"), lcl = g("L"), ucl = g("U"))
  }
  dr <- do.call(rbind, lapply(spec$un, ratio_at, a = 65))
  dr_age <- if (isTRUE(spec$age_death_by_unmet)) do.call(rbind, lapply(spec$un, function(s)
    do.call(rbind, lapply(PRED_AGES, function(a) { x <- ratio_at(s, a); if (!is.null(x)) x$age <- a; x })))) else NULL
  list(name = name, failed = FALSE, converged = isTRUE(fit$opt$convergence == 0) && isTRUE(fit$foundse),
       minus2loglik = fit$minus2loglik, n_params = length(pd$opt$par), n_obs = nrow(md),
       n_subjects = length(unique(md$participantId)),
       params = est, opt_par = pd$opt$par, covmat = fit$covmat, qmatrices = fit$Qmatrices,
       predictions = do.call(rbind, preds),
       death_ratio = dr, death_ratio_by_age = dr_age,
       model_check = if (!is.null(ad)) tryCatch(model_check_baseline(fit, spec, ad), error = function(e) NULL),
       cuminc_check = if (!is.null(ad)) tryCatch(predicted_cuminc(fit, spec, ad), error = function(e) NULL),
       spec = spec[c("labels", "qconstraint", "constraint", "spline_knots", "merge_34")])
}

# ---- model checks (plan section 4.5; after the colleague's 04_msm.R) ------------
# Uses each person's first interval from baseline (model states). Expected
# values come from each person's own P(t) = exp(Qt) at their age, sex, mild
# status and follow-up time, summed within baseline state:
#   A. died vs alive, among everyone with known vital status at the next wave
#   B. state among those re-examined alive (expected renormalised over the
#      living states)
# msm state number for each named state (with severe states merged if needed)
msm_state_of <- function(x, merged) { s <- MSM_STATE[x]; if (merged) { s[s == 4] <- 3; s[s == 5] <- 4 }; s }
first_intervals <- function(ad, merged = FALSE) {
  iv <- ad$intervals[ad$intervals$from_wave == 0 & !is.na(ad$intervals$t_scheduled) & ad$intervals$t_scheduled > 0, ]
  iv$from <- msm_state_of(iv$from_state, merged)
  iv$key <- paste(iv$from, iv$from_state == "mild", round(iv$age_start, 1), iv$female, round(iv$t_scheduled, 2))
  iv
}
expected_P <- function(fit, spec, iv) {
  u <- iv[!duplicated(iv$key), ]
  P <- t(vapply(seq_len(nrow(u)), function(i)
    msm::pmatrix.msm(fit, t = u$t_scheduled[i],
                     covariates = msm_cov(spec, u$age_start[i], as.integer(u$from_state[i] == "mild"), u$female[i]))[u$from[i], ],
    numeric(spec$n_states)))
  P[match(iv$key, u$key), , drop = FALSE]
}
model_check_baseline <- function(fit, spec, ad) {
  merged <- isTRUE(spec$merge_34)
  iv <- first_intervals(ad, merged)
  iv <- iv[iv$outcome %in% c(STATES6, "died", "alive_not_reexamined"), ]
  E <- expected_P(fit, spec, iv)
  grp <- factor(iv$from_state, FROM_STATES)
  A <- data.frame(check = "A. Died by next wave (known vital status)", baseline_state = levels(grp), followup_state = "died",
                  n = as.vector(table(grp)), observed = as.vector(tapply(iv$outcome == "died", grp, sum)),
                  expected = round(as.vector(tapply(E[, spec$dead], grp, sum)), 1))
  ex <- iv$outcome %in% STATES6
  El <- E[ex, 1:spec$op, drop = FALSE]; El <- El / rowSums(El)
  g <- droplevels(grp[ex])
  to <- factor(msm_state_of(iv$outcome[ex], merged), levels = 1:spec$op)
  obs <- table(g, to)
  expd <- rowsum(El, g)[rownames(obs), , drop = FALSE]
  B <- data.frame(check = "B. State at next wave among those re-examined",
                  baseline_state = rep(rownames(obs), each = spec$op),
                  followup_state = rep(if (merged) c("no unmet need", "un_618_660", "un_lt660", "operated")
                                       else c("no unmet need", "un_618_660", "un_660_360", "un_lt360", "operated"), nrow(obs)),
                  n = rep(rowSums(obs), each = spec$op), observed = as.vector(t(obs)), expected = round(as.vector(t(expd)), 1))
  out <- rbind(A, B)
  out$obs_minus_exp <- round(out$observed - out$expected, 1)
  out
}

# Predicted vs observed cumulative incidence (links the descriptive proportions
# to the model): P(unmet need or operated at t | alive), from no unmet need at
# baseline, over each person's own interval, and at the standard ages for t = 5.
predicted_cuminc <- function(fit, spec, ad) {
  iv <- first_intervals(ad, isTRUE(spec$merge_34))
  iv <- iv[iv$from_state %in% c("cataract_free", "mild") & iv$outcome %in% STATES6, ]
  E <- expected_P(fit, spec, iv)
  iv$pred <- rowSums(E[, 2:spec$op, drop = FALSE]) / (1 - E[, spec$dead])
  iv$obs <- as.numeric(iv$outcome %in% c("un_618_660", "un_660_360", "un_lt360", "operated"))
  A <- do.call(rbind, lapply(c("cataract_free", "mild"), function(m) {
    s <- iv[iv$from_state == m, ]
    if (!nrow(s)) return(NULL)
    ag <- droplevels(factor(as.character(s$age_group)))
    rbind(data.frame(group = m, age_group = "All ages", n = nrow(s), observed = mean(s$obs), predicted = mean(s$pred)),
          data.frame(group = m, age_group = levels(ag), n = as.vector(table(ag)),
                     observed = as.vector(tapply(s$obs, ag, mean)), predicted = as.vector(tapply(s$pred, ag, mean))))
  }))
  A$comparison <- "Over each participant's own first follow-up interval"
  pr5 <- function(a, m) { P <- msm::pmatrix.msm(fit, t = 5, covariates = msm_cov(spec, a, m)); sum(P[1, 2:spec$op]) / (1 - P[1, spec$dead]) }
  Bt <- do.call(rbind, lapply(PRED_AGES, function(a) data.frame(group = c("cataract_free", "mild"),
          age_group = paste0("age ", a), n = NA, observed = NA, predicted = c(pr5(a, 0), pr5(a, 1)),
          comparison = "Predicted 5-year cumulative incidence at standard age")))
  out <- rbind(A, Bt)
  out$observed <- round(out$observed, 3); out$predicted <- round(out$predicted, 3)
  out
}

# Support check: deaths by the last state observed before death (msm cannot
# see the exact state at death in panel data, so this is a guide only)
deaths_by_last_state <- function(md) {
  md <- md[order(md$participantId, md$years), ]
  prev <- ave(md$state, md$participantId, FUN = function(x) c(NA, x[-length(x)]))
  lab <- c("1" = "no unmet need", "2" = "un_618_660", "3" = "un_660_360", "4" = "un_lt360", "5" = "operated")
  t <- table(factor(lab[as.character(prev[md$state == 6 & !is.na(prev)])], lab))
  data.frame(last_state_before_death = names(t), deaths = as.integer(t))
}

lrt <- function(small, big, test) {
  if (is.null(small) || is.null(big) || isTRUE(small$failed) || isTRUE(big$failed)) return(NULL)
  lr <- small$minus2loglik - big$minus2loglik; df <- big$n_params - small$n_params
  data.frame(test = test, lr_stat = lr, df = df, p = pchisq(lr, df, lower.tail = FALSE))
}

# Too few deaths in an unmet-need state makes its death intensity impossible
# to estimate, and the model fails to converge. Flag this and point to the fix.
SPARSE_DEATHS <- 10
check_sparse_states <- function(dls, main_ok, merged) {
  un <- dls[dls$last_state_before_death %in% c("un_618_660", "un_660_360", "un_lt360"), ]
  few <- un$last_state_before_death[un$deaths < SPARSE_DEATHS]
  msg <- NULL
  if (!merged && (length(few) || !main_ok))
    msg <- paste0("Main multi-state model ", if (!main_ok) "did not converge" else "may be unstable",
                  if (length(few)) paste0("; fewer than ", SPARSE_DEATHS, " deaths after: ", paste(few, collapse = ", ")),
                  ". Consider setting msm_merge_severe = TRUE in section 7 of the config ",
                  "(combines the two most severe unmet-need states) and re-running.")
  if (!is.null(msg)) { log_msg("WARNING: ", msg); add_check("Sparse unmet-need states in multi-state model", "WARNING", NA, msg) }
  invisible(msg)
}

run_msm_models <- function(ad) {
  out <- list()
  pci <- settings$msm_period_cuts
  # msm_merge_severe = TRUE: the two most severe unmet-need states are combined
  # in every multi-state model for this cohort
  merge <- isTRUE(settings$msm_merge_severe)
  md_full <- build_msm_data(ad)
  out$deaths_by_last_state <- deaths_by_last_state(md_full)
  md <- if (merge) build_msm_data(ad, merge_34 = TRUE) else md_full
  S <- function(...) msm_spec(merge_34 = merge, ...)
  sp <- S()
  log_msg("Fitting msm (main, separate death intensity per unmet-need state",
          if (merge) "; severe states merged" else "", ") on ",
          length(unique(md$participantId)), " persons, ", nrow(md), " observations")
  out$main <- summarise_msm(fit_msm(md, sp, pci), sp, md, "msm_main", ad = ad)
  check_sparse_states(out$deaths_by_last_state, isTRUE(out$main$converged), merge)
  # Shared death intensity for unmet-need states: fallback, and a test of
  # whether mortality differs by impairment threshold
  log_msg("Fitting msm with shared death intensity for unmet-need states")
  sp_sh <- S(separate_death = FALSE)
  out$shared_death <- summarise_msm(fit_msm(md, sp_sh, pci), sp_sh, md, "msm_shared_death")
  out$death_lrt <- lrt(out$shared_death, out$main, "death intensity differs by unmet-need state")
  log_msg("Fitting msm + sex")
  sp_sex <- S(sex_on_progression = TRUE)
  out$sex <- summarise_msm(fit_msm(md, sp_sex, pci), sp_sex, md, "msm_sex")
  out$sex_lrt <- lrt(out$main, out$sex, "sex effect on progression (men vs women)")
  if (isTRUE(settings$run_sensitivity)) {
    log_msg("msm sensitivity: separate age effect on unmet-need death (effect modification by age)")
    sp_ad <- S(age_death_by_unmet = TRUE)
    out$age_death <- summarise_msm(fit_msm(md, sp_ad, pci), sp_ad, md, "msm_age_by_state_death")
    out$age_death_lrt <- lrt(out$main, out$age_death, "age effect on death differs for unmet-need states")
    if (length(settings$msm_spline_knots)) {
      log_msg("msm sensitivity: linear-spline age (knots ", paste(settings$msm_spline_knots, collapse = ", "), ")")
      sp_sp <- S(spline_knots = settings$msm_spline_knots)
      out$age_spline <- summarise_msm(fit_msm(md, sp_sp, pci), sp_sp, md, "msm_age_spline")
      out$age_spline_lrt <- lrt(out$main, out$age_spline, "spline vs linear age")
    }
    if (!is.null(settings$hmm_misclassification)) {
      log_msg("msm sensitivity: hidden Markov model, misclassification ", settings$hmm_misclassification,
              if (isTRUE(settings$hmm_estimate_misc)) " (estimated)" else " (fixed)")
      out$hmm <- summarise_msm(fit_msm(md, sp, pci, hidden = TRUE, misc = settings$hmm_misclassification,
                                       estimate_misc = isTRUE(settings$hmm_estimate_misc)), sp, md, "msm_hmm")
    }
    if (!merge) {
      log_msg("msm sensitivity: states 3+4 merged")
      md34 <- build_msm_data(ad, merge_34 = TRUE)
      sp34 <- msm_spec(merge_34 = TRUE)
      out$merged_34 <- summarise_msm(fit_msm(md34, sp34, pci), sp34, md34, "msm_merged_34")
    }
    log_msg("msm sensitivity: aged 50+")
    md50 <- md[md$age >= 50, ]
    out$age50 <- summarise_msm(fit_msm(md50, sp, pci), sp, md50, "msm_age50plus")
  }
  out
}

# ---- binomial regression per transition ----------------------------------------
# cloglog link with offset log(t): P(event in t) = 1 - exp(-rate * t), so the
# intercept is the log annual rate at age 65 (age_c = 0) for males.
GLM_TRANSITIONS <- list(
  incidence_free   = list(from = "cataract_free", event = c("un_618_660", "un_660_360", "un_lt360"), type = "worse"),
  incidence_mild   = list(from = "mild",          event = c("un_618_660", "un_660_360", "un_lt360"), type = "worse"),
  progression_2_3  = list(from = "un_618_660",    event = c("un_660_360", "un_lt360"), type = "worse"),
  progression_3_4  = list(from = "un_660_360",    event = c("un_lt360"), type = "worse")
)

make_design <- function(d, wts = NULL) {
  ids <- if (all(is.na(d$clusterId))) ~participantId else ~clusterId
  strata <- if (all(is.na(d$stratumId))) NULL else ~stratumId
  w <- if (!is.null(wts)) wts else if (all(is.na(d$weight))) rep(1, nrow(d)) else d$weight
  d$.w <- w
  survey::svydesign(ids = ids, strata = strata, weights = ~.w, data = d, nest = TRUE)
}

fit_glm_one <- function(iv, tr, surgery = c("exclude", "event"), age_form = "linear", wts_col = NULL) {
  surgery <- match.arg(surgery)
  d <- iv[iv$from_state == tr$from & iv$outcome %in% c(STATES6) & !is.na(iv$t_years), ]
  if (surgery == "exclude") d <- d[d$outcome != "operated", ]
  ev <- tr$event; if (surgery == "event") ev <- c(ev, "operated")
  d$event <- as.integer(d$outcome %in% ev)
  if (nrow(d) < 20 || sum(d$event) < 5) return(NULL)   # too sparse to estimate
  d$log_t <- log(d$t_years)
  f <- if (age_form == "spline") event ~ splines::ns(age_start, knots = c(60, 70, 80), Boundary.knots = c(40, 95)) + female + offset(log_t)
       else event ~ age_c + female + offset(log_t)
  des <- make_design(d, if (!is.null(wts_col)) d[[wts_col]] else NULL)
  fit <- tryCatch(survey::svyglm(f, design = des, family = quasibinomial(link = "cloglog")),
                  error = function(e) { log_msg("glm failed: ", conditionMessage(e)); NULL })
  if (is.null(fit)) return(NULL)
  nd <- expand.grid(age_start = PRED_AGES, female = c(0, 0.5, 1))
  nd$age_c <- (nd$age_start - 65) / 10; nd$log_t <- 0
  pr <- predict(fit, newdata = nd, type = "link", se.fit = TRUE)
  lp <- as.numeric(pr); se <- sqrt(diag(vcov(pr)))
  nd$log_rate <- lp; nd$log_rate_se <- se
  nd$rate <- exp(lp); nd$rate_lcl <- exp(lp - 1.96 * se); nd$rate_ucl <- exp(lp + 1.96 * se)
  nd$p1 <- 1 - exp(-nd$rate); nd$p1_lcl <- 1 - exp(-nd$rate_lcl); nd$p1_ucl <- 1 - exp(-nd$rate_ucl)
  list(coef = coef(fit), vcov = vcov(fit), n = nrow(d), events = sum(d$event),
       person_years = sum(d$t_years), predictions = nd[, setdiff(names(nd), "log_t")])
}

run_glm_models <- function(ad) {
  if (!requireNamespace("survey", quietly = TRUE)) stop("Package survey is needed: install.packages('survey')", call. = FALSE)
  iv <- ad$intervals
  # Inverse probability of re-examination among known survivors (sensitivity)
  iv$ipw <- NA_real_
  alive <- iv$outcome %in% c(STATES6, "alive_not_reexamined")
  if (isTRUE(settings$run_sensitivity) && sum(alive) > 50) {
    a <- iv[alive, ]; a$re <- as.integer(a$outcome %in% STATES6)
    pm <- tryCatch(glm(re ~ age_c + female + from_state + interval, binomial, data = a), error = function(e) NULL)
    if (!is.null(pm)) {
      p <- predict(pm, type = "response")
      bw <- if (all(is.na(a$weight))) 1 else a$weight
      iv$ipw[alive] <- bw / pmax(p, 0.01)
    }
  }
  specs <- list(main_excl_surgery = list(surgery = "exclude", age = "linear", w = NULL),
                main_surgery_event = list(surgery = "event", age = "linear", w = NULL))
  if (isTRUE(settings$run_sensitivity)) specs <- c(specs, list(
                spline_excl_surgery = list(surgery = "exclude", age = "spline", w = NULL),
                ipw_excl_surgery    = list(surgery = "exclude", age = "linear", w = "ipw"),
                age50_excl_surgery  = list(surgery = "exclude", age = "linear", w = NULL, age50 = TRUE)))
  res <- list()
  for (sn in names(specs)) for (tn in names(GLM_TRANSITIONS)) {
    s <- specs[[sn]]
    d <- if (isTRUE(s$age50)) iv[iv$age_start >= 50, ] else iv
    if (!is.null(s$w) && all(is.na(d[[s$w]]))) next
    r <- fit_glm_one(d, GLM_TRANSITIONS[[tn]], s$surgery, s$age, s$w)
    if (!is.null(r)) res[[paste(sn, tn, sep = "__")]] <- c(list(spec = sn, transition = tn), r)
  }
  log_msg("Binomial regression: ", length(res), " models fitted")
  res
}
