# =============================================================================
# 06_figures.R — figures that help explain each cohort's results
# Base R graphics only (no extra packages). Built from the saved estimates
# (model_estimates.rds) and output tables, so LSHTM can also run them on any
# cohort's returned results:  make_figures("outputs/<cohort_id>")
#
#   fig1_followup_outcomes.png        what happened to people by the next
#                                     follow-up, by baseline state (observed)
#   fig2_annual_probabilities.png     annual probabilities of incidence and
#                                     progression at ages 55-85 (eCSC inputs)
#   fig3_mortality_hazard_ratios.png  hazard ratios by baseline state, main
#                                     analysis and vital-status bounds
#   fig4_model_check_rates_by_age.png model check: annual rates by age,
#                                     multi-state model vs binomial regression
# =============================================================================

FIG_COL <- list(series1 = "#2a78d6", series2 = "#eb6834", series3 = "#1baf7a",
                ink = "#0b0b0b", ink2 = "#52514e", grid = "#e4e3df", surface = "#fcfcfb")
fig_band <- function(hex, alpha = 0.18) grDevices::adjustcolor(hex, alpha.f = alpha)

# ---- Figure 4 (model check): annual transition rates by age ---------------------
# Multi-state model: rate(a) = exp(logbaseline + age effect * (a - 65)/10 [+ mild])
# with a delta-method 95% band from the parameter covariance matrix.
# Regression: cloglog rate at the same ages (sex-averaged), excluding surgery.
fig_transition_rates <- function(est, file) {
  m <- est$msm$main
  if (is.null(m) || is.null(m$params) || is.null(m$covmat)) return(invisible(NULL))
  p <- m$params; p <- p[!duplicated(p$parameter), ]
  merged <- isTRUE(m$spec$merge_34)
  panels <- list(
    list(title = "Incidence: cataract-free to unmet need <6/18", tr = "1-2", mild = FALSE, glm = "incidence_free"),
    list(title = "Incidence: mild cataract to unmet need <6/18", tr = "1-2", mild = TRUE,  glm = "incidence_mild"),
    list(title = if (merged) "Progression: <6/18–6/60 to <6/60" else "Progression: <6/18–6/60 to <6/60–3/60",
         tr = "2-3", mild = FALSE, glm = "progression_2_3"))
  if (!merged) panels[[4]] <- list(title = "Progression: <6/60–3/60 to <3/60", tr = "3-4", mild = FALSE, glm = "progression_3_4")
  ages <- seq(50, 90, by = 1)
  curve_msm <- function(pn) {
    lb <- paste0("logbaseline:", pn$tr)
    ag <- paste0("age_c:", pn$tr); if (!ag %in% p$parameter) ag <- "age_c:1-2"   # shared progression age effect
    terms <- c(lb, ag, if (pn$mild) "mild:1-2")
    if (!all(terms %in% p$parameter)) return(NULL)
    idx <- p$index[match(terms, p$parameter)]; b <- p$estimate[match(terms, p$parameter)]
    V <- m$covmat[idx, idx, drop = FALSE]
    X <- cbind(1, (ages - 65) / 10, if (pn$mild) 1)
    lp <- as.vector(X %*% b); se <- sqrt(pmax(rowSums((X %*% V) * X), 0))
    data.frame(age = ages, est = exp(lp), lcl = exp(lp - 1.96 * se), ucl = exp(lp + 1.96 * se))
  }
  curve_glm <- function(pn) {
    g <- est$glm[[paste0("main_excl_surgery__", pn$glm)]]
    if (is.null(g)) return(NULL)
    b <- g$coef[c("(Intercept)", "age_c", "female")]; V <- g$vcov[names(b), names(b)]
    X <- cbind(1, (ages - 65) / 10, 0.5)
    lp <- as.vector(X %*% b); se <- sqrt(pmax(rowSums((X %*% V) * X), 0))
    data.frame(age = ages, est = exp(lp), lcl = exp(lp - 1.96 * se), ucl = exp(lp + 1.96 * se))
  }
  grDevices::png(file, width = 2000, height = 1500 + 300 * (length(panels) > 3), res = 220, bg = FIG_COL$surface)
  on.exit(grDevices::dev.off())
  op <- graphics::par(mfrow = c(ceiling(length(panels) / 2), 2), mar = c(4, 4.5, 3, 1), oma = c(3, 0, 2.5, 0),
                      col.axis = FIG_COL$ink2, col.lab = FIG_COL$ink2, fg = FIG_COL$ink2, family = "sans", las = 1)
  on.exit(graphics::par(op), add = TRUE)
  for (pn in panels) {
    cm <- curve_msm(pn); cg <- curve_glm(pn)
    vals <- c(cm$est, cm$ucl, cg$est, cg$ucl)
    ymax <- if (length(vals) && any(is.finite(vals))) min(max(vals[is.finite(vals)]) * 1.05, 1) else 0.1
    graphics::plot(NA, xlim = range(ages), ylim = c(0, ymax), xlab = "Age at baseline (years)",
                   ylab = "Annual rate", main = "", axes = FALSE)
    graphics::abline(h = pretty(c(0, ymax)), col = FIG_COL$grid, lwd = 1)
    graphics::axis(1, col = NA, col.ticks = FIG_COL$grid); graphics::axis(2, col = NA, col.ticks = FIG_COL$grid)
    graphics::title(main = pn$title, col.main = FIG_COL$ink, font.main = 1, cex.main = 1.0, adj = 0)
    if (!is.null(cg)) {
      graphics::polygon(c(cg$age, rev(cg$age)), c(pmin(cg$lcl, ymax), rev(pmin(cg$ucl, ymax))), col = fig_band(FIG_COL$series2), border = NA)
      graphics::lines(cg$age, cg$est, col = FIG_COL$series2, lwd = 2.5, lty = 2)
    }
    if (!is.null(cm)) {
      graphics::polygon(c(cm$age, rev(cm$age)), c(pmin(cm$lcl, ymax), rev(pmin(cm$ucl, ymax))), col = fig_band(FIG_COL$series1), border = NA)
      graphics::lines(cm$age, cm$est, col = FIG_COL$series1, lwd = 2.5)
    }
    if (is.null(cm) && is.null(cg)) graphics::text(70, ymax / 2, "Not estimable", col = FIG_COL$ink2)
  }
  graphics::mtext(paste0("Model check: annual rates by age, two methods: ", est$cohort$cohort_name), outer = TRUE, line = 0.8,
                  col = FIG_COL$ink, cex = 1.15, adj = 0.02)
  graphics::par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  graphics::plot(0, 0, type = "n", axes = FALSE, xlab = "", ylab = "")
  graphics::legend("bottom", legend = c("Multi-state model", "Binomial regression (re-examined survivors, surgery excluded)"),
                   col = c(FIG_COL$series1, FIG_COL$series2), lwd = 2.5, lty = c(1, 2), bty = "n", horiz = TRUE,
                   text.col = FIG_COL$ink2, cex = 0.95, inset = c(0, 0.005))
  invisible(file)
}

# ---- Figure 3: mortality hazard ratios -----------------------------------------
fig_mortality <- function(outdir, est, file) {
  f <- file.path(outdir, "mortality_hazard_ratios.csv")
  if (!file.exists(f)) return(invisible(NULL))
  hr <- utils::read.csv(f, stringsAsFactors = FALSE)
  hr <- hr[!grepl(":age_c", hr$term) & grepl("^baseline_state", hr$term), ]
  main <- if (any(hr$model == "cox_main")) "cox_main" else "cloglog_main"
  models <- c(main, "cloglog_unknown_all_died", "cloglog_unknown_all_survived")
  labels <- c(if (main == "cox_main") "Main analysis (Cox)" else "Main analysis",
              "Unknown vital status: all died", "Unknown vital status: all survived")
  cols <- c(FIG_COL$series1, FIG_COL$series2, FIG_COL$series3)
  keep <- models %in% hr$model; models <- models[keep]; labels <- labels[keep]; cols <- cols[keep]
  hr <- hr[hr$model %in% models, ]
  state_lab <- c(mild = "Mild cataract", un_618_660 = "Unmet need <6/18–6/60", un_660_360 = "Unmet need <6/60–3/60",
                 un_lt360 = "Unmet need <3/60", un_lt660 = "Unmet need <6/60")
  hr$state <- sub("^baseline_state", "", hr$term)
  states <- intersect(names(state_lab), unique(hr$state))
  # drop non-estimable results (e.g. a group with no deaths) rather than plot them
  hr <- hr[is.finite(hr$hr) & is.finite(hr$lcl) & is.finite(hr$ucl) & hr$hr > 1e-3 & hr$hr < 1e3, ]
  nm <- length(models); gap <- 1
  ypos <- list(); y <- 0
  for (s in rev(states)) { for (k in rev(seq_len(nm))) { y <- y + 1; ypos[[paste(s, models[k])]] <- y }; y <- y + gap }
  xl <- range(c(hr$lcl, hr$ucl, 0.5, 4), na.rm = TRUE); xl <- c(max(xl[1], 0.1), min(xl[2], 50))
  grDevices::png(file, width = 1900, height = 300 + 120 * (y + 1), res = 220, bg = FIG_COL$surface)
  on.exit(grDevices::dev.off())
  op <- graphics::par(mar = c(4.5, 13, 3.5, 1.5), col.axis = FIG_COL$ink2, col.lab = FIG_COL$ink2, fg = FIG_COL$ink2, las = 1)
  on.exit(graphics::par(op), add = TRUE)
  graphics::plot(NA, xlim = xl, ylim = c(0.5, y + 0.5), log = "x", axes = FALSE, xlab = "Hazard ratio vs cataract-free (log scale)", ylab = "")
  ticks <- c(0.1, 0.25, 0.5, 1, 2, 4, 8, 16, 32); ticks <- ticks[ticks >= xl[1] & ticks <= xl[2]]
  graphics::abline(v = ticks, col = FIG_COL$grid); graphics::abline(v = 1, col = FIG_COL$ink2, lwd = 1.5)
  graphics::axis(1, at = ticks, labels = ticks, col = NA, col.ticks = FIG_COL$grid)
  for (s in states) {
    ys <- sapply(models, function(md) ypos[[paste(s, md)]])
    graphics::mtext(state_lab[[s]], side = 2, at = mean(ys), line = 0.5, col = FIG_COL$ink, cex = 0.9, adj = 1)
    for (k in seq_len(nm)) {
      r <- hr[hr$state == s & hr$model == models[k], ]
      if (!nrow(r)) next
      yy <- ypos[[paste(s, models[k])]]
      graphics::segments(pmax(r$lcl, xl[1]), yy, pmin(r$ucl, xl[2]), yy, col = cols[k], lwd = 2.5)
      graphics::points(r$hr, yy, pch = 21, bg = cols[k], col = FIG_COL$surface, cex = 1.6, lwd = 1.5)
    }
  }
  graphics::title(main = paste0("Mortality by baseline state: ", est$cohort$cohort_name), col.main = FIG_COL$ink,
                  font.main = 1, cex.main = 1.05, adj = 0, line = 2)
  if (nm > 1) graphics::legend("topright", legend = labels, col = cols, pch = 19, lwd = 2.5, bty = "n",
                               text.col = FIG_COL$ink2, cex = 0.8, inset = c(0, -0.02), xpd = TRUE)
  invisible(file)
}


# ---- Figure 1: what happened to people by the next follow-up ------------------
# Observed counts from Table 2 (first interval from baseline), as % of each
# baseline state. Each follow-up state is its own segment, as observed (so
# people who improved show as such; the models carry the worst state forward).
# Severe states are combined, at baseline and follow-up, if msm_merge_severe was used.
fig_followup <- function(outdir, est, file) {
  f <- file.path(outdir, "table2_transitions.csv")
  if (!file.exists(f)) return(invisible(NULL))
  t2 <- utils::read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
  t2 <- t2[grepl("^0-", t2$interval), ]
  num <- c("cataract_free", "mild", "un_618_660", "un_660_360", "un_lt360", "operated", "died", "alive_not_reexamined", "vital_unknown")
  t2[num] <- lapply(t2[num], function(x) ifelse(is.na(x), 0, x))
  t2 <- stats::aggregate(t2[num], list(from_state = t2$from_state), sum)
  merged <- isTRUE(est$settings$msm_merge_severe)
  if (merged) {
    sev <- t2$from_state %in% c("un_660_360", "un_lt360")
    if (any(sev)) t2 <- rbind(t2[!sev, ], cbind(from_state = "un_lt660", as.data.frame(t(colSums(t2[sev, num])))))
  }
  sev_cats <- if (merged) list("Unmet need <6/60" = c("un_660_360", "un_lt360"))
              else list("Unmet need <6/60–3/60" = "un_660_360", "Unmet need <3/60" = "un_lt360")
  cats <- c(list("Cataract-free" = "cataract_free", "Mild cataract" = "mild", "Unmet need <6/18–6/60" = "un_618_660"),
            sev_cats,
            list("Operated" = "operated", "Died" = "died", "Alive, not examined" = "alive_not_reexamined",
                 "Vital status unknown" = "vital_unknown"))
  # blues = no unmet need; oranges (light to dark) = unmet need by severity
  sev_cols <- if (merged) "#a8380f" else c("#c94a1c", "#7a2608")
  cols <- c("#a9cdf5", "#2a78d6", "#f2a27a", sev_cols, "#1baf7a", "#eda100", "#e87ba4", "#008300")
  txt_cols <- ifelse(cols %in% c("#a9cdf5", "#f2a27a"), FIG_COL$ink, "white")
  M <- sapply(cats, function(cc) rowSums(t2[, cc, drop = FALSE]))
  if (is.null(dim(M))) M <- matrix(M, nrow = 1, dimnames = list(NULL, names(cats)))
  rownames(M) <- t2$from_state
  ord <- intersect(c("cataract_free", "mild", "un_618_660", "un_660_360", "un_lt360", "un_lt660"), rownames(M))
  M <- M[ord, , drop = FALSE]
  n <- rowSums(M); P <- 100 * M / n
  lab <- c(cataract_free = "Cataract-free", mild = "Mild cataract", un_618_660 = "Unmet need <6/18–6/60",
           un_660_360 = "Unmet need <6/60–3/60", un_lt360 = "Unmet need <3/60", un_lt660 = "Unmet need <6/60")
  grDevices::png(file, width = 2000, height = 520 + 210 * nrow(P), res = 220, bg = FIG_COL$surface)
  on.exit(grDevices::dev.off())
  op <- graphics::par(mar = c(8, 12, 3.5, 5), col.axis = FIG_COL$ink2, fg = FIG_COL$ink2, las = 1, xpd = NA)
  on.exit(graphics::par(op), add = TRUE)
  yy <- rev(seq_len(nrow(P)))
  graphics::plot(NA, xlim = c(0, 100), ylim = c(0.4, nrow(P) + 0.6), axes = FALSE, xlab = "", ylab = "")
  graphics::axis(1, at = seq(0, 100, 20), labels = paste0(seq(0, 100, 20), "%"), col = NA, col.ticks = FIG_COL$grid)
  for (i in seq_len(nrow(P))) {
    left <- 0
    for (k in seq_len(ncol(P))) {
      w <- P[i, k]
      if (w <= 0) next
      graphics::rect(left, yy[i] - 0.32, left + w, yy[i] + 0.32, col = cols[k], border = FIG_COL$surface, lwd = 2)
      if (w >= 6) graphics::text(left + w / 2, yy[i], paste0(round(w), "%"), col = txt_cols[k], cex = 0.7)
      left <- left + w
    }
    graphics::text(-2, yy[i], lab[[rownames(P)[i]]], adj = 1, col = FIG_COL$ink, cex = 0.85)
    graphics::text(102, yy[i], paste0("n=", n[i]), adj = 0, col = FIG_COL$ink2, cex = 0.75)
  }
  graphics::title(main = paste0("What happened by the next follow-up, by baseline state: ", est$cohort$cohort_name),
                  col.main = FIG_COL$ink, font.main = 1, cex.main = 0.95, adj = 0, line = 1.5)
  graphics::legend(x = 50, y = graphics::grconvertY(0.06, "ndc", "user"), xjust = 0.5, yjust = 0,
                   legend = names(cats), fill = cols, border = NA, bty = "n",
                   ncol = 3, text.col = FIG_COL$ink2, cex = 0.8)
  graphics::text(graphics::grconvertX(0.02, "ndc", "user"), graphics::grconvertY(0.015, "ndc", "user"), adj = c(0, 0),
                 "Follow-up states as observed. Observed regression (e.g. unmet need to mild) is not allowed in the models.",
                 col = FIG_COL$ink2, cex = 0.7)
  invisible(file)
}

# ---- Figure 2: annual probabilities at the prediction ages (eCSC inputs) -------
# From the main multi-state model: annual probability 1 - exp(-q) for each
# incidence/progression intensity q, with 95% CI, at ages 55, 65, 75 and 85.
fig_annual_probs <- function(outdir, est, file) {
  f <- file.path(outdir, "msm_predictions_Q_P1.csv")
  if (!file.exists(f)) return(invisible(NULL))
  pr <- utils::read.csv(f, stringsAsFactors = FALSE)
  pr <- pr[pr$model == "msm_main", ]
  if (!nrow(pr)) return(invisible(NULL))
  merged <- isTRUE(est$msm$main$spec$merge_34)
  items <- list(
    list(lab = "Incidence:\ncataract-free to unmet need", tr = "1-2", mild = 0, col = FIG_COL$series1),
    list(lab = "Incidence:\nmild cataract to unmet need", tr = "1-2", mild = 1, col = FIG_COL$series2),
    list(lab = if (merged) "Progression:\n<6/18–6/60 to <6/60" else "Progression:\n<6/18–6/60 to <6/60–3/60",
         tr = "2-3", mild = 0, col = FIG_COL$series3))
  if (!merged) items[[4]] <- list(lab = "Progression:\n<6/60–3/60 to <3/60", tr = "3-4", mild = 0, col = "#6250d6")
  ages <- sort(unique(pr$age))
  toP <- function(q) 1 - exp(-q)
  get <- function(it) { d <- pr[pr$transition == it$tr & pr$mild == it$mild, ]; d[order(d$age), ] }
  allu <- unlist(lapply(items, function(it) toP(get(it)$q_ucl)))
  grDevices::png(file, width = 2000, height = 1300, res = 220, bg = FIG_COL$surface)
  on.exit(grDevices::dev.off())
  op <- graphics::par(mfrow = c(1, length(items)), mar = c(4.5, 4.2, 4.5, 0.8), oma = c(1.5, 0, 2.2, 0),
                      col.axis = FIG_COL$ink2, col.lab = FIG_COL$ink2, fg = FIG_COL$ink2, las = 1)
  on.exit(graphics::par(op), add = TRUE)
  for (it in items) {
    d <- get(it)
    if (!nrow(d)) { graphics::plot.new(); next }
    p <- toP(d$q); lo <- toP(d$q_lcl); hi <- toP(d$q_ucl)
    ymax <- max(c(hi[is.finite(hi)], p), na.rm = TRUE) * 1.12
    graphics::plot(NA, xlim = range(ages) + c(-5, 5), ylim = c(0, ymax), axes = FALSE, xlab = "Age", ylab = "")
    graphics::abline(h = pretty(c(0, ymax)), col = FIG_COL$grid)
    graphics::axis(1, at = ages, col = NA, col.ticks = FIG_COL$grid)
    graphics::axis(2, at = pretty(c(0, ymax)), labels = paste0(100 * pretty(c(0, ymax)), "%"), col = NA, col.ticks = FIG_COL$grid)
    ok <- is.finite(lo) & is.finite(hi)
    graphics::segments(d$age[ok], lo[ok], d$age[ok], pmin(hi[ok], ymax), col = it$col, lwd = 2.5)
    graphics::points(d$age, p, pch = 21, bg = it$col, col = FIG_COL$surface, cex = 1.7, lwd = 1.5)
    graphics::text(d$age, p, sprintf("%.1f%%", 100 * p), pos = 4, offset = 0.6, cex = 0.7, col = FIG_COL$ink2)
    graphics::title(main = it$lab, col.main = FIG_COL$ink, font.main = 1, cex.main = 0.9, line = 1)
  }
  graphics::mtext(paste0("Annual probability of incidence and progression (multi-state model): ", est$cohort$cohort_name),
                  outer = TRUE, line = 0.6, col = FIG_COL$ink, cex = 0.95, adj = 0.02)
  graphics::mtext("Dots: annual probability; lines: 95% CI. These are the inputs to the eCSC model.",
                  side = 1, outer = TRUE, line = 0.3, col = FIG_COL$ink2, cex = 0.7, adj = 0.02)
  invisible(file)
}

# ---- run all figures; never let a figure stop the analysis ----------------------
make_figures <- function(outdir, est = NULL) {
  if (is.null(est)) est <- readRDS(file.path(outdir, "model_estimates.rds"))
  for (fn in list(
    function() fig_followup(outdir, est, file.path(outdir, "fig1_followup_outcomes.png")),
    function() fig_annual_probs(outdir, est, file.path(outdir, "fig2_annual_probabilities.png")),
    function() fig_mortality(outdir, est, file.path(outdir, "fig3_mortality_hazard_ratios.png")),
    function() fig_transition_rates(est, file.path(outdir, "fig4_model_check_rates_by_age.png")))) {
    tryCatch(fn(), error = function(e) {
      try(grDevices::dev.off(), silent = TRUE)
      message("Figure skipped: ", conditionMessage(e))
    })
  }
  invisible(NULL)
}
