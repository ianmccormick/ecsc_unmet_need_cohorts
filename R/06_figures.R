# =============================================================================
# 06_figures.R — figures that help explain each cohort's results
# Base R graphics only (no extra packages). Built from the saved estimates
# (model_estimates.rds) and output tables, so LSHTM can also run them on any
# cohort's returned results:  make_figures("outputs/<cohort_id>")
#
#   fig1_transition_rates_by_age.png  annual rate of each transition by age,
#                                     multi-state model vs binomial regression
#   fig2_mortality_hazard_ratios.png  hazard ratios by baseline state, main
#                                     analysis and sensitivity analyses
# =============================================================================

FIG_COL <- list(series1 = "#2a78d6", series2 = "#eb6834", series3 = "#1baf7a",
                ink = "#0b0b0b", ink2 = "#52514e", grid = "#e4e3df", surface = "#fcfcfb")
fig_band <- function(hex, alpha = 0.18) grDevices::adjustcolor(hex, alpha.f = alpha)

# ---- Figure 1: annual transition rates by age --------------------------------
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
  graphics::mtext(paste0("Annual transition rates by age: ", est$cohort$cohort_name), outer = TRUE, line = 0.8,
                  col = FIG_COL$ink, cex = 1.15, adj = 0.02)
  graphics::par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  graphics::plot(0, 0, type = "n", axes = FALSE, xlab = "", ylab = "")
  graphics::legend("bottom", legend = c("Multi-state model", "Binomial regression (surgery excluded)"),
                   col = c(FIG_COL$series1, FIG_COL$series2), lwd = 2.5, lty = c(1, 2), bty = "n", horiz = TRUE,
                   text.col = FIG_COL$ink2, cex = 0.95, inset = c(0, 0.005))
  invisible(file)
}

# ---- Figure 2: mortality hazard ratios -----------------------------------------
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

# ---- run all figures; never let a figure stop the analysis ----------------------
make_figures <- function(outdir, est = NULL) {
  if (is.null(est)) est <- readRDS(file.path(outdir, "model_estimates.rds"))
  for (fn in list(
    function() fig_transition_rates(est, file.path(outdir, "fig1_transition_rates_by_age.png")),
    function() fig_mortality(outdir, est, file.path(outdir, "fig2_mortality_hazard_ratios.png")))) {
    tryCatch(fn(), error = function(e) {
      try(grDevices::dev.off(), silent = TRUE)
      message("Figure skipped: ", conditionMessage(e))
    })
  }
  invisible(NULL)
}
