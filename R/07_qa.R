# =============================================================================
# 07_qa.R — standard data quality checks, the same for every cohort
#
# Run at the end of data cleaning (source("qa_checks.R")), and automatically at
# the start of every analysis run. The limits below are FIXED so that all
# cohorts are checked against the same flags: do not change them per cohort.
#
# Outputs
#   outputs/<cohort>/qa_summary.csv           each check, how many flagged (sent)
#   outputs/<cohort>/qa_plots.png             distributions to eyeball (sent)
#   outputs/<cohort>_qa_local/qa_flagged_ids.csv
#                                             participant IDs per flag: for the
#                                             cohort's own cleaning, NOT sent
# Severity: ERROR = almost certainly wrong, fix before analysis;
#           WARNING = check, may be genuine; INFO = for the record.
# =============================================================================

QA_LIMITS <- list(
  max_age_baseline       = 105,   # years
  min_followup_years     = 0.5,   # follow-up exam sooner than this after baseline
  max_followup_years     = 15,    # follow-up exam later than this after baseline
  wave_outlier_years     = 2,     # exam this far from its wave's median date
  max_vital_status_years = 30,    # death / last alive / vital-status date
  va_logmar_range        = c(-0.3, 3.0),
  va_worse_corrected     = 0.3,   # pinhole/BCVA worse than presenting by more than this (logMAR)
  max_missing_pct        = 10     # % missing in a key variable at examined exams
)

run_qa <- function(h, ad = NULL, outdir, local_dir, cohort_name = "") {
  L <- QA_LIMITS
  ex <- h$exams; pe <- h$persons
  rows <- list(); ids <- list()
  flag <- function(check, severity, who, limit = "") {
    who <- unique(as.character(who[!is.na(who)]))
    rows[[length(rows) + 1]] <<- data.frame(check = check, severity = severity, n_flagged = length(who),
                                            limit = limit, stringsAsFactors = FALSE)
    if (length(who)) ids[[length(ids) + 1]] <<- data.frame(check = check, severity = severity, participantId = who)
  }
  examined <- ex$exam_status %in% "exam_status_examined"
  fu <- ex[ex$exam_wave > 0 & examined, ]
  fu_years <- fu$exam_days / 365.25

  # ---- identifiers and structure ------------------------------------------------
  flag("Person ID duplicated in persons file", "ERROR", pe$participantId[duplicated(pe$participantId)])
  key <- paste(ex$participantId, ex$exam_wave)
  flag("Same person and wave appear twice in exams file", "ERROR", ex$participantId[duplicated(key)])
  flag("Exam rows with no matching person", "ERROR", setdiff(ex$participantId, pe$participantId))
  flag("Persons with no baseline exam", "WARNING", setdiff(pe$participantId, ex$participantId[ex$exam_wave == 0]))

  # ---- age and sex ----------------------------------------------------------------
  flag("Age at baseline missing", "ERROR", pe$participantId[is.na(pe$age)])
  flag("Age at baseline over limit", "WARNING", pe$participantId[!is.na(pe$age) & pe$age > L$max_age_baseline],
       paste0("> ", L$max_age_baseline, " years"))
  flag("Sex missing or not recognised", "ERROR", pe$participantId[is.na(pe$gender)])

  # ---- follow-up timing ----------------------------------------------------------
  flag("Follow-up exam date missing", "ERROR", fu$participantId[is.na(fu$exam_days)])
  flag("Follow-up exam on or before baseline", "ERROR", fu$participantId[!is.na(fu_years) & fu_years <= 0])
  flag("Follow-up exam very soon after baseline", "WARNING",
       fu$participantId[!is.na(fu_years) & fu_years > 0 & fu_years < L$min_followup_years], paste0("< ", L$min_followup_years, " years"))
  flag("Follow-up exam very long after baseline", "ERROR",
       fu$participantId[!is.na(fu_years) & fu_years > L$max_followup_years], paste0("> ", L$max_followup_years, " years"))
  if (nrow(fu)) {
    med <- stats::ave(fu_years, fu$exam_wave, FUN = function(x) stats::median(x, na.rm = TRUE))
    flag("Follow-up exam far from its wave's usual date", "WARNING",
         fu$participantId[!is.na(fu_years) & abs(fu_years - med) > L$wave_outlier_years],
         paste0("> ", L$wave_outlier_years, " years from wave median"))
  }
  ord <- ex[order(ex$participantId, ex$exam_wave), ]
  back <- stats::ave(ord$exam_days, ord$participantId, FUN = function(x) c(FALSE, diff(x) < 0))
  flag("Later wave dated before an earlier wave", "ERROR", ord$participantId[back %in% 1])

  # ---- vital status and death ----------------------------------------------------
  last_exam <- tapply(ex$exam_days[examined], ex$participantId[examined], max, na.rm = TRUE)
  le <- last_exam[pe$participantId]
  dead <- pe$died %in% TRUE
  flag("Vital status unknown", "INFO", pe$participantId[!(pe$vital_status_known %in% TRUE)])
  flag("Died, but examined after the date of death", "ERROR",
       pe$participantId[dead & !is.na(pe$death_days) & !is.na(le) & pe$death_days < le])
  for (v in intersect(c("death_days", "last_alive_days", "vital_status_days"), names(pe))) {
    x <- pe[[v]] / 365.25
    flag(paste0(v, ": negative or over limit"), "ERROR",
         pe$participantId[!is.na(x) & (x < 0 | x > L$max_vital_status_years)], paste0("< 0 or > ", L$max_vital_status_years, " years"))
  }
  if ("last_alive_days" %in% names(pe))
    flag("Known alive, but last-alive date is before the last exam", "WARNING",
         pe$participantId[pe$died %in% FALSE & !is.na(pe$last_alive_days) & !is.na(le) & pe$last_alive_days < le])
  flag("Died, with no date of death or vital-status date", "INFO",
       pe$participantId[dead & is.na(pe$death_days) & is.na(pe$vital_status_days)])

  # ---- visual acuity ----------------------------------------------------------------
  for (eye in c("right", "left")) {
    best <- ex[[paste0(eye, "_va_best_logmar")]]
    flag(paste0("Pinhole/best-corrected VA missing, ", eye, " eye (examined)"),
         if (mean(is.na(best[examined])) * 100 > L$max_missing_pct) "WARNING" else "INFO",
         ex$participantId[examined & is.na(best)])
    for (m in c("presenting", "pinhole", "bestcorrected")) {
      x <- ex[[paste0(eye, "_distance_acuity_", m, "_logmar")]]
      flag(paste0("VA out of range, ", eye, " eye, ", m), "ERROR",
           ex$participantId[!is.na(x) & (x < L$va_logmar_range[1] | x > L$va_logmar_range[2])],
           paste0("logMAR outside ", L$va_logmar_range[1], " to ", L$va_logmar_range[2]))
    }
    pva <- ex[[paste0(eye, "_distance_acuity_presenting_logmar")]]
    flag(paste0("Pinhole/best-corrected VA much worse than presenting, ", eye, " eye"), "WARNING",
         ex$participantId[!is.na(best) & !is.na(pva) & best - pva > L$va_worse_corrected],
         paste0("worse by > ", L$va_worse_corrected, " logMAR"))
    lens <- ex[[paste0("lens_status_", eye)]]
    flag(paste0("Lens status missing, ", eye, " eye (examined)"),
         if (mean(is.na(lens[examined])) * 100 > L$max_missing_pct) "WARNING" else "INFO",
         ex$participantId[examined & is.na(lens)])
  }

  # ---- states (needs the classified data) ---------------------------------------------
  if (!is.null(ad)) {
    e <- ad$exams
    flag("Operated at an earlier exam, not operated later", "WARNING",
         e$participantId[e$operated_cum %in% TRUE & !is.na(e$state_observed) & e$state_observed != "operated"])
    iv <- ad$intervals_observed
    flag("Unmet need improved without surgery (worst state carried forward)", "INFO",
         iv$participantId[iv$implausible %in% TRUE])
    flag("Excluded from analysis (operated before baseline, or baseline state not classifiable)", "INFO",
         h$persons$participantId[!(h$persons$participantId %in% ad$persons$participantId)])
  }

  summary <- do.call(rbind, rows)
  summary <- summary[order(match(summary$severity, c("ERROR", "WARNING", "INFO")), -summary$n_flagged), ]
  utils::write.csv(summary, file.path(outdir, "qa_summary.csv"), row.names = FALSE)
  dir.create(local_dir, showWarnings = FALSE, recursive = TRUE)
  flagged <- if (length(ids)) do.call(rbind, ids) else data.frame(check = character(), severity = character(), participantId = character())
  utils::write.csv(flagged, file.path(local_dir, "qa_flagged_ids.csv"), row.names = FALSE)
  tryCatch(qa_plots(h, file.path(outdir, "qa_plots.png"), cohort_name), error = function(e) {
    try(grDevices::dev.off(), silent = TRUE); message("QA plots skipped: ", conditionMessage(e)) })
  n_err <- sum(summary$n_flagged[summary$severity == "ERROR"] > 0)
  n_warn <- sum(summary$n_flagged[summary$severity == "WARNING"] > 0)
  log_msg("QA: ", n_err, " error check(s) and ", n_warn, " warning check(s) flagged. See qa_summary.csv; participant IDs in ",
          file.path(local_dir, "qa_flagged_ids.csv"), " (keep locally, do not send)")
  invisible(summary)
}

# ---- QA plots: distributions to eyeball -------------------------------------------
qa_plots <- function(h, file, cohort_name = "") {
  ex <- h$exams; pe <- h$persons
  examined <- ex$exam_status %in% "exam_status_examined"
  col <- if (exists("FIG_COL")) FIG_COL else list(series1 = "#2a78d6", series2 = "#eb6834", ink = "#0b0b0b",
                                                  ink2 = "#52514e", grid = "#e4e3df", surface = "#fcfcfb")
  grDevices::png(file, width = 2000, height = 1600, res = 220, bg = col$surface)
  on.exit(grDevices::dev.off())
  op <- graphics::par(mfrow = c(2, 2), mar = c(4.2, 4.2, 3, 1), oma = c(0, 0, 2.2, 0), las = 1,
                      col.axis = col$ink2, col.lab = col$ink2, fg = col$ink2)
  on.exit(graphics::par(op), add = TRUE)
  ttl <- function(t) graphics::title(main = t, col.main = col$ink, font.main = 1, cex.main = 0.95, adj = 0)
  # 1. age at baseline
  graphics::hist(pe$age, breaks = seq(floor(min(pe$age, na.rm = TRUE)), ceiling(max(pe$age, na.rm = TRUE)) + 1, 1),
                 col = col$series1, border = col$surface, main = "", xlab = "Age at baseline (years)", ylab = "People")
  ttl("Age at baseline")
  # 2. follow-up timing
  fy <- ex$exam_days[ex$exam_wave > 0 & examined] / 365.25
  if (length(fy) && any(!is.na(fy))) {
    graphics::hist(fy, breaks = 40, col = col$series1, border = col$surface, main = "",
                   xlab = "Years from baseline to follow-up exam", ylab = "Exams")
  } else graphics::plot.new()
  ttl("Follow-up timing (look for outliers)")
  # 3. best VA band by wave
  band <- c(`0.3` = ">=6/12", `0.47` = "<6/12-6/18", `1` = "<6/18-6/60", `1.3` = "<6/60-3/60", `1.8` = "<3/60")
  vb <- c(ex$right_va_best[examined], ex$left_va_best[examined])
  wv <- rep(ex$exam_wave[examined], 2)
  tb <- table(factor(band[as.character(vb)], band), wv)
  pc <- sweep(tb, 2, pmax(colSums(tb), 1), "/") * 100
  graphics::barplot(pc, beside = TRUE, col = grDevices::colorRampPalette(c("#c6dbf3", "#0d3d7a"))(5), border = col$surface,
                    names.arg = paste("Wave", colnames(pc)), ylab = "% of eyes", legend.text = rownames(pc),
                    args.legend = list(bty = "n", cex = 0.7, x = "topright", text.col = col$ink2))
  ttl("Best VA band in each eye, by wave")
  # 4. missingness of key variables at examined exams, by wave
  vars <- c(right_va_best = "VA right", left_va_best = "VA left", lens_status_right = "Lens right", lens_status_left = "Lens left")
  ms <- sapply(names(vars), function(v) tapply(is.na(ex[[v]][examined]), ex$exam_wave[examined], mean) * 100)
  ms <- matrix(ms, ncol = length(vars), dimnames = list(sort(unique(ex$exam_wave[examined])), vars))
  graphics::barplot(t(ms), beside = TRUE, col = c(col$series1, "#7fb0ea", col$series2, "#f4b393"), border = col$surface,
                    names.arg = paste("Wave", rownames(ms)), ylab = "% missing", ylim = c(0, max(10, max(ms, na.rm = TRUE) * 1.2)),
                    legend.text = vars, args.legend = list(bty = "n", cex = 0.7, x = "topright", text.col = col$ink2))
  graphics::abline(h = QA_LIMITS$max_missing_pct, lty = 2, col = col$ink2)
  ttl("Missing data at examined exams (dashed: 10% limit)")
  graphics::mtext(paste0("Data quality checks: ", cohort_name), outer = TRUE, line = 0.6, col = col$ink, cex = 1.05, adj = 0.02)
}
