# =============================================================================
# simulate_cohort.R — make a fake cohort in the standard format, for testing
# Writes data/simulated_exams.csv and data/simulated_persons.csv, which the
# default 00_config.R reads. Run from the project folder:
#   source("simulate/simulate_cohort.R")
# True annual rates are printed so model estimates can be checked.
# =============================================================================
# Settings can be changed with options(ecsc.sim = list(...)) before sourcing
sim <- modifyList(list(seed = 20261105, n = 4000, waves = c(0, 5, 10), rate_mult = 1, noise = 0.05, dated = 0.8,
                       out = "data/simulation_example/simulated"), getOption("ecsc.sim", list()))
set.seed(sim$seed)
n <- sim$n
waves <- sim$waves                         # years

age <- round(runif(n, 40, 90))
age_c <- (age - 65) / 10
female <- rbinom(n, 1, 0.55)

# 7-state chain: 1 free, 2 mild, 3 un_618_660, 4 un_660_360, 5 un_lt360, 6 operated, 7 died
rates <- function(a) {
  R <- matrix(0, 7, 7)
  g <- sim$rate_mult * exp(0.5 * a)         # age effect on incidence/progression
  m <- exp(0.9 * a)                         # age effect on death
  R[1, 2] <- 0.020 * g; R[1, 3] <- 0.010 * g
  R[2, 3] <- 0.060 * g
  R[3, 4] <- 0.080 * g
  R[4, 5] <- 0.100 * g                       # no regression
  R[1, 6] <- 0.003; R[2, 6] <- 0.010; R[3:5, 6] <- 0.040
  R[c(1, 2, 6), 7] <- 0.015 * m
  R[3, 7] <- 0.015 * m * 1.3; R[4, 7] <- 0.015 * m * 1.6; R[5, 7] <- 0.015 * m * 2.0   # mortality rises with severity
  R
}
cat("True annual intensities at age 65:\n"); print(round(rates(0), 3))

# baseline state depends on age
p0 <- cbind(0.80 - 0.3 * plogis(age_c), 0.08, 0.06 + 0.1 * plogis(age_c), 0.03 + 0.05 * plogis(age_c),
            0.02 + 0.05 * plogis(age_c), 0.04 + 0.05 * plogis(age_c))
s0 <- apply(p0, 1, function(p) sample(1:6, 1, prob = p))

simulate_path <- function(s, a, tmax = max(waves) + 2) {
  R <- rates(a); t <- 0; path <- data.frame(t = 0, s = s)
  while (s != 7) {
    tot <- sum(R[s, ]); if (tot == 0) break
    t <- t + rexp(1, tot); if (t > tmax) break
    s <- sample(1:7, 1, prob = R[s, ]); path <- rbind(path, data.frame(t = t, s = s))
  }
  path
}
state_at <- function(path, t) path$s[max(which(path$t <= t))]

eye_rows <- function(s) {
  # returns right/left pinhole band, lens status, cause
  va <- c(0.3, 0.47, 1.0, 1.3, 1.8)
  if (s == 1) {
    if (runif(1) < 0.85) return(list(c(0.3, 0.3), c("lens_status_normal", "lens_status_normal"),
                                     c("poor_vision_cause_not_examined", "poor_vision_cause_not_examined"), c(FALSE, FALSE)))
    return(list(c(1.0, 0.3), c("lens_status_normal", "lens_status_normal"),
                c("poor_vision_cause_glaucoma", "poor_vision_cause_not_examined"), c(TRUE, FALSE)))
  }
  if (s %in% 2:5) {
    b <- va[s]; worse <- va[min(5, s + sample(0:1, 1))]
    return(list(c(b, worse), c("lens_status_opacity", "lens_status_opacity"),
                c("poor_vision_cause_cataract_untreated", "poor_vision_cause_cataract_untreated"), c(FALSE, FALSE)))
  }
  list(c(sample(c(0.3, 0.47, 1.0), 1, prob = c(.6, .25, .15)), sample(va, 1)),
       c("lens_status_pseudophakia_no_pco", sample(c("lens_status_normal", "lens_status_opacity"), 1)),
       c("poor_vision_cause_not_examined", "poor_vision_cause_cataract_untreated"), c(FALSE, FALSE))
}

exams <- list(); persons <- list()
for (i in seq_len(n)) {
  path <- simulate_path(s0[i], age_c[i])
  died <- any(path$s == 7); dtime <- if (died) path$t[path$s == 7] else NA
  vital_known <- runif(1) > 0.05
  for (w in seq_along(waves)) {
    tw <- waves[w] + if (w > 1) runif(1, -0.5, 0.5) else 0
    if (died && dtime < tw) break
    if (w > 1 && runif(1) < 0.15) next                     # alive, not re-examined
    s <- state_at(path, tw)
    # measurement noise: 5% of follow-up exams with unmet need read one band better
    s_obs <- if (w > 1 && s %in% 3:5 && runif(1) < sim$noise) s - 1 else s
    e <- eye_rows(s_obs)
    cause <- e[[3]]
    if (w > 1 && runif(1) < 0.3) cause <- c(NA, NA)          # cause not attributed: tests the rule
    exams[[length(exams) + 1]] <- data.frame(
      participantId = sprintf("P%05d", i), exam_wave = w - 1, exam_days = round(tw * 365.25),
      exam_status = "exam_status_examined",
      right_distance_acuity_presenting = pmax(e[[1]][1], sample(c(0.3, 0.47, 1.0), 1)),
      left_distance_acuity_presenting  = pmax(e[[1]][2], sample(c(0.3, 0.47, 1.0), 1)),
      right_distance_acuity_pinhole = e[[1]][1], left_distance_acuity_pinhole = e[[1]][2],
      right_distance_acuity_bestcorrected = if (runif(1) < 0.7) e[[1]][1] else NA,
      left_distance_acuity_bestcorrected  = if (runif(1) < 0.7) e[[1]][2] else NA,
      lens_status_right = e[[2]][1], lens_status_left = e[[2]][2],
      poor_vision_cause_right = cause[1], poor_vision_cause_left = cause[2],
      other_pathology_right = e[[4]][1], other_pathology_left = e[[4]][2],
      surgery_type_right = if (s == 6) "surgery_type_iol" else NA, surgery_type_left = NA,
      surgery_cataract_right = s == 6, surgery_cataract_left = FALSE,
      surgery_days_right = if (s == 6 && w > 1 && s0[i] != 6) round(path$t[match(6, path$s)] * 365.25) else NA,
      surgery_days_left = NA, stringsAsFactors = FALSE)
  }
  persons[[i]] <- data.frame(
    participantId = sprintf("P%05d", i), age = age[i], gender = ifelse(female[i] == 1, "female", "male"),
    clusterId = sprintf("C%03d", sample(1:80, 1)), stratumId = sample(c("urban", "rural"), 1),
    weight = round(runif(1, 0.8, 1.2), 3),
    vital_status_known = vital_known, died = if (vital_known) died else NA,
    death_days = if (vital_known && died && runif(1) < sim$dated) round(dtime * 365.25) else NA,
    last_alive_days = if (vital_known && !died) round((max(waves) + 2) * 365.25) else NA)
}
exams <- do.call(rbind, exams); persons <- do.call(rbind, persons)
dir.create(dirname(sim$out), showWarnings = FALSE, recursive = TRUE)
write.csv(exams, paste0(sim$out, "_exams.csv"), row.names = FALSE, na = "")
write.csv(persons, paste0(sim$out, "_persons.csv"), row.names = FALSE, na = "")
cat("Wrote", nrow(persons), "persons and", nrow(exams), "exam rows to", dirname(sim$out), "\n")
