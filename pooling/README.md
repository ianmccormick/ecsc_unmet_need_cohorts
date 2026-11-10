# LSHTM: pooling cohort returns

This folder is for LSHTM only. It isn't part of the pack sent to cohorts (see
`tools/make_cohort_bundle.R`).

## Steps

1. Put each cohort's return in `pooling/returns/`. Each return is one of:
   - the results `.zip`, or the unzipped results folder, from `run_all.R`
     (Route 2, or Route 1 after LSHTM has run the code on the shared data)
   - a completed Excel template, `.xlsx` (Route 3)
2. Optionally, add `pooling/regions.csv` with the columns `cohort_id,region`.
   This sets each cohort's region and overrides what the cohort reported.
3. Run `source("pooling/run_pooling.R")` from the project folder. Results are
   written to `pooling/results/`.

For **Route 1** cohorts, write a config for their data and run
`options(ecsc.config = "path/to/config.R"); source("run_all.R")`. Then treat the
output like any Route 2 return.

## What it does

| Output | Method |
|---|---|
| `msm_pooled_parameters.csv` | Random-effects meta-analysis of msm log-intensities and covariate effects (Routes 1 and 2). Multivariate REML (`metafor::rma.mv`, `struct = "DIAG"`) keeps the within-cohort covariance; it falls back to univariate REML |
| `table4_annual_transition_probabilities.csv` | Pooled Q (unmet-need part only, without surgery or death) → P(1) = expm(Q) at ages 55/65/75/85, with Monte Carlo 95% CIs |
| `msm_death_intensity_ratios_by_state.csv` | Pooled ratio of death intensities for each unmet-need state vs no unmet need, from the pooled log-intensities. This is also the msm column of Table 6 |
| `msm_death_intensity_ratios_sens_shared_death.csv` | The same ratio from the shared-death model (one value for all unmet-need states) |
| `glm_pooled_annual_rates.csv` | Binomial regression. Two-stage: per-cohort coefficients pooled (Routes 1 and 2). One-stage: `lme4::glmer` cloglog with a random cohort intercept, fitted to the aggregate counts from **all** cohorts (age = midpoint of age group) |
| `compare_msm_vs_regression.csv` | msm and regression annual probabilities side by side (plan section 4.5) |
| `mortality_cohort_log_hr.csv`, `table6_mortality_hazard_ratios.csv` | Per-cohort log HRs pooled by random-effects meta-analysis. Code cohorts use Cox (or cloglog if there are no death dates). Template cohorts use quasi-Poisson on deaths with a log person-years offset, or cloglog on vital status if there are no person-years. Both are adjusted for age group and sex |
| `mortality_cohort_log_hr_dates_vs_vital_status.csv`, `table6_mortality_hazard_ratios_sens_vital_status_only.csv` | Sensitivity: in cohorts with individual data and dates of death, Cox HRs compared with cloglog HRs on vital status only, pooled over the same cohorts. This shows the effect of ignoring dates of death |
| `mortality_cohort_log_hr_same_method.csv`, `table6_mortality_hazard_ratios_sens_same_method.csv` | Sensitivity: every cohort analysed with the same method, binomial cloglog on vital status from the aggregate mortality table, adjusted for age group and sex. It is the only method every cohort can support. For code cohorts, comparing with `mortality_cohort_log_hr.csv` shows how much the method matters |
| `mortality_state_x_age_interaction.csv`, `mortality_hazard_ratios_by_age_sens.csv` | Effect modification by age: pooled state × age interaction terms (ratio of HRs per 10 years, with p-value) and age-specific HRs at 55–85. Code cohorts use their individual-level interaction model; template cohorts use the aggregate model with age-group midpoints |
| `msm_death_intensity_ratios_by_age_sens.csv` | The same for the multi-state model: death ratios at 55–85 from the model with a separate age effect on unmet-need death |
| `*_<region>.csv` | The same analyses by region, where a region has ≥ 3 cohorts |
| `compare_main_vs_hmm_same_cohorts.csv` | Table 4 probabilities from the main model and the hidden Markov model, pooled over the same cohorts (those where the HMM could be estimated), with the number of cohorts used out of the total |
| `msm_pooled_parameters_sens_*.csv` | Pooled msm sensitivity models, including the hidden Markov model. The age-spline model is reported per cohort only |
| `cohort_overview.csv`, `table1_all_cohorts.csv` | What was received from each cohort |

## Limitations to note in the write-up

- Template cohorts' mortality models can't adjust standard errors for
  clustering. Quasi-likelihood absorbs some overdispersion.
- Tables are unsuppressed by default. If a provider asks to suppress small
  cells, the one-stage model drops rows with blanked counts. That biases rates
  downwards, because the blanked rows are the ones with few events, so discuss
  alternatives with that provider.
- Spline-age regressions are reported per cohort only, because their
  coefficients aren't on a common basis.

## Testing

`source("tools/test_pooling.R")` simulates four cohorts with different rates
and follow-up schedules. Three take Route 2 and one takes Route 3 (template).
It runs the full pipeline into `test_run/`.

## Figures for a single cohort

`source("R/06_figures.R"); make_figures("pooling/returns/<cohort folder>")`
redraws a returned cohort's figures from its `model_estimates.rds` and tables.

## Building the files for cohorts

- `source("tools/make_excel_template.R")` rebuilds the Excel template from the
  same definitions the code uses.
- `source("tools/make_cohort_bundle.R")` zips the pack for cohorts.
