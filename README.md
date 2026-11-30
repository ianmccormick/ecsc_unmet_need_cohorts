# Unmet need for cataract surgery: incidence, progression and mortality

**Guide for participating cohorts.** eCSC modelling group, LSHTM.

This pack accompanies the analysis plan *Incidence and progression of unmet need for cataract surgery and the association of unmet need with mortality* (October 2026). It explains the three ways a cohort can take part, and has the code and template for each.

## Start here: which route is right for your cohort?

``` mermaid
flowchart TD
    A["Can you share de-identified individual-level data with LSHTM?"] -->|Yes| R1["<b>Route 1: share individual data</b><br/>Send data in the standard format<br/>(data_dictionary.csv)"]
    A -->|No| B["Can someone run R (4.1 or later) on the data?"]
    B -->|Yes| R2["<b>Route 2: run the code</b><br/>Edit 00_config.R, run run_all.R,<br/>send the results zip"]
    B -->|No| C["Can someone make cross-tabulations<br/>(Stata, SPSS, SAS, Excel)?"]
    C -->|Yes| R3["<b>Route 3: fill in the template</b><br/>template/ecsc_unmet_need_aggregate_template.xlsx"]
    C -->|No| D["Contact LSHTM to discuss"]
```

The same tree in plain text:

1.  **Can you share de-identified individual-level data with LSHTM?**
    - Yes → **Route 1.** This is the preferred route.
    - No → go to 2.
2.  **Can someone run R (version 4.1 or later) on the data?**
    - Yes → **Route 2.** This is the next best route. Your data stay with you, but the models are fitted locally, so your cohort contributes to every analysis.
    - No → go to 3.
3.  **Can someone produce cross-tabulations in Stata, SPSS, SAS or Excel?**
    - Yes → **Route 3.** Your cohort contributes to the aggregate-data analyses.
    - No → contact LSHTM.

What each route gives the analysis:

|   | Route 1: individual data | Route 2: run the code | Route 3: template |
|------------------|------------------|------------------|------------------|
| Data leaving your institution | De-identified records | Tables and model estimates only | Tables only |
| Multi-state model (msm), continuous age and exact follow-up | ✓ | ✓ | – |
| Binomial regression, pooled | ✓ | ✓ | ✓ (one-stage, grouped age) |
| Mortality hazard ratios | Cox / cloglog | Cox / cloglog | Poisson / cloglog on counts |
| Sensitivity analyses | All | All | Few |
| Effort for you | Data preparation | Mapping variables (about a day) | Tabulation (a few days) |

## Decisions within your route

These questions apply to every route. "Map" means a line in section 3 of `00_config.R` (Route 2), a column in your data (Route 1), or how you tabulate (Route 3).

| Question | If yes | If no |
|------------------------|------------------------|------------------------|
| Do you have **lens status or lens grading** for each eye? | Map `lens_status_*`, or derive it from LOCS III grades (config section 6) | Your cohort can't be used. Lens opacity is needed to identify cataract |
| Do you have **pinhole and/or best-corrected VA** for each eye? | Map whichever you have. If you have both, the better of the two is used in each eye | Your cohort can't be used. Presenting VA alone can't separate cataract from refractive error |
| Is the **principal cause of VI** recorded per eye? | Map `poor_vision_cause_*` | Map `other_pathology_*` if you record AMD, glaucoma, DR etc. VI counts as due to cataract if there is a lens opacity and no other pathology |
| Do you have **examination dates** (or days from baseline)? | Map `exam_days` or `date` | Give each wave's typical timing: `exam_days` = median days for that wave |
| Do you have **dates of death**? | Map `death_days` or `death_date`. Cox regression and person-years are used | Give vital status only (`died`, `vital_status_known`). Cloglog regression on vital status is used |
| No dates of death, but do you know **when vital status was checked** (e.g. each cluster's follow-up visit)? | Map `vital_status_days`. Deaths are then placed at that date rather than at the median follow-up time | Deaths without a date are placed at the median date of the last follow-up wave |
| Is **vital status unknown** for some people? | Keep them, with `vital_status_known = FALSE`. They are bounds in a sensitivity analysis | – |
| Do you have **dates of cataract surgery** since baseline? | Map `surgery_days_*` | Leave unmapped. Surgery is placed at the exam that first shows it |
| Do you have **survey design variables** (cluster, stratum, weight)? | Map `clusterId`, `stratumId`, `weight` | Leave unmapped. Standard errors are clustered on the participant |
| Does the run log or `data_checks.csv` say the **multi-state model did not converge** or a severe state has **too few deaths**? | Set `msm_merge_severe = TRUE` (config section 7) and re-run. This combines \<6/60–3/60 and \<3/60 | – |
| Are there **several follow-up waves**? | Nothing to do. Every consecutive pair of waves is used | – |
| Does **follow-up within a wave span more than about 3 years**? | Set `interval_breaks_years` (config section 7) to split the aggregate tables by follow-up length. The data checks warn if this applies | Nothing to do. No split is the default |
| Does your data-sharing agreement **require small-cell suppression**? | Set `disclosure_threshold` and tell LSHTM. Suppression is off by default | – |

## Route 1: share individual data

Prepare two files as described in `data_dictionary.csv`: an `exams` table (one row per participant per examination) and a `persons` table (one row per participant). Use the standard names and codes if you can. If you can't, send your own names with a codebook. Don't include names, addresses or other direct identifiers. Calendar dates may be replaced by days from baseline.

## Route 2: run the code

**You need** R ≥ 4.1 with the packages `msm`, `survival`, `survey` and `rio` (`install.packages(c("msm", "survey", "rio"))`; `rio` reads your data files). A full run takes a few minutes for a cohort of about 4,000 people.

**Get the code** Download it from <https://github.com/ianmccormick/ecsc_unmet_need_cohorts> (green **Code** button → **Download ZIP**) and unzip it.

**Open the project** The pack is an RStudio project. Open it by double-clicking the .Rproj file in the top folder (or in RStudio: File → Open Project…). Keep the folder as it is: don't move scripts out of it or open them on their own. Opening the project sets the working directory to the top folder, so all the paths in the code (data/cleaned/, outputs/) work without changes.

### Steps

1.  **Try it on fake data first** (optional). Run `source("simulate/simulate_cohort.R")` and then `options(ecsc.simulation = TRUE)` and then `source("run_all.R")`. The default config reads the simulated files in `data/simulation_example/`.

2.  **Clean and check your data** in a separate cleaning script, before anything goes into `data/cleaned/`. Check that you have the columns the code needs, that your codes fit the definitions, and how VA is coded.

3.  **Put your cleaned data in `data/cleaned/`.** Add **either two files** (exams and persons, option A) **or one wide file** (option B), and no other data files: the code counts the files in the folder to decide how to read them. If other files must stay there, name yours in section 2 of the config (`exams_file` and `persons_file`, or `wide_file`). Accepted formats: `.csv`, `.tsv`, `.txt`, `.xlsx`, `.xls`, `.dta`, `.sav`, `.rds`.

4.  **Make your own copy of the config and edit it.** Copy it with `file.copy("00_config.R", "config_mycohort.R")`. In section 2, leave `data_dir` as it is unless your files are in another folder, and set `wave_suffixes` if you use one wide file. The sections are:

    - cohort details

    - how to load your data

    - **column mapping**: your column names → standard names

    - **code mapping**: your values → standard codes

    - VA format and date format

    - optional derivations, e.g. lens status from LOCS III grades

    - settings: interval-length categories (only if follow-up is very spread out), and suppression if your agreement requires it

5.  **Do a quick run** to check your mapping: `options(ecsc.config = "config_mycohort.R", ecsc.quick = TRUE)`; `options(ecsc.simulation = FALSE)`; `source("run_all.R")`. Then open `outputs/<cohort_id>/data_checks.csv`. It lists codes that weren't mapped and VA values that couldn't be read. Fix these in your config (or in your cleaning script) and re-run.

6.  **Do the full run:** restart R, then `options(ecsc.config = "config_mycohort.R"); options(ecsc.simulation = FALSE); source("run_all.R")`.

7.  **Review** every file in `outputs/<cohort_id>/` (the folder is emptied at the start of each run), then send `outputs/<cohort_id>_results_<date>.zip` to LSHTM.

### Preparing your data

Most of the work is preparing the data, not running the analysis. Tips from preparing the first cohort's data:

- **Clean the raw data outside this project.** Use a separate folder (or RStudio project) with the raw files and a cleaning script. Never edit the raw files. The cleaning script should write the cleaned file(s) into `data/cleaned/` of this project: these are the only data the code reads.
- **Make your own copy of the config.** Don't edit `00_config.R`, which is the template. Copy it with `file.copy("00_config.R", "config_mycohort.R")`, edit the copy, and run with `options(ecsc.config = "config_mycohort.R")`.
- **Two files, or one wide file.** If you can, write two tables in your cleaning script: an exams file (one row per person per exam) and a persons file (one row per person). This is option A. If your data are wide (one row per person, with baseline and follow-up columns side by side), you can instead put the one wide file in `data/cleaned/` (option B). Option B needs every exam column to end in the same suffix for the same wave (e.g. `va_re_bl`, `va_re_fu1`, `va_re_fu2`); set these in `wave_suffixes`.
- **Check dates carefully.** A typo in a year (e.g. 3013 for 2013) produces an impossible follow-up time and stops the models converging. The code now stops with the participant IDs if any follow-up time is over 50 years.
- **Code follow-up status explicitly:** examined, died, alive but not examined, or vital status unknown. Decide how to code people who **moved** (known alive, or unknown?) and write the decision down.
- **Give the date vital status was checked** (`vital_status_days`) if you have no dates of death, for example each cluster's follow-up visit.
- **Turning lens grading into lens status is a judgement.** Write the threshold you use in `lens_grading_description`. If you're unsure, run a second config copy with a different `cohort_id` and the alternative definition, and compare.
- **Only map variables recorded at every exam.** For example, if the cause of vision loss was only recorded at baseline, leave it unmapped (`NA`), or the two waves will be classified differently. Use it for separate checks instead.
- **Blank text cells are treated as missing,** whatever program wrote the file.
- **Keep a note of every cleaning decision.** You'll need them for the methods.

### Before your data go in `data/cleaned`: checklist

**Columns.** Check against `data_dictionary.csv` that you have, or can derive:

- per person: `participantId`, `age` (at baseline), `gender`, `vital_status_known`, `died`; and if you have them, `death_days` (or `death_date` with `baseline_date`), `vital_status_days`, `clusterId`, `stratumId`, `weight`

- per exam: `participantId`, `exam_wave` (0 = baseline), `exam_days` or `date`, and for each eye: pinhole and/or best-corrected VA, `lens_status_*`; and if you have them, `poor_vision_cause_*`, `other_pathology_*`, `surgery_type_*`, `surgery_cataract_*`, `surgery_days_*`, presenting VA

**Visual acuity: check how 6/18 is coded.** The code bands VA at these cut-offs:

| Snellen (metres) | Snellen (feet) | Decimal | logMAR used here |
|------------------|----------------|---------|------------------|
| 6/12             | 20/40          | 0.5     | 0.30             |
| 6/18             | 20/60          | 0.33    | **0.477**        |
| 6/60             | 20/200         | 0.1     | 1.00             |
| 3/60             | 20/400         | 0.05    | 1.30             |

Some datasets round 6/18 to **logMAR 0.5**. The code allows only a small rounding tolerance (up to about 0.49), so **a value of 0.5 is classed as worse than 6/18**. An eye seeing 6/18 is then counted as unmet need at 6/18 instead of mild cataract, which overestimates unmet need and incidence at 6/18. The same happens with decimal VA if 6/18 is written as 0.3 rather than 0.33.

### Standard data checks

Every cohort runs the same checks, with the same fixed limits, at the end of data cleaning. Re-run them after each fix:

``` r
options(ecsc.config = "config_mycohort.R")
source("qa_checks.R")
```

They also run automatically at the start of every analysis run.

| Area | Checks (limit) |
|------------------------------------|------------------------------------|
| Identifiers | Duplicate person IDs; the same person and wave twice; exams with no person; persons with no baseline exam |
| Age and sex | Age missing, or over 105 years; sex missing or not recognised |
| Follow-up timing | Exam date missing; on or before baseline; under 0.5 or over 15 years after baseline; more than 2 years from its wave's usual date; a later wave dated before an earlier one |
| Vital status | Examined after the date of death; death, last-alive or vital-status date negative or over 30 years; last-alive date before the last exam; deaths with no date at all; vital status unknown |
| Visual acuity | Pinhole/best-corrected VA missing (warning if over 10% of exams); any VA outside logMAR −0.3 to 3.0; pinhole/best-corrected worse than presenting by more than 0.3 logMAR |
| Lens status | Missing (warning if over 10% of exams) |
| States | Operated earlier but not later; unmet need improving without surgery; excluded from analysis (operated before baseline, or not classifiable) |

Results:

- `outputs/<cohort_id>/qa_summary.csv`: every check, its severity and how many people were flagged. **ERROR** means almost certainly wrong: fix it before the analysis. **WARNING** means check it, as it may be genuine. **INFO** is for the record.
- `outputs/<cohort_id>/qa_plots.png`: age, follow-up timing, VA bands by wave and missing data, to look over for anything unusual.
- `outputs/<cohort_id>_qa_local/qa_flagged_ids.csv`: the participant IDs for each flag, so you can find and fix the records. **Keep this file locally.** It is not included in the results zip.

The summary and plots are sent with your results, so LSHTM can see that the same checks were applied to every cohort.

### First-run checklist

1.  **Run the standard data checks** (above) and fix every ERROR.

2.  **Restart R** (Session → Restart R), then:

    ``` r
    options(ecsc.config = "config_mycohort.R")
    options(ecsc.quick = TRUE)       # quick run: skips the sensitivity analyses
    source("run_all.R")
    ```

3.  **Read the log.** What the common messages mean:

    | Message | What to do |
    |------------------------------------|------------------------------------|
    | "values not listed in 00_config.R section 4" | Add those codes to the code lists in section 4 of your config |
    | "Follow-up time over 50 years" or "is negative or over 50 years" | Fix those dates in your cleaning script |
    | "msm did not converge or Hessian not positive definite" | Check for data errors first, especially dates. If the data are right, see the next row |
    | "Sparse unmet-need states" or "fewer than 10 deaths after" | Set `msm_merge_severe = TRUE` in section 7 and re-run |
    | "only have one complete observation" | Harmless: people seen only once |

4.  **Check `table0_flow.csv`.** Are the numbers excluded at each step what you expect?

5.  **Check `table2_transitions.csv`.** Look for impossible values (e.g. a very large `interval_years_max`) and very small groups.

6.  **Check `msm_check_observed_vs_expected.csv`.** Observed and expected numbers should be broadly similar.

7.  **Check `mortality_hazard_ratios.csv`.** A hazard ratio near 0 or in the hundreds usually means a group is too small; consider merging the severe states.

8.  **Do the full run:** restart R, set `options(ecsc.quick = FALSE)` and the config option, then `source("run_all.R")`.

9.  **Review every output file,** then send the zip. If you ran a second config for a definition check, send only the main one, unless LSHTM asks for both.

### Standard names

The code uses a fixed set of standard variable names and codes. `data_dictionary.csv` lists them all, with their meaning and allowed values.

| Table | One row per | Key contents |
|------------------------|------------------------|------------------------|
| `exams` | participant × examination (including baseline) | wave, days from baseline, VA per eye, lens status, cause, surgery |
| `persons` | participant in the baseline sample | age at baseline, sex, cluster/stratum/weight, vital status, death date |

If your data are **wide** (one row per person, with baseline and follow-up columns side by side), put the single file in `data/cleaned/` and set `wave_suffixes` in section 2 of your config (option B). The code stacks the baseline and follow-up columns into one row per exam. In a wide file:

- every exam column, including exam days or date, ends in its wave's suffix (e.g. `va_re_fu1`, `exam_days_fu1`). The wave number comes from the suffix, so no wave column is needed
- person-level columns (ID, age, sex, vital status, death date, design variables) have no suffix
- a person counts as examined at a follow-up wave only if at least one of their exam columns for that wave, other than days or date, has a value

### Outputs

| File | Contents |
|------------------------------------|------------------------------------|
| `table0_flow.csv` | Sample flow and exclusions |
| `table1_cohort.csv` | Plan Table 1 |
| `table2_transitions.csv` | Plan Table 2 (states as observed), for each consecutive pair of waves |
| `aggregate_template_age_sex.csv` | Plan section 8 template: interval × age group × sex × state (interval length is "all" unless you split by it) |
| `mortality_template_age_sex.csv` | Deaths, vital status, operations and person-years by baseline state × age group × sex |
| `incidence_progression_descriptive.csv` | Cumulative incidence and progression proportions (descriptive only) |
| `ltfu_comparison.csv`, `ltfu_age_summary.csv` | Baseline characteristics by follow-up status |
| `implausible_transitions.csv` | Observed improvements without surgery (data-quality check) |
| `table5_mortality_*.csv`, `events_by_state_age_sex.csv` | Plan Table 5, and deaths and operations by state, age and sex |
| `msm_*.csv` | Multi-state model parameters, Q and 1-year P at ages 55/65/75/85, death intensity ratios by state, likelihood-ratio tests, model checks (`msm_check_*`), deaths by last observed state |
| `glm_*.csv` | Binomial regression coefficients, and predicted annual rates and probabilities |
| `mortality_hazard_ratios.csv`, `mortality_hazard_ratios_by_age.csv` | Hazard ratios by baseline state, and age-specific HRs from the state × age interaction model |
| `model_estimates.rds` | All estimates, including variance-covariance matrices, for pooling |
| `fig1_followup_outcomes.png` | What happened to people by the next follow-up, by baseline state (observed) |
| `fig2_annual_probabilities.png` | Annual probabilities of incidence and progression at ages 55–85: the eCSC inputs |
| `fig3_mortality_hazard_ratios.png` | Mortality hazard ratios by baseline state: main analysis and the vital-status bounds |
| `fig4_model_check_rates_by_age.png` | Model check: annual rates by age from the multi-state model and the binomial regression (re-examined survivors) |
| `qa_summary.csv`, `qa_plots.png` | Standard data quality checks: flags by check, and distributions to look over |
| `data_checks.csv`, `run_log.txt`, `session_info.txt` | Checks and run details |

**Small cells.** Tables are not suppressed by default. If your data-sharing agreement requires it, set `disclosure_threshold` in `00_config.R` and tell LSHTM. Counts from 1 to (threshold − 1) are then blanked, plus the next smallest cell in a row where only one was blanked. Blanking loses information from the groups with few events, so please use it only if it is required.

## Route 3: fill in the template

Open `template/ecsc_unmet_need_aggregate_template.xlsx`. The `start_here` sheet repeats the decision tree. The `definitions` sheet gives every rule you need to tabulate. Fill in the yellow cells on these sheets:

- `cohort`: cohort details and methods
- `flow`: numbers at each exclusion step
- `transitions`: counts of the state at the start of each interval by the status at the end of it. There is one row per interval × age group × sex × starting state (and × interval-length category, only if follow-up within a wave spans more than about 3 years). Copy the block of rows for each further interval.
- `mortality`: deaths, vital status, operations and person-years by **baseline** state, age group and sex
- `implausible`: improvements without surgery, as observed

Enter 0 for zero counts; don't leave count cells blank. The state definitions are the same as in the code (below). In particular, **carry each person's worst state forward** before tabulating `transitions` and `mortality`.

## How states are defined (all routes)

For each eye, use the **better of pinhole and best-corrected VA**, banded at 6/12, 6/18, 6/60 and 3/60.

- **Operated eye:** aphakia (not couching) or pseudophakia, or no view of the lens with cataract surgical complications as the cause.
- **Operable eye at threshold T:** a lens opacity, with cataract the cause of VI, and VA worse than T.
- **Unmet need at T (eCSC "z case"):** VA worse than T in both eyes, neither eye operated, and at least one eye operable at T.

| State | Definition |
|------------------------------------|------------------------------------|
| No unmet need: cataract-free | Not unmet need at 6/12. This includes VI from other causes |
| No unmet need: mild | Unmet need at 6/12 but not at 6/18 |
| Unmet need \[\<6/18–6/60\] | Unmet need at 6/18 but not at 6/60 |
| Unmet need \[\<6/60–3/60\] | Unmet need at 6/60 but not at 3/60 |
| Unmet need \[\<3/60\] | Unmet need at 3/60 |
| Operated | Either eye operated (the first eye is enough) |
| Died |  |

- **No regression.** Unmet need for cataract surgery can't resolve without surgery. Within each person the state only moves forward: if an examination looks better than an earlier one, the earlier, worse state is kept. Table 2 and the implausible-transitions check report states as observed.
- **When cause is not recorded**, VI in an eye counts as due to cataract if the lens has an opacity and no other pathology is recorded. A sensitivity analysis counts any lens opacity.
- **Included:** participants examined at baseline, aged 40 or over, with sex known. **Excluded:** anyone with cataract surgery in either eye before baseline.
- **Intervals:** each consecutive pair of examinations a person attended. People last examined before the final wave get one more interval to the next wave, with the outcome died, alive not re-examined, or vital status unknown. The **interval length** category uses the actual gap between exams, or the gap to the next wave's median date for those not re-examined.

## What the code runs (Routes 1 and 2)

**Incidence and progression**

- **Multi-state model** (`msm`):
  - progression between adjacent states only, with no regression
  - surgery from any living state
  - one death intensity shared by "no unmet need" and "operated", and a separate death intensity for each unmet-need state, so mortality can vary by impairment threshold
  - a second model with one death intensity shared by the unmet-need states, used as a fallback and to test, by a likelihood-ratio test, whether mortality differs by threshold
  - age at baseline, per 10 years and centred at 65, with one effect shared by the progression transitions, one by the surgery transitions and one by the death transitions. The surgery age effect stops any age pattern in surgery from being absorbed into the progression rates
  - "mild" as a covariate on incidence
  - sex as a covariate on surgery and death; a second model adds sex on progression, and a likelihood-ratio test checks whether men and women progress at different rates
  - optional: one surgery intensity shared by the unmet-need states (`msm_share_surgery_unmet`)
  - model checks: observed vs expected deaths and states at the next wave by baseline state, and predicted vs observed cumulative incidence
- **Binomial regression** for each transition: cloglog link with offset log(t), so the coefficients are log annual rates. Covariates are age and sex, and the survey design comes from `survey::svyglm`. Surgery is handled two ways: (a) excluded and (b) counted as the event.

**Mortality**

- Cox regression with age as the time scale, if dates of death are available
- Binomial cloglog regression with offset log(t) on vital status
- Both use baseline state as the exposure, with cataract-free as the reference, are adjusted for age and sex, and use cluster-robust standard errors
- The ratio of death intensities from the multi-state model, for each unmet-need state against no unmet need. This uses current state

**Sensitivity analyses**

- The two most severe states merged (\<6/60)
- Aged 50+ only
- Age modelled as a spline
- Inverse-probability weights for loss to follow-up
- Bounds for unknown vital status: all died, or all survived
- Hidden Markov model allowing the observed state to be one band off the true state (misclassification probability `hmm_misclassification`, default 0.05, fixed because it can't be estimated from two waves). This is an alternative to carrying the worst state forward
- Linear-spline age in the multi-state model (knots `msm_spline_knots`, default 60 and 70)
- Effect modification by age: a state × age interaction with age continuous, in the hazard-ratio models and the multi-state model (a separate age effect on unmet-need death). Age-specific ratios are reported at 55, 65, 75 and 85
- Alternative cause attribution (any lens opacity)

## Notes

- msm may warn that some subjects "only have one complete observation". These are people seen only at baseline. The warning is expected.
- If a model fails to converge, the run continues and the failure is written to `run_log.txt`. Please send the log with your results.

## Licence

The code is released under the Apache License 2.0; see [LICENSE](LICENSE). Copyright 2026 London School of Hygiene & Tropical Medicine.
