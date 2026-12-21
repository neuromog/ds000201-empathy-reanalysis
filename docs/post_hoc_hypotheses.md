# EXPLORATORY hypotheses: personal project, separate from the STS analysis

**Written:** 2026-10-25 17:44 EDT, before any of the tests below was computed.
**Status:** exploratory. Not part of `RESEARCH_METHODOLOGY.md` or `results-v2/ANALYSIS_PLAN_v2.md`.
Nothing outside `~/ds000201-full/exploratory-new/` is modified.

## Common definitions
- **Sample:** primary N = 68, the subjects with `status == included` in `phase4_subject_table.csv`.
  N = 77 adds the 9 add-back subjects that passed QC (`results-v2/addback_session_qc.csv`); it is used only where stated.
- **Rested vs deprived session:** from `Sl_cond` in `participants.tsv`. Sl_cond = 1 means ses-1 is deprived; Sl_cond = 2 means ses-2 is deprived.
- **Neural values:** v2 confirmatory ROI values, Pain > No_Pain cope in original unscaled units
  (`cope_unscaled` in `results-v2/v2_roi_values.csv`).
- **Age:** Old = 1, Young = 0 (`AgeGroup`).

## Hypotheses and exact tests

**H-A. Mean framewise displacement (FD) is higher in the deprived than in the rested session.**
- Direction predicted: deprived > rested. Test: two-sided.
- FD: mean FD per session (Power et al. 2012), computed from the mcflirt `hands_mcf.par` file. Rotations (columns 1–3, radians) are converted to mm on a 50 mm sphere; translations are columns 4–6. This is the same function as `~/run_phase4_deltas.py`.
  Files: `~/preproc-final/<sub>/<ses>/hands_mcf.par` for the 68; `~/preproc-v2/<sub>/<ses>/hands_mcf.par` for the add-backs.
- Test: paired t on deprived − rested, N = 68, df = n − 1.
- Report: mean difference (mm) with 95% CI, t, df, p, and Cohen's d_z (mean difference / SD of differences).
- Also reported: the same test at N = 77. This is secondary and is **not** in the Holm family.

**H-B. Test-retest reliability of the Pain > No_Pain response between the rested and deprived sessions.**
- Measure: ICC(3,1) (Shrout & Fleiss 1979; equivalent to McGraw & Wong ICC(C,1)). Two-way mixed, consistency, single measure, k = 2 sessions, N = 68.
- Run separately for the combined ROI, anterior insula and aMCC (3 tests).
- Formula: ICC = (MSR − MSE) / (MSR + (k − 1)·MSE), from the two-way ANOVA without replication.
- 95% CI: the F-distribution method of Shrout & Fleiss (1979).
- Test: F = MSR/MSE with df (n − 1, (n − 1)(k − 1)) = (67, 67), against H0: ICC = 0.
  Direction: ICC > 0, so the test is one-sided (the standard ICC F test).
- Report: ICC (this is the effect size), 95% CI, F, df, p, and whether the CI excludes 0.
- Validation before use: the implementation must reproduce the ICC(3,1) of the Shrout & Fleiss (1979) 6 × 4 example (0.71).

**H-C. Between subjects, the rested-session combined-ROI Pain > No_Pain response correlates positively with the mean unpleasantness rating of Pain trials in the rested session.**
- Direction predicted: positive. Test: two-sided.
- Rating: in the rested session's `task-hands_events.tsv`, the mean of the non-missing `unpleasantness_rating` values on rows with `event_type == Rate` and `condition == Pain`. This is the same function as `~/run_phase4_deltas.py`. Scale 0–100 VAS.
- Test: Pearson r, N = 68. t = r·√(n − 2)/√(1 − r²), df = 66. 95% CI by the Fisher z transformation.
- Report: r (this is the effect size), 95% CI, t, df, p.

**H-D. The rested-session combined-ROI Pain > No_Pain response differs between Old and Young.**
- Direction: none predicted. Test: two-sided.
- Test: Welch t-test, N = 68. Estimate = mean(Old) − mean(Young), with a Welch 95% CI and Welch–Satterthwaite df.
- Report: estimate, CI, t, df, p, and Cohen's d (difference / pooled SD, pooled with each group weighted by its df).

**H-E. Replication of Tamm et al. (2017): sleep condition × age group on trial-level unpleasantness ratings of Pain trials.**
- Direction predicted (Tamm et al.): positive. Sleep restriction raises unpleasantness more in Old than in Young. Test: two-sided.
- Data: every non-missing Pain-trial `unpleasantness_rating` (`event_type == Rate`, `condition == Pain`) from both sessions of the 68 subjects.
- Model: `statsmodels` MixedLM: `rating ~ deprived * Old`, random intercept per subject. Deprived = 1 for the deprived session. No other covariates. REML (the default), default optimizer.
- Test: the `deprived:Old` coefficient, Wald z, two-sided, with a Wald 95% CI. df: not applicable, because this is a large-sample z test.
- Effect size: the coefficient ÷ SD of all included ratings.
- If the model fails to converge (a statsmodels ConvergenceWarning), stop and ask the author. Nothing is changed.

## Multiple comparisons
Holm's method across 7 p-values: H-A (N = 68), H-B × 3 ROIs, H-C, H-D, H-E. Both raw and Holm-corrected p are reported.

## Run rules
- Each test runs once, exactly as written above.
- Every result is reported regardless of outcome.
- No test is added or changed after the results are seen; any change needed is put to the author first.

## What was already known when this was written (transparency)
- **H-A:** motion by sleep condition was examined on 2026-10-05 (`motion_by_condition_qc.txt`). `RESEARCH_METHODOLOGY.md` §8 records the conclusion "Motion does not differ by sleep condition". That file's numbers were not re-read for this project.
- **H-B:** a post hoc ICC(2,1) of 0.26 for the as-run single-session COPE is recorded in `RESEARCH_METHODOLOGY.md` §7c.2. The v2 per-session one-sample results (`RESULTS_v2.md` item 6a) and all Δ-based v2 results are known.
- **H-E:** the subject-level Δ-unpleasantness age test (E3) is known to be null (b = 3.56, p = .483). Tamm et al. used trial-level models, which this test follows.
- **H-C and H-D:** to our knowledge not previously computed. Rested-session values pooled over age (6a) are known.
