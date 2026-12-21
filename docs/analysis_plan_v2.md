# Analysis Plan v2: hands-task GLM rerun

**Written:** 2026-10-22 21:21 EDT (America/New_York)
**Status:** Pre-specification. Written before any v2 output was computed:
no new GLM, PSC value, KSS statistic or Bayes factor existed when it was written. Not to be changed after
this point.

**Context:** reanalysis of the hands-task results reported on 2026-10-05
(`phase5_results_confirmatory.txt`, `exploratory_results.txt`). It corrects
the issues documented in `PIPELINE.md` (discrepancy D1: the first-level models
contained no motion regressors) and changes the ROI outcome units from raw
COPE to percent signal change.

---

1. **Primary sample:** the same 68 subjects included in
   `phase4_subject_table.csv`.

2. **Fix 1:** add the 6 mcflirt motion parameters (`hands_mcf.par`) as
   confound regressors in every first-level model.

3. **Fix 2: intensity normalization.** Apply FEAT-style grand-mean scaling to
   10000 within a brain mask before high-pass filtering, and extract ROI values
   as percent signal change using the Mumford method:
   PSC = 100 × mean(cope1 in ROI) × (peak-to-peak height of the Pain EV in
   design.mat) / mean(temporal-mean functional image in ROI).

4. **Everything else identical** to the original pipeline in `PIPELINE.md`:
   same motion correction, same BBR registration and MNI transforms, same 5 mm
   smoothing, same 100 s high-pass, same EVs (Pain, NoPain, Rating), same
   contrast Pain > No_Pain, same ROI masks, same FD > 0.5 mm exclusion rule,
   no distortion correction.

5. **Primary analyses, unchanged from before:** H1, H2, anterior insula and
   aMCC follow-ups, E1–E4, Benjamini-Hochberg FDR across E1–E4. Classical OLS
   standard errors as before.

6. **New pre-specified checks:**
   a. **Validation check:** one-sample t-test of Pain > No_Pain PSC against 0,
      in anterior insula, aMCC and combined ROI, separately for rested and
      deprived sessions.
   b. **Manipulation check:** mean `KSS_rating` per session from
      `sub-*/ses-*/func/*_task-sleepiness_events.tsv`; paired t-test deprived
      vs rested across the 68.
   c. **Bayes factors (BF01):** JZS Bayes factor with default Cauchy prior
      r = 0.707 for E1 (one-sample), computed with scipy numerical integration
      (Rouder et al. 2009, no new packages); BIC-approximation BF01 for the H1
      interaction term and the E2 age term.

7. **Sensitivity analyses:**
   a. HC3 standard errors.
   b. Excluding sub-9040, sub-9061, sub-9077 (reported sleeping during HANDS).
   c. Adding the 9 subjects excluded only for missing fieldmaps (sub-9017,
      9018, 9056, 9059, 9065, 9070, 9074, 9096, 9100), processed with the same
      uncorrected pipeline and the same QC rules.
   d. A side-by-side table of original (as-run) vs v2 results.

H2 and E3 use behavioral ratings and are not affected by the GLM changes;
recompute them anyway for completeness.

---

## Addendum A (before any computation)

**Written:** 2026-10-22 21:50 EDT. Approved by the author before any v2 output
was computed. The text above is unchanged.

**A1. Manipulation check (6b).** Complete pairs only: n = 66. sub-9025 (both
sessions) and sub-9029 (ses-1) have no in-scanner sleepiness run. Only the
in-scanner `KSS_rating` values from `*_task-sleepiness_events.tsv` are used
(the mean of the 4 ratings per session), not the `KSS_brief` logs in
`sourcedata/PresentationLogFiles/`.

**A2. Implementation details.**
- FEAT-style scaling: multiply the whole 4D file by 10000 / median in-mask
  intensity of the whole 4D file (as in `~/fsl/tcl/featlib.tcl` lines
  5384–5419: `fslstats -k mask -p 50`, scaling = 10000 / median).
- Mask: `$FSLDIR/data/standard/MNI152_T1_2mm_brain_mask.nii.gz`.
- Order: smooth, then scale, then high-pass (temporal mean added back after
  `bptf`, as in the original `run_phase2_glm.sh`).
- PSC denominator: temporal mean of the scaled data before filtering.
- Combined-ROI PSC: computed over the union mask (anterior insula ∪ aMCC),
  not as an average of the two ROI values.
- Stage 1 will confirm whether `feat_model` high-pass filters the motion
  confound columns, and report how.

**A3. Terminology.** The hypotheses were pre-specified in
`RESEARCH_METHODOLOGY.md`, not pre-registered: there is no timestamped registry
entry. The word "pre-registered" is not used anywhere in v2 outputs.

**A4. Analysis hierarchy.**
- **Confirmatory analysis:** v2 with motion confound EVs, with ROI values in
  the original (unscaled) cope units, recovered by undoing each session's
  single scaling factor. This is the analysis that matches the pre-specified
  plan in `RESEARCH_METHODOLOGY.md`; the 2026-10-05 run omitted the
  pre-specified motion EVs.
- **Secondary analysis:** the same models with ROI values in percent signal
  change. Post hoc correction, decided after the 2026-10-05 H1 result was
  known.
- **2026-10-05 as-run results:** reported for transparency in the
  side-by-side table (sensitivity d), labeled as deviating from the
  pre-specified plan (no motion EVs).
- All primary analyses, checks, Bayes factors and sensitivity analyses are run
  on both the confirmatory and the secondary versions, and presented in that
  order.

**A5. Sleep during HANDS among add-back subjects.** sub-9056, an add-back
subject in sensitivity (c), also reported sleeping during HANDS
(`FellAsleepSession2` = "Nodded off in HANDS", `participants.tsv`).
Sensitivity analyses (b) and (c) stay separate and are not combined.

**A6. Reuse of existing MNI 4D data.** In Stage 1, the regenerated MNI 4D data
for sub-9048 ses-1 are compared with the existing
`~/preproc-final/sub-9048/ses-1/func_mni_smooth.nii.gz`, and the maximum
absolute voxel difference is reported. If the two are identical within
floating-point tolerance, the batch may read the existing `func_mni_smooth`
files as inputs (read-only) instead of regenerating them.

---

## Addendum B (manipulation check 6b: source of the KSS ratings)

**Written:** 2026-10-25 16:05 EDT, after the Stage 3 results (`RESULTS_v2.md`,
2026-10-24 20:04) and **before any sourcedata KSS statistic was computed**.
The author approved this change on 2026-10-25, subject to the conditions this
addendum records. The text above, including A1, is unchanged. This is a
**deviation from the original plan** (6b and A1 name the in-scanner
`KSS_rating` column only). Results that follow from it are labeled as a
deviation per Addendum B.

**B1. Why the in-scanner `KSS_rating` data could not be used.**
- Every `sub-*/ses-*/func/*_task-sleepiness_events.tsv` that has ratings (160
  files) has the same `KSS_rating` sequence, 5, 6, 7, 7. Two files have no
  ratings (sub-9065 ses-2, sub-9066 ses-1). In the same files, the onsets and
  `response_time` values differ between sessions and subjects. For example,
  sub-9048 ses-1 and ses-2 both have 5, 6, 7, 7, with response times 11.151,
  4.666, 7.363, 8.158 s vs 14.602, 6.568, 6.379, 6.944 s. The timing columns
  vary but the rating column does not, so the column appears to be a
  placeholder in the BIDS release. Neither the `README` nor
  `task-sleepiness_bold.json` documents it.
- Consequence in `RESULTS_v2.md` (run 2026-10-24 20:04): with n = 66 pairs,
  every deprived − rested difference is exactly 0 (both means 6.25). t, p and d
  are undefined, and the 6b row is reported as "not computable".

**B2. Replacement source.**
- **Files:** `sourcedata/PresentationLogFiles/<id>_<s>_<date>_Presentationlogfiles/KSS.txt`,
  one per subject-session. Not the `KSS_brief0–5` files: each holds a single
  rating taken at another point in the session, outside the in-scanner
  sleepiness run.
- **Why `KSS.txt` is the in-scanner run** (structure-only audit,
  `scripts/kss_source_audit.py`, output `kss_source_audit.csv`):
  - It sits in the same folder as `Sleepiness_sce.log`, the Presentation log of
    the sleepiness run, and has 4 ratings, one per 120 s fixation block.
  - Response times rebuilt from `Sleepiness_sce.log` (the first confirm
    response, code 2, after each 120 s fixation ends) reproduce the BIDS
    `response_time` values within 0.5 ms, with equal counts, in 160/160
    sessions where both exist. So the BIDS events were generated from these
    logs, and each folder holds that session's run.
  - The folder name's session number (`<s>` = 1 or 2) maps to BIDS `ses-<s>`.
    The folder date matches the BIDS sleepiness `acq_time` date in 161/161
    folders where both exist. There are no duplicate folders.
  - `KSS.txt` has 4 ratings in 163 of 167 folders. Across them there are 74
    distinct sequences, range 2–9, which is the 1–9 KSS scale. So these values
    are not placeholders.
- **Ratings used per session:** all 4 integer ratings in `KSS.txt`. A session
  counts as missing unless its `KSS.txt` has exactly 4 ratings.
- **Averaging:** the arithmetic mean of the 4 ratings, as A1 specified for the
  in-scanner column. The mean does not depend on the order of the lines in
  `KSS.txt`. The log's button codes do not encode the rating value, so the line
  order cannot be checked independently, and it does not need to be.
- **Rested vs deprived:** by `Sl_cond` from `participants.tsv`, exactly as in
  every other v2 analysis (`subject_row` in `run_analyses_v2.py`). Sl_cond = 1
  means ses-1 is deprived and ses-2 is rested. Sl_cond = 2 means the reverse.
- **Sample and test:** the 68 included subjects, complete pairs only. The
  structure audit shows 66 with a valid `KSS.txt` in both sessions; sub-9025 and
  sub-9029 have none. Paired t-test (deprived − rested), two-sided, α = .05.
  Report n, both means, mean difference with 95% CI, t, df, p, and Cohen's d
  (mean difference / SD of the differences). No FDR correction and no Bayes
  factor, as for 6b in the original plan.

**B3. What had been seen when this addendum was written.** No sourcedata KSS
value had been summarized by session, by sleep condition or by subject group,
and `Sl_cond` had not been read for this purpose. What had been seen:
- one session's `KSS.txt` (sub-9095 ses-1: 4, 4, 4, 5);
- the pooled counts and range above (74 distinct sequences, range 2–9);
- the structure checks in B2.

This deviation was made before the sourcedata result was seen.
