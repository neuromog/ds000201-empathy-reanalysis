# EXPLORATORY hypotheses: PVT under sleep deprivation (personal project)

**Written:** 2026-10-25 18:58:15 EDT, before any PVT data was parsed, pooled or split by condition.
**Status:** exploratory personal project, separate from the STS analysis. Nothing outside
`~/ds000201-full/exploratory-pvt/` is modified.

## Disclosures
- **Prior results.** All prior results in this project are known.
  - Null: H1 and H2; E1–E4 (E1 BF01 = 7.09); the v2 sensitivity analyses; the multiverse;
    `exploratory-new` H-A to H-E (none survived Holm); `exploratory-dissociation` H1 to H3.
  - Positive: in-scanner sleepiness (KSS) increased under deprivation (Addendum B: t(65) = 10.25, p < .001).
- **PVT data seen so far.** One RT value (sub-9048 ses-1, trial 1) was accidentally viewed during the 2026-10-25
  read-only check. That check also reported structure only:
  - 171 files, with columns onset, duration, response_time;
  - duration is all n/a;
  - a stray carriage return in every trial line;
  - 41–98 trials per file;
  - 85 of 86 subjects have both sessions (sub-9095 has ses-1 only).

  No other RT value or RT summary had been seen.

## Pre-specification
**Parsing.**
- Read each `sub-*/ses-*/beh/*_task-PVT_events.tsv` as bytes and remove every carriage return (`\r`).
  Split on LF only, giving one row per trial (header + trials, tab-separated).
- Validation: every non-empty line must have exactly 3 fields, and onset must be numeric on every trial row.
  Otherwise stop and ask.
- `response_time` values that are `n/a`, empty or non-numeric count as missing.

**Units.**
- Computed from the median of all non-missing `response_time` values pooled across all 171 files, before any exclusion.
  Conditions are not separated, and subjects and sessions are not identified.
  - Median between 0.1 and 2: seconds.
  - Median between 100 and 2000: milliseconds.
  - Any other value: stop and ask the author.
- The decision is recorded below, with a timestamp, before Step 2.

**Exclusions** (trial level, in this order):
1. Missing RT: removed.
2. False starts, RT < 100 ms: removed.

Counts are reported for each reason, for N = 68 and for N = 85.

**Session mapping.** Sl_cond = 1 means ses-1 is deprived and ses-2 is rested. Sl_cond = 2 means ses-2 is deprived and ses-1 is rested.

**Samples.**
- Primary: N = 68, the subjects with `status == included` in `phase4_subject_table.csv`.
- Also reported, outside the correction family: N = 85, all subjects with PVT files in both sessions.

**Primary outcome: lapses.**
- Lapse count per session = the number of included trials with RT ≥ 500 ms (a raw count).
- Test: Wilcoxon signed-rank on deprived − rested, two-sided. `scipy.stats.wilcoxon` with its defaults:
  zero_method = "wilcox" (pairs with zero difference are dropped), no continuity correction, method = "auto".
  - Report the statistic (scipy's, the smaller of the signed-rank sums), p, and the number of non-zero pairs.
- Effect size: matched-pairs rank-biserial correlation, r = (T+ − T−) / (T+ + T−).
  It is computed on the non-zero differences, ranked by absolute value with average ranks for ties (Kerby 2014).
  Positive means more lapses when deprived.
- Also report the median lapse count per condition.

**Secondary outcome: reciprocal speed.**
- Mean reciprocal speed per session = the mean of 1/RT over included trials, with RT in seconds (units 1/s).
- Test: paired t on deprived − rested, two-sided, df = n − 1.
- Report the mean per condition, the mean difference with 95% CI, t, df, p, and Cohen's d_z
  (mean difference / SD of the differences).

**Multiple comparisons.** Holm's method across the 2 tests at N = 68. The N = 85 results are uncorrected.

**Run rules.**
- Both tests run once, exactly as written.
- Every result is reported.
- No test is added, and nothing is changed without asking the author first.

## Units decision
**Recorded 2026-10-25 18:58:36 EDT, before Step 2** (`units_check.py`).
- Pooled median of all non-missing response_time values: 0.248, pooled over 171 files and 8,329 trials,
  0 missing, conditions not separated.
- Decision: **seconds** (0.1 ≤ 0.248 ≤ 2).
- Consequences: false start = RT < 0.100; lapse = RT ≥ 0.500; reciprocal speed = mean of 1/RT, with RT used as is.
- Parser validation passed for all 171 files: header, 3 fields per line, numeric onsets.
- Nothing else was computed.
