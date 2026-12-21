# EXPLORATORY specification-curve (multiverse) analysis

Retrospective and exploratory only; not part of `docs/analysis_plan_v2.md`. Requested by the author 2026-10-25 after all v2 results were known. Script: `multiverse/EXPLORATORY_multiverse.py`. Generated 2026-12-21 09:54.

Choices: units (v2 unscaled cope, v2 PSC, as-run 2026-10-05) × ROI (combined, anterior insula, aMCC) × sample (68; 65 excluding sub-9040/9061/9077; 77 with add-backs) × SE (classical, HC3) × covariates (dTestTime + session order, with/without); interaction also × trait (IRI_PD, IRI_EC, IRI_PT, IRI_F). As-run × sample 77 is not computable (the add-backs were never in the as-run analysis) and is omitted.

E1 with covariates = intercept of Δ ~ centered dTestTime + centered session order (the covariate-adjusted mean). Validation: the script's OLS matches statsmodels on every specification and reproduces 54 matching rows of `RESULTS_v2.csv`.

## EXPLORATORY: summary by test

| Test | Specifications | p < .05 (n) | p < .05 (%) | Median p |
|---|---|---|---|---|
| E1: mean Δ neural vs 0 | 96 | 0 | 0.0% | 0.679 |
| E2: Old − Young difference in Δ neural | 96 | 0 | 0.0% | 0.423 |
| Age × trait interaction on Δ neural | 384 | 6 | 1.6% | 0.514 |

## EXPLORATORY: permutation null (500 within-subject relabelings, Simonsohn et al. 2020)

Each relabeling swaps which session counts as deprived for a random half of subjects (negating Δ and dTestTime and toggling session order), with the same swap in every specification.

| Test | Observed % p < .05 | Null mean % | Null median % | Null 95th percentile % | Share of permutations ≥ observed |
|---|---|---|---|---|---|
| E1: mean Δ neural vs 0 | 0.0% | 4.3% | 0.0% | 28.1% | 1.000 |
| E2: Old − Young difference in Δ neural | 0.0% | 5.2% | 0.0% | 41.7% | 1.000 |
| Age × trait interaction on Δ neural | 1.6% | 4.2% | 1.0% | 18.5% | 0.470 |

Figures: `EXPLORATORY_specification_curve_{E1,E2,INT}.png`. Estimates in the figures are divided by the SD of Δ in that specification's sample (units differ across specifications); raw estimates and CIs are in `EXPLORATORY_multiverse_specifications.csv`.
