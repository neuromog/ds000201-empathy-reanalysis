# ds000201-empathy-reanalysis

![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)
![FSL](https://img.shields.io/badge/FSL-6.0.7-orange.svg)
![Python](https://img.shields.io/badge/python-3-lightgrey.svg)

Code and results for my reanalysis of the hands empathy-for-pain task in the
[Stockholm Sleepy Brain Study](https://openneuro.org/datasets/ds000201)
(OpenNeuro ds000201). Project title: *Personal Distress as a Moderator of Age-Related
Differences in Neural Pain-Empathy Responses to Acute Sleep Deprivation*.

The question: after one night of 3-hour sleep restriction, does trait personal
distress (IRI-PD) predict a bigger change in the pain-empathy response in older
adults than in younger adults? The outcome is the Pain > No Pain response in
anterior insula + aMCC, deprived minus rested.

## Main results (N = 68, 34 younger / 34 older)

| Test | Result |
|---|---|
| H1: Age × IRI-PD on Δ brain response | b = −0.07 [−7.06, 6.92], t(62) = −0.02, p = .984, BF01 = 8.24 |
| H2: Age × IRI-PD on Δ unpleasantness rating | b = 10.28 [−4.52, 25.08], p = .170, TOST p = .095 |
| Manipulation check: sleepiness (KSS) | 5.12 → 7.15, t(65) = 10.25, p < .001, d = 1.26 |
| Average change in brain response (E1) | p = .730, BF01 = 7.09 |
| Test-retest consistency, combined ROI | ICC(3,1) = .09 [−.15, .32] |

H1 was not supported. The Bayes factor favors no moderation, and H2 was
inconclusive. The low ICC is probably the main limit: with one scan per
condition, the response barely ranks people the same way twice. Full tables
are in `results/RESULTS_v2.md`; robustness checks (HC3 SEs, dropping 3 people
who fell asleep, adding 9 people without fieldmaps, percent signal change) are
in the same file.

## What's here

```
scripts/1_preprocessing/   motion correction, BBR to T1, affine to MNI, 5 mm smoothing, ROI masks
scripts/2_glm/             first-level GLM (FILM, 6 motion regressors) and ROI extraction
scripts/3_analysis/        QC/exclusions, H1/H2, exploratory tests, Bayes factors, TOST
scripts/4_post_hoc/        reliability + trial-level ratings model, multiverse, PVT vigilance
scripts/initial_run/       the first GLM run (no motion regressors); kept because the paper reports it
docs/                      analysis plans, written before running the tests they cover
results/                   all output tables and figures
rois/                      anterior insula, aMCC and combined masks (Harvard-Oxford, MNI 2 mm)
```

The files in `docs/` are copied as written, so the paths in them point to my
own folders.

## Requirements

- FSL 6.0.7 (`bet`, `mcflirt`, `fast`, `flirt`, `applywarp`, `feat_model`, `film_gls`)
- Python 3 with numpy, pandas, scipy, statsmodels, matplotlib. FSL's bundled
  Python (`$FSLDIR/bin/python3`) has all of them.
- ds000201 downloaded from OpenNeuro, and plenty of disk space (the GLM scripts
  pause if less than 20 GB is free)

## Running it

Paths come from environment variables. The defaults are the ones I used:

```bash
export DATA_DIR=~/ds000201-full       # BIDS dataset
export PREPROC_DIR=~/preproc-final    # preprocessing + first GLM
export GLM_DIR=~/preproc-v2           # final GLM
```

Order:

1. `scripts/1_preprocessing/build_rois.sh`, then `run_batch_phase1.sh <targets.txt>`
   (one `sub ses` per line)
2. `scripts/initial_run/run_phase2_glm.sh <sub> <ses>` for each session, then
   `run_phase3_roi.py`
3. `scripts/3_analysis/run_phase4_deltas.py` (QC, exclusions, deprived − rested)
4. `scripts/2_glm/run_batch_v2.sh results/sessions_142.txt 2`, then the 9 add-back
   subjects with `SCRIPT=$PWD/scripts/2_glm/run_addback_session.sh scripts/2_glm/run_batch_v2.sh results/sessions_addback18.txt 1`,
   then `extract_v2.py`
5. `scripts/3_analysis/run_analyses_v2.py --real` (without `--real` it runs on
   random noise as a code check), then `equivalence_tests.py`
6. Anything in `scripts/4_post_hoc/`

Preprocessing took about 30 hours on a 16 GB MacBook Air, one session at a time.

## Notes on the dataset

- **KSS placeholder.** The `KSS_rating` column in every
  `*_task-sleepiness_events.tsv` is the same sequence (5, 6, 7, 7). I used the
  ratings in `sourcedata/PresentationLogFiles/*/KSS.txt` instead
  (`scripts/3_analysis/kss_source_audit.py`).
- **No distortion correction.** The fieldmap branch in
  `preprocess_subject_session.sh` was never used: uncorrected registration won
  in 142 of 142 sessions. That branch still has the old 2π unwrapping bug. If
  you have GE two-echo fieldmaps, use
  [ge-fieldmap-fsl](https://github.com/neuromog/ge-fieldmap-fsl) instead.
- **IRI-PD** values in `participants.tsv` use comma decimals (`1,285714286`).

## Data

ds000201 is by Nilsonne et al. (2020), released under CC0:
[doi:10.18112/openneuro.ds000201.v1.0.3](https://doi.org/10.18112/openneuro.ds000201.v1.0.3).
Original study: Tamm et al. (2017), *Scientific Reports* 7, 12236.

## License

MIT
