#!/usr/bin/env python3
"""run_phase5_models.py -- Phase 5: the hypothesis tests (pre-registered plan, s.5).

Run with FSL's bundled Python (has statsmodels).

    python3 run_phase5_models.py                 # NULL CHECK (default)
    python3 run_phase5_models.py --confirmatory  # the real tests

SAFETY: by default every outcome column is replaced with seeded random noise.
That validates the code end to end -- sample, design matrix, model fit,
output -- while revealing NOTHING about the real results. The real tests run
only with --confirmatory, which should be used only after every remaining
analysis decision (Amendment 2) has been locked in the methodology doc.
Seeing confirmatory results cannot be undone.

Model (H1 and H2; H1 is the single pre-registered primary test):
    delta ~ Old + IRI_PD_c + Old:IRI_PD_c + dTestTime + Sl_cond_2
  Old       : 1 = AgeGroup Old, 0 = Young (reference)
  IRI_PD_c  : IRI_PD, mean-centered in the analysis sample (makes the main
              effects interpretable; does not change the interaction test)
  dTestTime : change in scan time-of-day, deprived minus rested (Late=1,
              Early=0) -> -1/0/+1 -- PROPOSED Amendment 2, pending approval
  Sl_cond_2 : 1 = deprived in the second session (order effect)
  Test of H1 = the Old:IRI_PD_c coefficient, two-sided, alpha = 0.05, OLS.
"""
import argparse
import os

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

ap = argparse.ArgumentParser()
ap.add_argument("--confirmatory", action="store_true",
                help="run on the REAL outcomes (only after Amendment 2 is locked)")
args = ap.parse_args()

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.environ.get("RESULTS_DIR", f"{REPO}/results")
T = pd.read_csv(f"{RES}/phase4_subject_table.csv")
if (T["status"] == "PENDING").any():
    raise SystemExit("Some subjects are still PENDING (pipeline or visual check) -- finish Phases 1-4 first.")

D = T[T["status"] == "included"].copy()
D["Old"] = (D["AgeGroup"] == "Old").astype(int)
D["IRI_PD_c"] = D["IRI_PD"] - D["IRI_PD"].mean()
D["Sl_cond_2"] = (D["Sl_cond"] == 2).astype(int)

OUTCOMES = [
    ("H1 -- PRIMARY (pre-registered, confirmatory)", "delta_neural_combined"),
    ("H2 -- secondary/parallel (behavioral)", "delta_unpleasantness"),
    ("Descriptive only -- anterior insula ROI", "delta_neural_ant_insula"),
    ("Descriptive only -- aMCC ROI", "delta_neural_amcc"),
]

mode = "CONFIRMATORY (real data)" if args.confirmatory else "NULL CHECK (outcomes replaced with seeded noise -- NOT results)"
if not args.confirmatory:
    rng = np.random.default_rng(20261004)
    for _, col in OUTCOMES:
        D[col] = rng.standard_normal(len(D))

lines = [f"PHASE 5 -- {mode}", "=" * 78,
         f"Analysis sample: N = {len(D)}  (" +
         ", ".join(f"{k}: {v}" for k, v in D["AgeGroup"].value_counts().sort_index().items()) + ")",
         f"Excluded by pre-registered QC rules: {int((T['status'] == 'excluded').sum())}", ""]

FORMULA = "{y} ~ Old * IRI_PD_c + dTestTime + Sl_cond_2"
for label, y in OUTCOMES:
    m = smf.ols(FORMULA.format(y=y), data=D).fit()
    term = "Old:IRI_PD_c"
    ci = m.conf_int().loc[term]
    lines += [label,
              f"  model: {FORMULA.format(y=y)}",
              f"  Age x IRI_PD interaction: b = {m.params[term]:.4f}, 95% CI [{ci[0]:.4f}, {ci[1]:.4f}], "
              f"t({int(m.df_resid)}) = {m.tvalues[term]:.3f}, p = {m.pvalues[term]:.4f}",
              f"  model R^2 = {m.rsquared:.3f}, N = {int(m.nobs)}", ""]

# H3 -- exploratory, labeled as such
m3 = smf.ols("delta_neural_combined ~ delta_unpleasantness * Old", data=D).fit()
lines += ["H3 -- EXPLORATORY (hypothesis-generating only)",
          "  model: delta_neural_combined ~ delta_unpleasantness * Old"]
for term in ("delta_unpleasantness", "delta_unpleasantness:Old"):
    lines.append(f"  {term}: b = {m3.params[term]:.4f}, p = {m3.pvalues[term]:.4f}")
lines.append("")

# Phase 6 -- sensitivity power analysis (uses only N and model size, no outcomes)
n, k = len(D), 5          # 5 predictors in the H1 model
v = n - k - 1
fcrit = stats.f.ppf(0.95, 1, v)
lo, hi = 1e-4, 2.0
for _ in range(100):      # smallest f^2 with 80% power for the 1-df interaction
    mid = (lo + hi) / 2
    power = 1 - stats.ncf.cdf(fcrit, 1, v, mid * (k + v + 1))
    lo, hi = (lo, mid) if power >= 0.80 else (mid, hi)
lines += ["Phase 6 -- sensitivity power (independent of outcomes)",
          f"  With N = {n}, 5 predictors, alpha = .05 two-sided: 80% power to detect an",
          f"  interaction of f^2 >= {hi:.3f} (Cohen: .02 small, .15 medium, .35 large).", ""]

out = f"{RES}/initial_run/phase5_results_{'confirmatory' if args.confirmatory else 'nullcheck'}.txt"
open(out, "w").write("\n".join(lines))
print("\n".join(lines))
print(f"Saved: {out}")
