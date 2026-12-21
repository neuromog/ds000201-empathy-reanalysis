#!/usr/bin/env python3
"""equivalence_tests.py -- TOST equivalence tests for H1 and H2 (post hoc).

Asks whether the Age x IRI_PD interaction is smaller than the smallest effect
the study had 80% power to detect (the Phase 6 sensitivity f^2, same power
calculation as initial_run/run_phase5_models.py, rounded to 3 decimals as
reported there: f^2 = 0.119). That f^2 is turned into a bound on b with
b = t * SE, where t = sqrt(f^2 * df).

Same sample, model and outcomes as initial_run/run_phase5_models.py
(phase4_subject_table.csv, the 2026-10-05 as-run values). H2 uses behavioral
ratings, so it is the same in every GLM version.

Writes results/equivalence_tests.csv.
"""
import os

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.environ.get("RESULTS_DIR", f"{REPO}/results")

T = pd.read_csv(f"{RES}/phase4_subject_table.csv")
D = T[T["status"] == "included"].copy()
D["Old"] = (D["AgeGroup"] == "Old").astype(int)
D["IRI_PD_c"] = D["IRI_PD"] - D["IRI_PD"].mean()
D["Sl_cond_2"] = (D["Sl_cond"] == 2).astype(int)

# smallest f^2 with 80% power for the 1-df interaction (as in run_phase5_models.py)
n, k = len(D), 5
v = n - k - 1
fcrit = stats.f.ppf(0.95, 1, v)
lo, hi = 1e-4, 2.0
for _ in range(100):
    mid = (lo + hi) / 2
    power = 1 - stats.ncf.cdf(fcrit, 1, v, mid * (k + v + 1))
    lo, hi = (lo, mid) if power >= 0.80 else (mid, hi)
F2_SESOI = round(hi, 3)   # 0.119, the value reported in phase5_results_confirmatory.txt

term = "Old:IRI_PD_c"
rows = []
for name, y in (("H1 neural (combined ROI)", "delta_neural_combined"),
                ("H2 behavioural (unpleasantness)", "delta_unpleasantness")):
    m = smf.ols(f"{y} ~ Old * IRI_PD_c + dTestTime + Sl_cond_2", data=D).fit()
    b, se, df = m.params[term], m.bse[term], int(m.df_resid)
    bound = np.sqrt(F2_SESOI * df) * se
    p_lower = stats.t.sf((b + bound) / se, df)     # H0: b <= -bound
    p_upper = stats.t.cdf((b - bound) / se, df)    # H0: b >= +bound
    tost_p = max(p_lower, p_upper)
    lo90, hi90 = m.conf_int(alpha=0.10).loc[term]
    tight = max(abs(lo90), abs(hi90))
    rows.append(dict(hypothesis=name, term=term, b=b, se=se, df=df, nhst_p=m.pvalues[term],
                     sesoi_b=bound, tost_p=tost_p, equivalent=tost_p < 0.05,
                     ci90_lo=lo90, ci90_hi=hi90, tightest_bound_b=tight,
                     tightest_f2=(tight / se) ** 2 / df))

out = pd.DataFrame(rows)
out.to_csv(f"{RES}/equivalence_tests.csv", index=False)
print(f"SESOI: f^2 = {F2_SESOI:.4f} (80% power, N = {n})")
print(out[["hypothesis", "b", "sesoi_b", "tost_p", "equivalent"]].to_string(index=False))
