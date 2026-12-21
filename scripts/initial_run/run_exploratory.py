#!/usr/bin/env python3
"""run_exploratory.py -- the four post hoc EXPLORATORY tests fixed in
the analysis plan (Section 7b) (planned 2026-10-05, after the null
confirmatory results, before any of these were run).

Exactly four tests, Benjamini-Hochberg FDR across all four. Same sample,
exclusions, ROIs and covariates as the locked confirmatory analysis.
Exploratory and hypothesis-generating only -- never a replacement for H1.
"""
import os

import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats
from statsmodels.stats.multitest import multipletests

DS = os.environ.get("DATA_DIR", os.path.expanduser("~/ds000201-full"))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.environ.get("RESULTS_DIR", f"{REPO}/results")
T = pd.read_csv(f"{RES}/phase4_subject_table.csv")
D = T[T["status"] == "included"].copy()
P = pd.read_csv(f"{DS}/participants.tsv", sep="\t", dtype=str).set_index("participant_id")
D["IRI_EC"] = [float(P.loc[s, "IRI_EC"].replace(",", ".")) for s in D["sub"]]
D["Old"] = (D["AgeGroup"] == "Old").astype(int)
D["Sl_cond_2"] = (D["Sl_cond"] == 2).astype(int)
D["IRI_EC_c"] = D["IRI_EC"] - D["IRI_EC"].mean()

rows = []

# E1 -- main effect of sleep deprivation on the neural response
t1 = stats.ttest_1samp(D["delta_neural_combined"], 0)
rows.append(("E1", "Sleep deprivation main effect (mean neural delta vs 0)",
             D["delta_neural_combined"].mean(), t1.statistic, len(D) - 1, t1.pvalue))

# E2 -- age difference in neural change; E3 -- Tamm et al. behavioral replication
for tag, label, y in (("E2", "Age difference in neural change (Old - Young)", "delta_neural_combined"),
                      ("E3", "Tamm replication: age difference in unpleasantness change (Old - Young)", "delta_unpleasantness")):
    m = smf.ols(f"{y} ~ Old + dTestTime + Sl_cond_2", data=D).fit()
    rows.append((tag, label, m.params["Old"], m.tvalues["Old"], int(m.df_resid), m.pvalues["Old"]))

# E4 -- Empathic Concern in place of Personal Distress
m4 = smf.ols("delta_neural_combined ~ Old * IRI_EC_c + dTestTime + Sl_cond_2", data=D).fit()
rows.append(("E4", "Age x Empathic Concern interaction on neural change",
             m4.params["Old:IRI_EC_c"], m4.tvalues["Old:IRI_EC_c"], int(m4.df_resid), m4.pvalues["Old:IRI_EC_c"]))

R = pd.DataFrame(rows, columns=["test", "question", "estimate", "t", "df", "p_uncorrected"])
R["p_FDR"] = multipletests(R["p_uncorrected"], method="fdr_bh")[1]
R["survives_FDR"] = R["p_FDR"] < 0.05

lines = ["EXPLORATORY ANALYSES (Section 7b) -- post hoc, hypothesis-generating, NOT confirmatory",
         f"N = {len(D)} (Old {D.Old.sum()}, Young {len(D) - D.Old.sum()}); BH-FDR across 4 tests", ""]
for _, r in R.iterrows():
    lines.append(f"{r.test}  {r.question}")
    lines.append(f"    estimate = {r.estimate:.3f}, t({r.df}) = {r.t:.2f}, p = {r.p_uncorrected:.4f}, "
                 f"p_FDR = {r.p_FDR:.4f}{'  <- survives FDR' if r.survives_FDR else ''}")
# Descriptive group means, so the direction of E2/E3 can be read directly
lines += ["", "Descriptive group means of the deltas (deprived - rested):"]
for y in ("delta_neural_combined", "delta_unpleasantness"):
    g = D.groupby("AgeGroup")[y].agg(["mean", "std", "count"])
    lines.append(f"  {y}: " + "; ".join(f"{a}: {r['mean']:.2f} (SD {r['std']:.2f}, n={int(r['count'])})" for a, r in g.iterrows()))

open(f"{RES}/initial_run/exploratory_results.txt", "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
