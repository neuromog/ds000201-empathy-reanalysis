#!/usr/bin/env python3
"""reliability_and_ratings.py -- EXPLORATORY: runs H-A to H-E in docs/post_hoc_hypotheses.md exactly as
written, once. Reads existing data only; writes only to results/post_hoc/reliability_ratings/.
"""
import os
import warnings

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats
from statsmodels.stats.multitest import multipletests
from statsmodels.tools.sm_exceptions import ConvergenceWarning

HOME = os.path.expanduser("~")
DS = os.environ.get("DATA_DIR", f"{HOME}/ds000201-full")
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.environ.get("RESULTS_DIR", f"{REPO}/results")
OUT = f"{RES}/post_hoc/reliability_ratings"
PF = os.environ.get("PREPROC_DIR", f"{HOME}/preproc-final")
V2 = os.environ.get("GLM_DIR", f"{HOME}/preproc-v2")
ROIS = ["combined", "ant_insula", "amcc"]


def mean_fd(par_path):  # identical to run_phase4_deltas.py
    p = np.loadtxt(par_path)
    d = np.abs(np.diff(p, axis=0))
    return float((50 * d[:, :3].sum(axis=1) + d[:, 3:].sum(axis=1)).mean())


def pain_ratings(sub, ses):  # rows as in run_phase4_deltas.py pain_unpleasantness
    ev = pd.read_csv(f"{DS}/{sub}/{ses}/func/{sub}_{ses}_task-hands_events.tsv", sep="\t", dtype=str)
    pain = ev[(ev["event_type"] == "Rate") & (ev["condition"] == "Pain")]
    return pd.to_numeric(pain["unpleasantness_rating"], errors="coerce").dropna().to_numpy(float)


def icc31(Y):
    """ICC(3,1), Shrout & Fleiss 1979: n targets x k sessions. Returns icc, CI, F, df1, df2, one-sided p."""
    n, k = Y.shape
    g = Y.mean()
    ssr = k * ((Y.mean(axis=1) - g) ** 2).sum()
    ssc = n * ((Y.mean(axis=0) - g) ** 2).sum()
    sse = ((Y - g) ** 2).sum() - ssr - ssc
    df1, df2 = n - 1, (n - 1) * (k - 1)
    msr, mse = ssr / df1, sse / df2
    icc = (msr - mse) / (msr + (k - 1) * mse)
    F = msr / mse
    FL = F / stats.f.ppf(0.975, df1, df2)
    FU = F * stats.f.ppf(0.975, df2, df1)
    return icc, (FL - 1) / (FL + k - 1), (FU - 1) / (FU + k - 1), F, df1, df2, float(stats.f.sf(F, df1, df2))


# ---- validation: Shrout & Fleiss (1979) Table 2 example, ICC(3,1) = .71
SF = np.array([[9, 2, 5, 8], [6, 1, 3, 2], [8, 4, 6, 8], [7, 1, 2, 6], [10, 5, 6, 9], [6, 2, 4, 7]], float)
assert round(icc31(SF)[0], 2) == 0.71, icc31(SF)[0]

# ---- data
P = pd.read_csv(f"{DS}/participants.tsv", sep="\t", dtype=str).set_index("participant_id")
T = pd.read_csv(f"{RES}/phase4_subject_table.csv")
roi = pd.read_csv(f"{RES}/v2_roi_values.csv")
qc = pd.read_csv(f"{RES}/addback_session_qc.csv")
qc["qc_flags"] = qc["qc_flags"].fillna("")
main_ids = T.loc[T["status"] == "included", "sub"].tolist()
add_ids = [s for s in qc["sub"].unique() if (qc.loc[qc["sub"] == s, "qc_flags"] == "").all()]
assert len(main_ids) == 68 and len(add_ids) == 9


def sessions(sub):
    sl = int(P.loc[sub, "Sl_cond"])
    return ("ses-1", "ses-2") if sl == 1 else ("ses-2", "ses-1")   # (deprived, rested)


chk = T.set_index("sub")
assert all(sessions(s) == (chk.loc[s, "deprived_ses"], chk.loc[s, "rested_ses"]) for s in main_ids)

rows = []
for sub in main_ids + add_ids:
    dep, rest = sessions(sub)
    base = PF if sub in main_ids else V2
    r = dict(sub=sub, Old=int(P.loc[sub, "AgeGroup"] == "Old"),
             fd_dep=mean_fd(f"{base}/{sub}/{dep}/hands_mcf.par"),
             fd_rest=mean_fd(f"{base}/{sub}/{rest}/hands_mcf.par"),
             unpl_rest=float(pain_ratings(sub, rest).mean()))
    for x in ROIS:
        v = roi[(roi["sub"] == sub) & (roi["roi"] == x)].set_index("ses")["cope_unscaled"]
        r[f"{x}_dep"], r[f"{x}_rest"] = v[dep], v[rest]
    rows.append(r)
S = pd.DataFrame(rows).set_index("sub")
M = S.loc[main_ids]
# FD here must reproduce the Phase 4 QC values for the 68
q4 = pd.read_csv(f"{RES}/phase4_session_qc.csv")
fdcol = [c for c in q4.columns if "fd" in c.lower()][0]
q4 = q4.set_index(["sub", "ses"])[fdcol]
assert all(abs(q4[(s, sessions(s)[0])] - M.loc[s, "fd_dep"]) < 1e-3 for s in main_ids)

res = []


def paired(d, label, key, family):
    d = np.asarray(d, float)
    t = stats.ttest_1samp(d, 0)
    se = d.std(ddof=1) / np.sqrt(len(d))
    q = stats.t.ppf(0.975, len(d) - 1)
    res.append(dict(key=key, test=label, n=len(d), estimate=d.mean(), ci_lo=d.mean() - q * se, ci_hi=d.mean() + q * se,
                    stat_name="t", stat=t.statistic, df=str(len(d) - 1), p=t.pvalue,
                    es_name="Cohen's d_z", es=d.mean() / d.std(ddof=1), family=family))


# H-A
paired(M.fd_dep - M.fd_rest, "H-A: mean FD, deprived − rested (mm), paired t, N = 68", "H-A", True)
paired(S.fd_dep - S.fd_rest, "H-A (secondary): same test, N = 77", "H-A_N77", False)

# H-B
for x, name in zip(ROIS, ["combined ROI", "anterior insula", "aMCC"]):
    icc, lo, hi, F, d1, d2, p = icc31(M[[f"{x}_rest", f"{x}_dep"]].to_numpy(float))
    res.append(dict(key=f"H-B_{x}", test=f"H-B: ICC(3,1) rested vs deprived, {name}", n=len(M), estimate=icc,
                    ci_lo=lo, ci_hi=hi, stat_name="F", stat=F, df=f"{d1}, {d2}", p=p, es_name="ICC", es=icc,
                    family=True, note="CI excludes 0" if lo > 0 or hi < 0 else "CI includes 0"))

# H-C
r, p = stats.pearsonr(M.combined_rest, M.unpl_rest)
n = len(M)
z, sez = np.arctanh(r), 1 / np.sqrt(n - 3)
res.append(dict(key="H-C", test="H-C: rested combined-ROI response vs rested Pain unpleasantness, Pearson r",
                n=n, estimate=r, ci_lo=np.tanh(z - 1.959964 * sez), ci_hi=np.tanh(z + 1.959964 * sez),
                stat_name="t", stat=r * np.sqrt(n - 2) / np.sqrt(1 - r ** 2), df=str(n - 2), p=p,
                es_name="r", es=r, family=True))

# H-D
o, y = M.loc[M.Old == 1, "combined_rest"], M.loc[M.Old == 0, "combined_rest"]
w = stats.ttest_ind(o, y, equal_var=False)
vo, vy = o.var(ddof=1) / len(o), y.var(ddof=1) / len(y)
dfw = (vo + vy) ** 2 / (vo ** 2 / (len(o) - 1) + vy ** 2 / (len(y) - 1))
diff, sew = o.mean() - y.mean(), np.sqrt(vo + vy)
sp = np.sqrt(((len(o) - 1) * o.var(ddof=1) + (len(y) - 1) * y.var(ddof=1)) / (len(o) + len(y) - 2))
res.append(dict(key="H-D", test=f"H-D: rested combined-ROI response, Old − Young, Welch t (n = {len(o)} / {len(y)})",
                n=n, estimate=diff, ci_lo=diff - stats.t.ppf(0.975, dfw) * sew, ci_hi=diff + stats.t.ppf(0.975, dfw) * sew,
                stat_name="t", stat=w.statistic, df=f"{dfw:.1f}", p=w.pvalue, es_name="Cohen's d", es=diff / sp,
                family=True))

# H-E
L = []
for sub in main_ids:
    dep, rest = sessions(sub)
    for ses, dflag in ((dep, 1), (rest, 0)):
        for v in pain_ratings(sub, ses):
            L.append(dict(sub=sub, deprived=dflag, Old=int(P.loc[sub, "AgeGroup"] == "Old"), rating=v))
L = pd.DataFrame(L)
with warnings.catch_warnings(record=True) as wlist:
    warnings.simplefilter("always")
    mm = smf.mixedlm("rating ~ deprived * Old", L, groups=L["sub"]).fit()
if not mm.converged or any(issubclass(x.category, ConvergenceWarning) for x in wlist):
    raise SystemExit("H-E MixedLM did not converge -- stopping without results, per docs/post_hoc_hypotheses.md. "
                     + "; ".join(str(x.message) for x in wlist))
b, ci = mm.params["deprived:Old"], mm.conf_int().loc["deprived:Old"]
res.append(dict(key="H-E", test=f"H-E: Pain-trial unpleasantness, sleep condition × age (MixedLM, {len(L)} trials, "
                f"{L['sub'].nunique()} subjects)", n=L["sub"].nunique(), estimate=b, ci_lo=ci[0], ci_hi=ci[1],
                stat_name="z", stat=mm.tvalues["deprived:Old"], df="n/a (Wald z)", p=mm.pvalues["deprived:Old"],
                es_name="b / SD(ratings)", es=b / L["rating"].std(ddof=1), family=True))

R = pd.DataFrame(res)
fam = R["family"]
R["p_holm"] = np.nan
R.loc[fam, "p_holm"] = multipletests(R.loc[fam, "p"], method="holm")[1]
assert fam.sum() == 7
R.to_csv(f"{OUT}/RESULTS.csv", index=False)
open(f"{OUT}/HE_mixedlm_summary.txt", "w").write(str(mm.summary()))

f = lambda x: f"{x:.3f}" if abs(x) >= 0.001 or x == 0 else f"{x:.2e}"
fp = lambda p: "—" if pd.isna(p) else ("< .001" if p < 0.001 else f"{p:.3f}")
md = ["# EXPLORATORY results: personal project, separate from the STS analysis", "",
      f"Generated by `scripts/4_post_hoc/reliability_and_ratings.py`, {pd.Timestamp.now().strftime('%Y-%m-%d %H:%M')}, run once. "
      "Tests exactly as written in `docs/post_hoc_hypotheses.md` (written before any computation).", "",
      "Units: neural values = v2 confirmatory Pain > No_Pain cope (unscaled); FD in mm; ratings 0–100 VAS. "
      "Holm across the 7 family tests (H-A N = 68, H-B × 3, H-C, H-D, H-E); H-A at N = 77 is secondary, not in "
      "the family. H-B p is one-sided (ICC > 0); all others two-sided.", "",
      "| Test | n | Estimate | 95% CI | Statistic | df | p | Holm p | Effect size |",
      "|---|---|---|---|---|---|---|---|---|"]
for _, r in R.iterrows():
    md.append(f"| {r['test']} | {r['n']} | {f(r['estimate'])} | [{f(r['ci_lo'])}, {f(r['ci_hi'])}] | "
              f"{r['stat_name']} = {r['stat']:.2f} | {r['df']} | {fp(r['p'])} | {fp(r['p_holm'])} | "
              f"{r['es_name']} = {f(r['es'])} |")
md += ["", "H-B, does the 95% CI exclude 0?"]
for _, r in R[R.key.str.startswith("H-B")].iterrows():
    md.append(f"- {r['test'].split(', ')[-1]}: {r['note']} (ICC = {f(r['estimate'])}, CI [{f(r['ci_lo'])}, {f(r['ci_hi'])}])")
md += ["", f"Descriptives: mean FD (N = 68) deprived {M.fd_dep.mean():.3f} mm, rested {M.fd_rest.mean():.3f} mm. "
       f"Rested combined-ROI cope: Old {o.mean():.3f} (SD {o.std(ddof=1):.3f}), Young {y.mean():.3f} "
       f"(SD {y.std(ddof=1):.3f}). H-E full model output: `HE_mixedlm_summary.txt`.",
       "", "Checks run before the tests: ICC code reproduces Shrout & Fleiss (1979) ICC(3,1) = .71; session mapping "
       "matches `phase4_subject_table.csv`; deprived-session FD matches `phase4_session_qc.csv` for all 68.", ""]
open(f"{OUT}/RESULTS.md", "w").write("\n".join(md))
print("\n".join(md))
