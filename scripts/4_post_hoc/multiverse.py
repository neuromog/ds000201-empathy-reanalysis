#!/usr/bin/env python3
"""multiverse.py -- EXPLORATORY, retrospective specification-curve analysis.

Not part of docs/analysis_plan_v2.md. Added 2026-10-25, after all v2 results
were known. Reads existing data only; writes only to results/post_hoc/multiverse/.

Tests (outcome = Δ neural, deprived − rested):
  E1   mean Δ vs 0            (no covariates: one-sample t = intercept-only OLS;
                               with covariates: intercept of Δ ~ dTestTime_c + Sl_cond_2_c,
                               covariates centered so the intercept is the adjusted mean)
  E2   Old − Young            (Δ ~ Old [+ dTestTime + Sl_cond_2], term Old)
  INT  Age x trait            (Δ ~ Old * trait_c [+ dTestTime + Sl_cond_2], term Old:trait_c;
                               trait = IRI_PD, IRI_EC, IRI_PT, IRI_F, centered in the sample)
Choices: units (conf = v2 unscaled cope, psc = v2 PSC, asrun = 2026-10-05 values),
ROI (combined, ant_insula, amcc), sample (68, 65, 77), SE (classical, HC3), covariates
(with, without). asrun x 77 is not computable (add-backs were never in the as-run analysis).

Null (Simonsohn, Simmons & Nelson 2020): 500 relabelings of the sleep condition within
subject. Swapping which session is "deprived" negates Δ (all units/ROIs) and dTestTime and
toggles Sl_cond_2. One flip vector per permutation, shared by all specifications.
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

HOME = os.path.expanduser("~")
DS = os.environ.get("DATA_DIR", f"{HOME}/ds000201-full")
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.environ.get("RESULTS_DIR", f"{REPO}/results")
R = RES
OUT = f"{R}/post_hoc/multiverse"
N_PERM, SEED = 500, 20261025
SLEPT_HANDS = ["sub-9040", "sub-9061", "sub-9077"]
ROIS = ["combined", "ant_insula", "amcc"]
UNITS = {"conf": "v2 unscaled cope", "psc": "v2 PSC", "asrun": "as-run 2026-10-05"}
TRAITS = ["IRI_PD", "IRI_EC", "IRI_PT", "IRI_F"]

# ------------------------------------------------------------------ data (read-only)
num = lambda x: float(str(x).replace(",", "."))
P = pd.read_csv(f"{DS}/participants.tsv", sep="\t", dtype=str).set_index("participant_id")
T = pd.read_csv(f"{R}/phase4_subject_table.csv")
roi = pd.read_csv(f"{R}/v2_roi_values.csv")
orig = pd.read_csv(f"{R}/phase3_roi_values.csv")
qc = pd.read_csv(f"{R}/addback_session_qc.csv")
main_ids = T.loc[T["status"] == "included", "sub"].tolist()
assert len(main_ids) == 68
qc["qc_flags"] = qc["qc_flags"].fillna("")
add_ids = [s for s in qc["sub"].unique() if (qc.loc[qc["sub"] == s, "qc_flags"] == "").all()]
assert len(add_ids) == 9, add_ids


def subject_row(sub):  # same rules as run_analyses_v2.py subject_row
    p = P.loc[sub]
    sl = int(p["Sl_cond"])
    dep, rest = ("ses-1", "ses-2") if sl == 1 else ("ses-2", "ses-1")
    tt = {"ses-1": p["TestTimeType_1"], "ses-2": p["TestTimeType_2"]}
    row = dict(sub=sub, Old=int(p["AgeGroup"] == "Old"), Sl_cond_2=int(sl == 2),
               dTestTime=int(tt[dep] == "Late") - int(tt[rest] == "Late"),
               **{t: num(p[t]) for t in TRAITS})
    for r in ROIS:
        v = roi[(roi["sub"] == sub) & (roi["roi"] == r)].set_index("ses")
        o = orig[(orig["sub"] == sub) & (orig["roi"] == r)].set_index("ses")
        for u, src, col in (("conf", v, "cope_unscaled"), ("psc", v, "psc"), ("asrun", o, "mean_cope")):
            ok = {dep, rest} <= set(src.index)
            row[f"d_{u}_{r}"] = src.loc[dep, col] - src.loc[rest, col] if ok else np.nan
    return row


D = pd.DataFrame([subject_row(s) for s in main_ids + add_ids]).set_index("sub")
chk = T.set_index("sub").loc[main_ids]
assert np.allclose(D.loc[main_ids, "d_asrun_combined"], chk["delta_neural_combined"], atol=1e-9)
SAMPLES = {"68": main_ids, "65": [s for s in main_ids if s not in SLEPT_HANDS], "77": main_ids + add_ids}
assert [len(v) for v in SAMPLES.values()] == [68, 65, 77]


# ------------------------------------------------------------------ fast OLS (validated below)
def ols(y, X, j, hc3):
    n, k = X.shape
    XtXi = np.linalg.inv(X.T @ X)
    b = XtXi @ X.T @ y
    e = y - X @ b
    df = n - k
    if hc3:
        h = np.einsum("ij,jk,ik->i", X, XtXi, X)
        cov = XtXi @ (X.T * (e ** 2 / (1 - h) ** 2)) @ X @ XtXi
    else:
        cov = XtXi * (e @ e / df)
    se = np.sqrt(cov[j, j])
    t = b[j] / se
    q = stats.t.ppf(0.975, df)
    return b[j], b[j] - q * se, b[j] + q * se, se, t, df, 2 * stats.t.sf(abs(t), df)


def design(S, test, cov, trait):
    """Design matrix and index of the tested column for one sample S (DataFrame)."""
    one = np.ones(len(S))
    if test == "E1":
        cols = [one]
        if cov:
            cols += [S["dTestTime"] - S["dTestTime"].mean(), S["Sl_cond_2"] - S["Sl_cond_2"].mean()]
        return np.column_stack(cols), 0
    cols = [one, S["Old"]]
    if test == "INT":
        tc = S[trait] - S[trait].mean()
        cols += [tc, S["Old"] * tc]
    if cov:
        cols += [S["dTestTime"], S["Sl_cond_2"]]
    return np.column_stack(cols), (1 if test == "E2" else 3)


SPECS = []
for test in ("E1", "E2", "INT"):
    for u in UNITS:
        for r in ROIS:
            for smp in SAMPLES:
                if u == "asrun" and smp == "77":
                    continue
                for se in ("classical", "HC3"):
                    for cov in (True, False):
                        for trait in (TRAITS if test == "INT" else ["—"]):
                            SPECS.append(dict(test=test, units=u, roi=r, sample=smp, se=se,
                                              covariates="with" if cov else "without", trait=trait))


def run_all(Dp):
    out = []
    for s in SPECS:
        S = Dp.loc[SAMPLES[s["sample"]]]
        X, j = design(S, s["test"], s["covariates"] == "with", s["trait"])
        out.append(ols(S[f"d_{s['units']}_{s['roi']}"].to_numpy(float), X, j, s["se"] == "HC3"))
    return np.array(out)


obs = run_all(D)
SP = pd.DataFrame(SPECS)
SP[["estimate", "ci_lo", "ci_hi", "se_value", "t", "df", "p"]] = obs
SP["df"] = SP["df"].astype(int)
SP["n"] = SP["sample"].astype(int)
SP["sd_delta"] = [D.loc[SAMPLES[s["sample"]], f"d_{s['units']}_{s['roi']}"].std(ddof=1) for s in SPECS]
for a, b in (("estimate", "std_estimate"), ("ci_lo", "std_ci_lo"), ("ci_hi", "std_ci_hi")):
    SP[b] = SP[a] / SP["sd_delta"]

# ---- validation 1: fast OLS == statsmodels, every specification
for i, s in enumerate(SPECS):
    S = D.loc[SAMPLES[s["sample"]]].copy()
    S["y"] = S[f"d_{s['units']}_{s['roi']}"]
    S["dT_c"], S["Sl_c"] = S["dTestTime"] - S["dTestTime"].mean(), S["Sl_cond_2"] - S["Sl_cond_2"].mean()
    cv = s["covariates"] == "with"
    if s["test"] == "E1":
        f, term = "y ~ 1" + (" + dT_c + Sl_c" if cv else ""), "Intercept"
    else:
        if s["test"] == "INT":
            S["tc"] = S[s["trait"]] - S[s["trait"]].mean()
        f = "y ~ Old" + (" * tc" if s["test"] == "INT" else "") + (" + dTestTime + Sl_cond_2" if cv else "")
        term = "Old:tc" if s["test"] == "INT" else "Old"
    m = smf.ols(f, S).fit(cov_type="HC3", use_t=True) if s["se"] == "HC3" else smf.ols(f, S).fit()
    assert np.allclose([m.params[term], m.bse[term], m.pvalues[term]], obs[i][[0, 3, 6]], rtol=1e-8, atol=1e-12), (s, f)

# ---- validation 2: reproduces every matching row of RESULTS_v2.csv
RV = pd.read_csv(f"{R}/RESULTS_v2.csv")
key_map = {"H1": ("INT", "combined", "IRI_PD"), "AI": ("INT", "ant_insula", "IRI_PD"),
           "aMCC": ("INT", "amcc", "IRI_PD"), "E1": ("E1", "combined", "—"),
           "E2": ("E2", "combined", "—"), "E4": ("INT", "combined", "IRI_EC")}
sec_map = {"primary": ("68", "classical"), "hc3": ("68", "HC3"), "no_sleepers": ("65", "classical"),
           "addback": ("77", "classical"), "asrun": ("68", "classical")}
n_checked = 0
for _, r in RV[RV["section"].isin(sec_map) & RV["key"].isin(key_map)].iterrows():
    test, rr, trait = key_map[r["key"]]
    smp, se = sec_map[r["section"]]
    if r["key"] == "E1" and r["section"] == "hc3":
        se = "classical"   # run_analyses_v2.py reports E1 as a one-sample t in every section
    m = SP[(SP.test == test) & (SP.units == r["version"]) & (SP.roi == rr) & (SP["sample"] == smp) & (SP.se == se)
           & (SP.covariates == ("without" if test == "E1" else "with")) & (SP.trait == trait)]
    assert len(m) == 1 and np.allclose(m[["estimate", "p"]].values[0], [r["est"], r["p"]], rtol=1e-8), (r["section"], r["key"])
    n_checked += 1
print(f"validation: statsmodels match {len(SPECS)}/{len(SPECS)} specs; RESULTS_v2.csv rows reproduced: {n_checked}")

# ------------------------------------------------------------------ permutation null
rng = np.random.default_rng(SEED)
dcols = [c for c in D.columns if c.startswith("d_")]
null_share = []
for b in range(N_PERM):
    flip = rng.choice([-1, 1], size=len(D))
    Dp = D.copy()
    Dp[dcols] = Dp[dcols].mul(flip, axis=0)
    Dp["dTestTime"] = Dp["dTestTime"] * flip
    Dp["Sl_cond_2"] = np.where(flip == -1, 1 - Dp["Sl_cond_2"], Dp["Sl_cond_2"])
    p = run_all(Dp)[:, 6]
    null_share.append({t: float((p[SP.test.values == t] < 0.05).mean()) for t in ("E1", "E2", "INT")})
NULL = pd.DataFrame(null_share)
NULL.index.name = "permutation"
NULL.to_csv(f"{OUT}/EXPLORATORY_multiverse_permutation_null.csv")

# ------------------------------------------------------------------ outputs
SP.drop(columns=["se_value"]).assign(units_label=SP.units.map(UNITS)).to_csv(
    f"{OUT}/EXPLORATORY_multiverse_specifications.csv", index=False)
names = {"E1": "E1: mean Δ neural vs 0", "E2": "E2: Old − Young difference in Δ neural",
         "INT": "Age × trait interaction on Δ neural"}
summ = []
for t in ("E1", "E2", "INT"):
    s = SP[SP.test == t]
    k = int((s.p < 0.05).sum())
    nz = NULL[t]
    summ.append(dict(test=names[t], n_specifications=len(s), n_p_below_05=k, pct_p_below_05=100 * k / len(s),
                     median_p=s.p.median(), null_mean_pct=100 * nz.mean(), null_median_pct=100 * nz.median(),
                     null_95th_pct=100 * nz.quantile(0.95),
                     perm_share_ge_observed=float((nz >= k / len(s)).mean())))
SUM = pd.DataFrame(summ)
SUM.to_csv(f"{OUT}/EXPLORATORY_multiverse_summary.csv", index=False)

md = ["# EXPLORATORY specification-curve (multiverse) analysis", "",
      f"Retrospective and exploratory only; not part of `docs/analysis_plan_v2.md`. Requested by the author "
      f"2026-10-25 after all v2 results were known. Script: `scripts/4_post_hoc/multiverse.py`. "
      f"Generated {pd.Timestamp.now().strftime('%Y-%m-%d %H:%M')}.", "",
      "Choices: units (v2 unscaled cope, v2 PSC, as-run 2026-10-05) × ROI (combined, anterior insula, aMCC) × "
      "sample (68; 65 excluding sub-9040/9061/9077; 77 with add-backs) × SE (classical, HC3) × covariates "
      "(dTestTime + session order, with/without); interaction also × trait (IRI_PD, IRI_EC, IRI_PT, IRI_F). "
      "As-run × sample 77 is not computable (the add-backs were never in the as-run analysis) and is omitted.", "",
      "E1 with covariates = intercept of Δ ~ centered dTestTime + centered session order (the covariate-adjusted "
      "mean). Validation: the script's OLS matches statsmodels on every specification and reproduces "
      f"{n_checked} matching rows of `RESULTS_v2.csv`.", "",
      "## EXPLORATORY: summary by test", "",
      "| Test | Specifications | p < .05 (n) | p < .05 (%) | Median p |", "|---|---|---|---|---|"]
for r in summ:
    md.append(f"| {r['test']} | {r['n_specifications']} | {r['n_p_below_05']} | {r['pct_p_below_05']:.1f}% | "
              f"{r['median_p']:.3f} |")
md += ["", f"## EXPLORATORY: permutation null ({N_PERM} within-subject relabelings, Simonsohn et al. 2020)", "",
       "Each relabeling swaps which session counts as deprived for a random half of subjects (negating Δ and "
       "dTestTime and toggling session order), with the same swap in every specification.", "",
       "| Test | Observed % p < .05 | Null mean % | Null median % | Null 95th percentile % | "
       "Share of permutations ≥ observed |", "|---|---|---|---|---|---|"]
for r in summ:
    md.append(f"| {r['test']} | {r['pct_p_below_05']:.1f}% | {r['null_mean_pct']:.1f}% | {r['null_median_pct']:.1f}% | "
              f"{r['null_95th_pct']:.1f}% | {r['perm_share_ge_observed']:.3f} |")
md += ["", "Figures: `EXPLORATORY_specification_curve_{E1,E2,INT}.png`. Estimates in the figures are divided by "
       "the SD of Δ in that specification's sample (units differ across specifications); raw estimates and CIs "
       "are in `EXPLORATORY_multiverse_specifications.csv`.", ""]
open(f"{OUT}/EXPLORATORY_multiverse_SUMMARY.md", "w").write("\n".join(md))

# ------------------------------------------------------------------ figures
INK, INK2, GRID, SURF = "#0b0b0b", "#52514e", "#e4e3de", "#fcfcfb"
PT, CI = "#2a78d6", "#86b6ef"
rows_def = [("Units", "units", list(UNITS), [UNITS[u] for u in UNITS]),
            ("ROI", "roi", ROIS, ["combined", "anterior insula", "aMCC"]),
            ("Sample", "sample", list(SAMPLES), ["N = 68", "N = 65 (no sleepers)", "N = 77 (add-backs)"]),
            ("SE", "se", ["classical", "HC3"], ["classical", "HC3"]),
            ("Covariates", "covariates", ["with", "without"], ["with covariates", "without"])]
for t in ("E1", "E2", "INT"):
    s = SP[SP.test == t].sort_values("std_estimate").reset_index(drop=True)
    rd = rows_def + ([("Trait", "trait", TRAITS, TRAITS)] if t == "INT" else [])
    labels = [(grp, col, v, lab) for grp, col, vals, labs in rd for v, lab in zip(vals, labs)]
    width = 14 if t != "INT" else 20
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(width, 9 + 0.15 * len(labels)), sharex=True,
                                 gridspec_kw=dict(height_ratios=[1.3, 0.09 * len(labels) + 0.4], hspace=0.06))
    fig.patch.set_facecolor(SURF)
    x = np.arange(len(s))
    a1.vlines(x, s.std_ci_lo, s.std_ci_hi, color=CI, lw=1.2 if t != "INT" else 0.8)
    a1.scatter(x, s.std_estimate, s=14 if t != "INT" else 8, color=PT, zorder=3, linewidths=0)
    a1.axhline(0, color=INK2, lw=0.8, ls=(0, (4, 3)))
    a1.set_ylabel("Estimate ÷ SD of Δ\n(95% CI)", color=INK2, fontsize=10)
    a1.set_title(f"EXPLORATORY specification curve — {names[t]} ({len(s)} specifications, sorted by estimate)",
                 color=INK, fontsize=13, loc="left", pad=12)
    for i, (grp, col, v, lab) in enumerate(labels):
        on = x[(s[col] == v).values]
        a2.scatter(on, np.full(len(on), i), marker="s", s=10 if t != "INT" else 4, color=INK2, linewidths=0)
    a2.set_yticks(range(len(labels)))
    a2.set_yticklabels([lab for _, _, _, lab in labels], fontsize=9, color=INK2)
    a2.set_ylim(len(labels) - 0.5, -0.5)
    b0 = 0
    for grp, _, vals, _ in rd[:-1]:
        b0 += len(vals)
        a2.axhline(b0 - 0.5, color=GRID, lw=0.8)
    a2.set_xlabel("Specification (rank by standardized estimate)", color=INK2, fontsize=10)
    a2.set_xlim(-1, len(s))
    for a in (a1, a2):
        a.set_facecolor(SURF)
        for sp in ("top", "right"):
            a.spines[sp].set_visible(False)
        for sp in ("left", "bottom"):
            a.spines[sp].set_color(GRID)
        a.tick_params(colors=INK2, labelsize=9)
    a1.grid(axis="y", color=GRID, lw=0.6)
    a1.set_axisbelow(True)
    fig.savefig(f"{OUT}/EXPLORATORY_specification_curve_{t}.png", dpi=150, bbox_inches="tight", facecolor=SURF)
    plt.close(fig)
print(SUM.to_string())
