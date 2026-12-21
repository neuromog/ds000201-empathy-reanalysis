#!/usr/bin/env python3
"""run_analyses_v2.py -- Stage 3: every analysis in docs/analysis_plan_v2.md.

    python3 run_analyses_v2.py           # NULL CHECK: neural outcomes and
                                          # KSS replaced by seeded noise
    python3 run_analyses_v2.py --real    # the real analyses (run once)

Versions (Addendum A4), always reported in this order:
  confirmatory : v2 GLM (motion confound EVs), ROI cope in original unscaled units
  secondary    : same models, ROI values in percent signal change (post hoc)
  as-run       : the 2026-10-05 values (no motion EVs), only in sensitivity (d)

Plan items implemented (nothing else):
  5   H1, H2, anterior insula and aMCC follow-ups, E1-E4 (BH-FDR across E1-E4),
      classical OLS SEs. H3 is not listed in item 5 and is not run.
  6a  one-sample t of Pain > No_Pain against 0, per ROI, rested and deprived
      sessions separately
  6b  KSS manipulation check, paired t, complete pairs (n = 66, Addendum A1)
  6c  JZS BF01 (r = 0.707) for E1; BIC-approximation BF01 for the H1 interaction
      and the E2 age term
  7a  HC3 SEs   7b  excluding sub-9040/9061/9077   7c  adding the 9 add-back
      subjects that pass QC   7d  as-run vs v2 side by side
Effect sizes: partial f^2 = t^2/df (regression terms), Cohen's d (one-sample:
mean/SD; paired: mean difference/SD of differences).
"""
import argparse
import csv
import glob
import os

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import integrate, stats
from statsmodels.stats.multitest import multipletests

ap = argparse.ArgumentParser()
ap.add_argument("--real", action="store_true")
args = ap.parse_args()

HOME = os.path.expanduser("~")
DS = os.environ.get("DATA_DIR", f"{HOME}/ds000201-full")
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.environ.get("RESULTS_DIR", f"{REPO}/results")
R = RES
V2 = os.environ.get("GLM_DIR", f"{HOME}/preproc-v2")
ADDBACK = ["sub-9017", "sub-9018", "sub-9056", "sub-9059", "sub-9065",
           "sub-9070", "sub-9074", "sub-9096", "sub-9100"]
SLEPT_HANDS = ["sub-9040", "sub-9061", "sub-9077"]
SIGNAL_RATIO_MIN, MEAN_FD_MAX, BBR_VISUAL_CHECK = 0.70, 0.5, 0.80
ROIS = ["combined", "ant_insula", "amcc"]

# ------------------------------------------------------------------ helpers
def num(x):
    return float(str(x).replace(",", "."))


def mean_fd(par_path):  # identical to run_phase4_deltas.py
    p = np.loadtxt(par_path)
    d = np.abs(np.diff(p, axis=0))
    return float((50 * d[:, :3].sum(axis=1) + d[:, 3:].sum(axis=1)).mean())


def pain_unpleasantness(sub, ses):  # identical to run_phase4_deltas.py
    ev = pd.read_csv(f"{DS}/{sub}/{ses}/func/{sub}_{ses}_task-hands_events.tsv", sep="\t", dtype=str)
    pain = ev[(ev["event_type"] == "Rate") & (ev["condition"] == "Pain")]
    return float(pd.to_numeric(pain["unpleasantness_rating"], errors="coerce").dropna().mean())


def hands_acq_time(sub, ses):  # identical to run_phase4_deltas.py
    with open(f"{DS}/{sub}/{ses}/{sub}_{ses}_scans.tsv") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if "task-hands_bold" in r["filename"]:
                return r["acq_time"]


def kss_mean(sub, ses):
    """Addendum A1: mean of the in-scanner KSS_rating values only."""
    f = glob.glob(f"{DS}/{sub}/{ses}/func/*_task-sleepiness_events.tsv")
    if not f:
        return np.nan
    v = pd.to_numeric(pd.read_csv(f[0], sep="\t")["KSS_rating"], errors="coerce").dropna()
    return float(v.mean()) if len(v) else np.nan


def kss_src_mean(sub, ses):
    """Addendum B2: mean of the 4 ratings in sourcedata .../<id>_<s>_<date>_Presentationlogfiles/KSS.txt;
    missing unless exactly one folder and exactly 4 ratings."""
    d = glob.glob(f"{DS}/sourcedata/PresentationLogFiles/{sub[4:]}_{ses[4:]}_*_Presentationlogfiles/KSS.txt")
    if len(d) != 1:
        return np.nan
    lines = [l.strip() for l in open(d[0], encoding="latin-1").read().splitlines()[1:]]
    v = [int(l) for l in lines if l.isdigit()]
    return float(np.mean(v)) if len(v) == 4 else np.nan


def jzs_bf01_onesample(t, n, r=0.707):
    """JZS Bayes factor (Rouder et al. 2009, eq. 1) with Cauchy scale r, by
    numerical integration over g. Returns BF01 and a cross-check BF01 computed
    independently by integrating the noncentral-t likelihood over the Cauchy
    prior on effect size."""
    nu = n - 1
    def integrand(g):
        a = 1 + n * g * r ** 2
        return (a ** -0.5 * (1 + t ** 2 / (a * nu)) ** (-(nu + 1) / 2)
                * (2 * np.pi) ** -0.5 * g ** -1.5 * np.exp(-1 / (2 * g)))
    num_, _ = integrate.quad(integrand, 0, np.inf, limit=500)
    bf10 = num_ / (1 + t ** 2 / nu) ** (-(nu + 1) / 2)
    alt, _ = integrate.quad(lambda d: stats.nct.pdf(t, nu, d * np.sqrt(n)) * stats.cauchy.pdf(d, 0, r),
                            -np.inf, np.inf, limit=500)
    bf10_check = alt / stats.t.pdf(t, nu)
    return 1 / bf10, 1 / bf10_check


def bic_bf01(D, full, reduced):
    """BIC approximation (Wagenmakers 2007): BF01 = exp((BIC_full - BIC_reduced) / 2)."""
    return float(np.exp((smf.ols(full, D).fit().bic - smf.ols(reduced, D).fit().bic) / 2))


def fit(formula, D, term, hc3=False):
    m = smf.ols(formula, D).fit(cov_type="HC3", use_t=True) if hc3 else smf.ols(formula, D).fit()
    ci = m.conf_int().loc[term]
    t, df = float(m.tvalues[term]), int(m.df_resid)
    return dict(est=float(m.params[term]), lo=float(ci[0]), hi=float(ci[1]), t=t, df=df,
                p=float(m.pvalues[term]), es=t ** 2 / df, es_name="partial f2", n=int(m.nobs))


def onesample(x):
    x = pd.Series(x).dropna()
    t = stats.ttest_1samp(x, 0)
    ci = stats.t.interval(0.95, len(x) - 1, loc=x.mean(), scale=stats.sem(x))
    return dict(est=float(x.mean()), lo=float(ci[0]), hi=float(ci[1]), t=float(t.statistic),
                df=len(x) - 1, p=float(t.pvalue), es=float(x.mean() / x.std(ddof=1)),
                es_name="Cohen's d", n=len(x))


H_FORM = "{y} ~ Old * IRI_PD_c + dTestTime + Sl_cond_2"


def prep(D):
    D = D.copy()
    D["Old"] = (D["AgeGroup"] == "Old").astype(int)
    D["Sl_cond_2"] = (D["Sl_cond"] == 2).astype(int)
    D["IRI_PD_c"] = D["IRI_PD"] - D["IRI_PD"].mean()   # centered in the analysis sample
    D["IRI_EC_c"] = D["IRI_EC"] - D["IRI_EC"].mean()
    return D


def family(D, ver, hc3=False, with_bf=False):
    """Plan item 5 for one sample and one outcome version."""
    D = prep(D)
    c, ins, am = f"d_{ver}_combined", f"d_{ver}_ant_insula", f"d_{ver}_amcc"
    rows = []
    def add(key, label, res, bf=np.nan, bf_check=np.nan):
        rows.append(dict(key=key, analysis=label, **res, p_fdr=np.nan, bf01=bf, bf01_check=bf_check))
    add("H1", "H1: Age x IRI_PD on Δ neural (combined ROI)",
        fit(H_FORM.format(y=c), D, "Old:IRI_PD_c", hc3),
        bic_bf01(D, H_FORM.format(y=c), f"{c} ~ Old + IRI_PD_c + dTestTime + Sl_cond_2") if with_bf else np.nan)
    add("H2", "H2: Age x IRI_PD on Δ unpleasantness",
        fit(H_FORM.format(y="d_unpleasantness"), D, "Old:IRI_PD_c", hc3))
    add("AI", "Follow-up: Age x IRI_PD on Δ neural (anterior insula)",
        fit(H_FORM.format(y=ins), D, "Old:IRI_PD_c", hc3))
    add("aMCC", "Follow-up: Age x IRI_PD on Δ neural (aMCC)",
        fit(H_FORM.format(y=am), D, "Old:IRI_PD_c", hc3))
    e1 = onesample(D[c])
    bf, bfc = jzs_bf01_onesample(e1["t"], e1["n"]) if with_bf else (np.nan, np.nan)
    add("E1", "E1: sleep deprivation main effect (mean Δ neural vs 0)", e1, bf, bfc)
    add("E2", "E2: age difference in Δ neural (Old − Young)",
        fit(f"{c} ~ Old + dTestTime + Sl_cond_2", D, "Old", hc3),
        bic_bf01(D, f"{c} ~ Old + dTestTime + Sl_cond_2", f"{c} ~ dTestTime + Sl_cond_2") if with_bf else np.nan)
    add("E3", "E3: age difference in Δ unpleasantness (Old − Young)",
        fit("d_unpleasantness ~ Old + dTestTime + Sl_cond_2", D, "Old", hc3))
    add("E4", "E4: Age x IRI_EC on Δ neural (combined ROI)",
        fit(f"{c} ~ Old * IRI_EC_c + dTestTime + Sl_cond_2", D, "Old:IRI_EC_c", hc3))
    E = [r for r in rows if r["key"].startswith("E")]
    for r, q in zip(E, multipletests([r["p"] for r in E], method="fdr_bh")[1]):
        r["p_fdr"] = float(q)
    return rows


# ------------------------------------------------------------------ data
P = pd.read_csv(f"{DS}/participants.tsv", sep="\t", dtype=str).set_index("participant_id")
T = pd.read_csv(f"{R}/phase4_subject_table.csv")
roi = pd.read_csv(f"{R}/v2_roi_values.csv")
orig_roi = pd.read_csv(f"{R}/phase3_roi_values.csv")


def subject_row(sub):
    p = P.loc[sub]
    sl = int(p["Sl_cond"])
    dep, rest = ("ses-1", "ses-2") if sl == 1 else ("ses-2", "ses-1")
    tt = {"ses-1": p["TestTimeType_1"], "ses-2": p["TestTimeType_2"]}
    row = dict(sub=sub, AgeGroup=p["AgeGroup"], IRI_PD=num(p["IRI_PD"]), IRI_EC=num(p["IRI_EC"]),
               Sl_cond=sl, dep=dep, rest=rest,
               dTestTime=int(tt[dep] == "Late") - int(tt[rest] == "Late"),
               d_unpleasantness=pain_unpleasantness(sub, dep) - pain_unpleasantness(sub, rest),
               kss_dep=kss_mean(sub, dep), kss_rest=kss_mean(sub, rest),
               kss_src_dep=kss_src_mean(sub, dep), kss_src_rest=kss_src_mean(sub, rest))
    for r in ROIS:
        v = roi[(roi["sub"] == sub) & (roi["roi"] == r)].set_index("ses")
        o = orig_roi[(orig_roi["sub"] == sub) & (orig_roi["roi"] == r)].set_index("ses")
        for ver, src, col in (("conf", v, "cope_unscaled"), ("psc", v, "psc"), ("asrun", o, "mean_cope")):
            ok = {dep, rest} <= set(src.index)
            row[f"{ver}_{r}_dep"] = src.loc[dep, col] if ok else np.nan
            row[f"{ver}_{r}_rest"] = src.loc[rest, col] if ok else np.nan
            row[f"d_{ver}_{r}"] = row[f"{ver}_{r}_dep"] - row[f"{ver}_{r}_rest"]
    return row


main_ids = T.loc[T["status"] == "included", "sub"].tolist()
assert len(main_ids) == 68, len(main_ids)
MAIN = pd.DataFrame([subject_row(s) for s in main_ids])
# The as-run values here must reproduce phase4_subject_table.csv exactly.
chk = T.set_index("sub").loc[main_ids]
assert np.allclose(MAIN["d_asrun_combined"].values, chk["delta_neural_combined"].values, atol=1e-9)
assert np.allclose(MAIN["d_unpleasantness"].values, chk["delta_unpleasantness"].values, atol=1e-9)
assert (MAIN["dTestTime"].values == chk["dTestTime"].values).all()

# ---- add-back subjects: same QC rules as Phase 4 (motion, dropout, BBR visual check, pipeline)
decisions_path = f"{R}/qc_visual_decisions_v2.csv"
decisions = (pd.read_csv(decisions_path).set_index(["sub", "ses"])["decision"].to_dict()
             if os.path.exists(decisions_path) else {})
qc_rows = []
for sub in ADDBACK:
    if not hands_acq_time(sub, "ses-1") < hands_acq_time(sub, "ses-2"):
        raise SystemExit(f"{sub}: ses-1 not before ses-2 -- session mapping unsafe")
    for ses in ("ses-1", "ses-2"):
        d = f"{V2}/{sub}/{ses}"
        done = os.path.exists(f"{d}/GLM_V2_DONE")
        r = roi[(roi["sub"] == sub) & (roi["ses"] == ses)].set_index("roi")
        cost = (float(open(f"{d}/bbr_cost_comparison.txt").read().split("uncorrected=")[1].split()[0])
                if os.path.exists(f"{d}/bbr_cost_comparison.txt") else np.nan)
        row = dict(sub=sub, ses=ses, pipeline_complete=done,
                   mean_fd_mm=round(mean_fd(f"{d}/hands_mcf.par"), 4) if os.path.exists(f"{d}/hands_mcf.par") else np.nan,
                   sr_ant_insula=r.loc["ant_insula", "signal_ratio"] if "ant_insula" in r.index else np.nan,
                   sr_amcc=r.loc["amcc", "signal_ratio"] if "amcc" in r.index else np.nan,
                   bbr_cost=cost)
        flags = []
        if not done:
            flags.append("pipeline_incomplete")
        if row["mean_fd_mm"] > MEAN_FD_MAX:
            flags.append("motion")
        if min(row["sr_ant_insula"], row["sr_amcc"]) < SIGNAL_RATIO_MIN:
            flags.append("signal_dropout")
        if cost > BBR_VISUAL_CHECK:
            dec = decisions.get((sub, ses))
            flags.append("registration_failure" if dec == "exclude" else
                         "" if dec == "retain" else "visual_check_PENDING")
        row["qc_flags"] = ";".join(f for f in flags if f)
        qc_rows.append(row)
QC = pd.DataFrame(qc_rows)
QC.to_csv(f"{R}/addback_session_qc.csv", index=False)
if QC["qc_flags"].str.contains("PENDING|pipeline_incomplete").any():
    raise SystemExit("Add-back QC unresolved (pipeline incomplete or visual check pending) -- stopping.\n"
                     + QC.to_string())
addback_ok = [s for s in ADDBACK if not QC.loc[QC["sub"] == s, "qc_flags"].str.len().any()]
ADD = pd.DataFrame([subject_row(s) for s in addback_ok])

# ------------------------------------------------------------------ null check
if not args.real:
    rng = np.random.default_rng(20261023)
    for D in (MAIN, ADD):
        for c in [c for c in D.columns if c.startswith(("conf_", "psc_", "d_conf", "d_psc", "kss_"))]:
            D[c] = rng.standard_normal(len(D))

# ------------------------------------------------------------------ run
VERS = [("conf", "Confirmatory: v2, motion confound EVs, unscaled cope units"),
        ("psc", "Secondary (post hoc): v2, percent signal change")]
out = []  # (section, version, rows)
for ver, _ in VERS:
    out.append(("primary", ver, family(MAIN, ver, with_bf=True)))
# 6a validation
for ver, _ in VERS:
    rows = []
    for r in ROIS:
        for state in ("rest", "dep"):
            res = onesample(MAIN[f"{ver}_{r}_{state}"])
            rows.append(dict(key=f"{r}_{state}", analysis=f"{r} — {'rested' if state == 'rest' else 'deprived'} sessions",
                             **res, p_fdr=np.nan, bf01=np.nan, bf01_check=np.nan))
    out.append(("validation", ver, rows))
# 6b KSS (independent of the GLM)
K = MAIN.dropna(subset=["kss_dep", "kss_rest"])
dk = K["kss_dep"] - K["kss_rest"]
kres = onesample(dk)
kss_row = dict(key="KSS", analysis="KSS: deprived − rested (paired t)", **kres,
               p_fdr=np.nan, bf01=np.nan, bf01_check=np.nan,
               mean_dep=K["kss_dep"].mean(), mean_rest=K["kss_rest"].mean(),
               missing=", ".join(MAIN.loc[~MAIN.index.isin(K.index), "sub"]))
# 6b, deviation per Addendum B: sourcedata KSS.txt ratings
KB = MAIN.dropna(subset=["kss_src_dep", "kss_src_rest"])
kbres = onesample(KB["kss_src_dep"] - KB["kss_src_rest"])
kssB_row = dict(key="KSS_B", analysis="KSS (sourcedata KSS.txt): deprived − rested (paired t) — DEVIATION, Addendum B",
                **kbres, p_fdr=np.nan, bf01=np.nan, bf01_check=np.nan,
                mean_dep=KB["kss_src_dep"].mean(), mean_rest=KB["kss_src_rest"].mean(),
                sd_dep=KB["kss_src_dep"].std(ddof=1), sd_rest=KB["kss_src_rest"].std(ddof=1),
                missing=", ".join(MAIN.loc[~MAIN.index.isin(KB.index), "sub"]))
# 7a-7c
for ver, _ in VERS:
    out.append(("hc3", ver, family(MAIN, ver, hc3=True)))
SLEPT = MAIN[~MAIN["sub"].isin(SLEPT_HANDS)]
for ver, _ in VERS:
    out.append(("no_sleepers", ver, family(SLEPT, ver)))
PLUS = pd.concat([MAIN, ADD], ignore_index=True)
for ver, _ in VERS:
    out.append(("addback", ver, family(PLUS, ver)))
# 7d as-run
asrun = family(MAIN, "asrun")

# ------------------------------------------------------------------ write
def f(x, nd=3):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "—"
    return f"{x:.{nd}f}" if abs(x) >= 0.001 or x == 0 else f"{x:.2e}"


def fp(p):
    return "—" if p is None or np.isnan(p) else ("< .001" if p < 0.001 else f"{p:.3f}")


def table(rows, show_bf=False):
    hdr = "| Analysis | Estimate | 95% CI | t | df | p | FDR p | Effect size |" + (" BF01 |" if show_bf else "")
    sep = "|---|---|---|---|---|---|---|---|" + ("---|" if show_bf else "")
    L = [hdr, sep]
    for r in rows:
        L.append(f"| {r['analysis']} | {f(r['est'])} | [{f(r['lo'])}, {f(r['hi'])}] | {r['t']:.2f} | {r['df']} | "
                 f"{fp(r['p'])} | {fp(r['p_fdr'])} | {r['es_name']} = {f(r['es'])} |"
                 + (f" {f(r['bf01'], 2)} |" if show_bf else ""))
    return L


mode = "REAL DATA" if args.real else "NULL CHECK — neural outcomes and KSS replaced with seeded noise; NOT RESULTS"
M = [f"# Results v2 ({mode})", "",
     f"Generated by `scripts/3_analysis/run_analyses_v2.py`{' --real' if args.real else ''}, "
     f"{pd.Timestamp.now().strftime('%Y-%m-%d %H:%M')}. Plan: `docs/analysis_plan_v2.md` (with Addendum A).", "",
     "Units: confirmatory = Pain > No_Pain cope in original unscaled units (as in the 2026-10-05 analysis); "
     "secondary = percent signal change. Δ = deprived − rested. Effect sizes: partial f² = t²/df for regression "
     "terms; Cohen's d for t-tests (one-sample: mean/SD; paired: mean difference/SD of differences). "
     "FDR = Benjamini-Hochberg across E1–E4 within each table. H3 is not in plan item 5 and was not run.", "",
     "## Sample", "",
     f"- Primary sample: N = {len(MAIN)} ({(MAIN.AgeGroup == 'Old').sum()} Old, {(MAIN.AgeGroup == 'Young').sum()} Young), "
     "the 68 included subjects in `phase4_subject_table.csv`.",
     f"- Sensitivity (b): N = {len(SLEPT)} (excluding {', '.join(SLEPT_HANDS)}).",
     f"- Sensitivity (c): N = {len(PLUS)} = 68 + {len(ADD)} add-back subjects passing QC "
     f"({', '.join(addback_ok) if addback_ok else 'none'}). Add-back QC: `addback_session_qc.csv`.", ""]
excluded_ab = QC[QC["qc_flags"] != ""]
if len(excluded_ab):
    M.append("- Add-back sessions failing QC: " + "; ".join(
        f"{r['sub']}/{r['ses']} ({r['qc_flags']})" for _, r in excluded_ab.iterrows()))
    M.append("")

sec_titles = {
    "primary": "Primary analyses (plan item 5) with Bayes factors (item 6c)",
    "validation": "Validation check (item 6a): Pain > No_Pain against 0, by session type",
    "hc3": "Sensitivity (a): HC3 standard errors",
    "no_sleepers": "Sensitivity (b): excluding subjects who reported sleeping during HANDS",
    "addback": "Sensitivity (c): adding the add-back subjects",
}
for sec in ("primary", "validation"):
    M += [f"## {sec_titles[sec]}", ""]
    for s, ver, rows in out:
        if s != sec:
            continue
        M += [f"### {dict(VERS)[ver]}", ""] + table(rows, show_bf=(sec == "primary")) + [""]
    if sec == "primary":
        M += ["BF01 > 1 favours the null. E1: JZS, Cauchy r = 0.707 (Rouder et al. 2009); "
              "H1 and E2: BIC approximation (Wagenmakers 2007). H2 and E3 use behavioral ratings and are "
              "identical in both versions.", ""]
        for s, ver, rows in out:
            if s == sec:
                e1 = [r for r in rows if r["key"] == "E1"][0]
                M.append(f"- JZS cross-check ({ver}): BF01 by g-integral = {e1['bf01']:.4f}; "
                         f"by noncentral-t × Cauchy integral = {e1['bf01_check']:.4f}.")
        M.append("")
M += ["## Manipulation check (item 6b): in-scanner KSS", ""] + table([kss_row]) + [
      "", f"Mean KSS: deprived {kss_row['mean_dep']:.2f}, rested {kss_row['mean_rest']:.2f}; "
      f"n = {kss_row['n']} complete pairs (missing: {kss_row['missing']}). Independent of the GLM, so reported once.", ""]
if args.real and dk.std(ddof=1) == 0:
    M += ["**Not computable.** Every difference is exactly 0, so t, p and d are undefined. Every "
          "`*_task-sleepiness_events.tsv` in the dataset with ratings (160 files) has the same `KSS_rating` "
          "sequence, 5, 6, 7, 7, in both sessions, so the column appears to be a placeholder in the BIDS "
          "release. The plan (6b, Addendum A1) names this column only, so no other KSS source was used here; "
          "see the Addendum B row below.", ""]
M += ["### Deviation per Addendum B: sourcedata `KSS.txt` ratings", "",
      "Deviation from the original plan (6b, A1), decided and written in `docs/analysis_plan_v2.md` Addendum B "
      "(2026-10-25) before this result was computed. Source: "
      "`sourcedata/PresentationLogFiles/<id>_<s>_<date>_Presentationlogfiles/KSS.txt`, the 4 ratings of the "
      "in-scanner sleepiness run, mean per session; rested/deprived by `Sl_cond`. Two-sided paired t, "
      "Cohen's d = mean difference / SD of differences. Mapping audit: `kss_source_audit.csv`.", ""] + \
     table([kssB_row]) + [
      "", f"n = {kssB_row['n']} complete pairs (missing: {kssB_row['missing']}). Mean KSS (SD): deprived "
      f"{kssB_row['mean_dep']:.2f} ({kssB_row['sd_dep']:.2f}), rested {kssB_row['mean_rest']:.2f} "
      f"({kssB_row['sd_rest']:.2f}); higher = sleepier (1–9 scale).", ""]
for sec in ("hc3", "no_sleepers", "addback"):
    M += [f"## {sec_titles[sec]}", ""]
    for s, ver, rows in out:
        if s == sec:
            M += [f"### {dict(VERS)[ver]}", ""] + table(rows) + [""]

M += ["## Sensitivity (d): 2026-10-05 as-run vs v2", "",
      "As-run = the 2026-10-05 analysis, which deviated from the pre-specified plan (no motion confound EVs). "
      "Classical SEs, N = 68.", "",
      "| Analysis | As-run: est, p | v2 confirmatory: est, p | v2 secondary (PSC): est, p |", "|---|---|---|---|"]
prim = {ver: rows for s, ver, rows in out if s == "primary"}
for a, c_, p_ in zip(asrun, prim["conf"], prim["psc"]):
    M.append(f"| {a['analysis']} | {f(a['est'])}, p = {fp(a['p'])} | {f(c_['est'])}, p = {fp(c_['p'])} | "
             f"{f(p_['est'])}, p = {fp(p_['p'])} |")
M.append("")

name = "RESULTS_v2.md" if args.real else "RESULTS_v2_nullcheck.md"
open(f"{R}/{name}", "w").write("\n".join(M) + "\n")
flat = [dict(section=s, version=v, **r) for s, v, rows in out for r in rows] + \
       [dict(section="asrun", version="asrun", **r) for r in asrun] + [dict(section="kss", version="-", **kss_row),
        dict(section="kss_addendumB_deviation", version="-", **kssB_row)]
pd.DataFrame(flat).to_csv(f"{R}/{name.replace('.md', '.csv')}", index=False)
print(f"Wrote {R}/{name}")
