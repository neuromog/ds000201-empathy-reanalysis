#!/usr/bin/env python3
"""run_phase4_deltas.py -- Phase 4: QC/exclusions, then within-subject deltas.

Run with FSL's bundled Python (has pandas):
    $FSLDIR/bin/python3 run_phase4_deltas.py

Order is deliberate. QC and exclusions are computed FIRST, from QC data only
(motion, signal dropout, registration, pipeline status), before any outcome
value is touched, per the pre-registered analysis plan.

Verified facts this relies on (checked against the dataset, 2026-10-04):
  - Sl_cond (participants.json): 1 = sleep deprivation before the FIRST
    session, 2 = before the SECOND. NOT SleepDeprivedSession1/2, which are
    the experimenter's GUESSES (blinding check) -- never use those.
  - participants.tsv session numbering == BIDS ses-1/ses-2 folders: ses-1 is
    dated before ses-2 for 71/71 subjects, and Early/Late TestTimeType labels
    match each folder's real clock time for 15/15 subjects whose times differ.
    The date-order check is re-run below as a guard.
  - participants.tsv uses comma decimal separators ("1,285714286").

Outputs (in results/):
  phase4_session_qc.csv    one row per subject-session, QC only, no outcomes
  phase4_subject_table.csv one row per subject: covariates, exclusion status,
                           deltas (deprived minus rested)
"""
import csv
import os

import numpy as np
import pandas as pd

HOME = os.path.expanduser("~")
DS = os.environ.get("DATA_DIR", f"{HOME}/ds000201-full")
PF = os.environ.get("PREPROC_DIR", f"{HOME}/preproc-final")
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.environ.get("RESULTS_DIR", f"{REPO}/results")

# Locked thresholds (pre-registered)
SIGNAL_RATIO_MIN = 0.70
MEAN_FD_MAX = 0.5
BBR_VISUAL_CHECK = 0.80

# ---------------------------------------------------------------- subjects
inv = pd.read_csv(f"{RES}/phase0_inventory.csv")
subjects = inv.loc[(inv["ses-1_complete"]) & (inv["ses-2_complete"]), "sub"].tolist()
P = pd.read_csv(f"{DS}/participants.tsv", sep="\t", dtype=str).set_index("participant_id")


def num(x):
    return float(str(x).replace(",", "."))


def hands_acq_time(sub, ses):
    with open(f"{DS}/{sub}/{ses}/{sub}_{ses}_scans.tsv") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if "task-hands_bold" in r["filename"]:
                return r["acq_time"]
    return None


# Guard: session folders must be in chronological order, or Sl_cond's
# "first/second session" would not map onto ses-1/ses-2.
bad_order = [s for s in subjects if not hands_acq_time(s, "ses-1") < hands_acq_time(s, "ses-2")]
if bad_order:
    raise SystemExit(f"ses-1 not before ses-2 for {bad_order} -- session mapping unsafe, stopping.")

# ---------------------------------------------------------------- QC per session
roi = pd.read_csv(f"{RES}/phase3_roi_values.csv")


def mean_fd(par_path):
    """Power et al. 2012: sum of |frame-to-frame differences|, rotations
    (cols 1-3, radians) converted to mm on a 50 mm sphere, translations
    (cols 4-6) in mm."""
    p = np.loadtxt(par_path)
    d = np.abs(np.diff(p, axis=0))
    return float((50 * d[:, :3].sum(axis=1) + d[:, 3:].sum(axis=1)).mean())


def bbr(sesdir):
    path = f"{sesdir}/bbr_cost_comparison.txt"
    if not os.path.exists(path):
        return np.nan, None
    line = open(path).readline()
    fields = dict(tok.split("=") for tok in line.replace("BBR cost:", "").split())
    winner = fields["winner"]
    cost = float(fields["uncorrected" if winner == "UNCORRECTED" else "corrected"])
    return cost, winner


decisions_path = f"{RES}/qc_visual_decisions.csv"
decisions = (pd.read_csv(decisions_path).set_index(["sub", "ses"])["decision"].to_dict()
             if os.path.exists(decisions_path) else {})

qc_rows = []
for sub in subjects:
    for ses in ("ses-1", "ses-2"):
        d = f"{PF}/{sub}/{ses}"
        done = os.path.exists(f"{d}/glm.feat/stats/cope1.nii.gz")
        r = roi[(roi["sub"] == sub) & (roi["ses"] == ses)].set_index("roi")
        cost, winner = bbr(d)
        row = {
            "sub": sub, "ses": ses,
            "pipeline_complete": done,
            "mean_fd_mm": round(mean_fd(f"{d}/hands_mcf.par"), 4) if os.path.exists(f"{d}/hands_mcf.par") else np.nan,
            "signal_ratio_ant_insula": r.loc["ant_insula", "signal_ratio"] if "ant_insula" in r.index else np.nan,
            "signal_ratio_amcc": r.loc["amcc", "signal_ratio"] if "amcc" in r.index else np.nan,
            "bbr_cost_chosen": cost, "bbr_winner": winner,
        }
        flags = []
        if not done:
            flags.append("pipeline_incomplete")
        if row["mean_fd_mm"] > MEAN_FD_MAX:
            flags.append("motion")
        if min(row["signal_ratio_ant_insula"], row["signal_ratio_amcc"]) < SIGNAL_RATIO_MIN:
            flags.append("signal_dropout")
        if cost > BBR_VISUAL_CHECK:
            dec = decisions.get((sub, ses))
            if dec == "exclude":
                flags.append("registration_failure")
            elif dec != "retain":
                flags.append("visual_check_PENDING")
        row["qc_flags"] = ";".join(flags)
        qc_rows.append(row)

qc = pd.DataFrame(qc_rows)
qc.to_csv(f"{RES}/phase4_session_qc.csv", index=False)

# ---------------------------------------------------------------- exclusions (subject level)
# H1 needs both sessions, so any flag in either session excludes the subject.
subj_flags = qc.groupby("sub")["qc_flags"].apply(lambda f: ";".join(sorted({x for s in f for x in s.split(";") if x})))

# ---------------------------------------------------------------- deltas
def pain_unpleasantness(sub, ses):
    ev = pd.read_csv(f"{DS}/{sub}/{ses}/func/{sub}_{ses}_task-hands_events.tsv", sep="\t", dtype=str)
    pain = ev[(ev["event_type"] == "Rate") & (ev["condition"] == "Pain")]
    vals = pd.to_numeric(pain["unpleasantness_rating"], errors="coerce").dropna()
    return float(vals.mean())


out = []
for sub in subjects:
    p = P.loc[sub]
    sl = int(p["Sl_cond"])
    dep, rest = (("ses-1", "ses-2") if sl == 1 else ("ses-2", "ses-1"))
    tt = {"ses-1": p["TestTimeType_1"], "ses-2": p["TestTimeType_2"]}
    row = {
        "sub": sub, "AgeGroup": p["AgeGroup"], "IRI_PD": num(p["IRI_PD"]), "Sl_cond": sl,
        "deprived_ses": dep, "rested_ses": rest,
        "TestTime_deprived": tt[dep], "TestTime_rested": tt[rest],
        # Change in scan time-of-day, deprived minus rested (Late=1, Early=0):
        # -1, 0 or +1.
        "dTestTime": int(tt[dep] == "Late") - int(tt[rest] == "Late"),
        "qc_flags": subj_flags.get(sub, ""),
    }
    flags = row["qc_flags"]
    row["status"] = ("PENDING" if "PENDING" in flags or "pipeline_incomplete" in flags
                     else "excluded" if flags else "included")
    for name in ("combined", "ant_insula", "amcc"):
        v = roi[(roi["sub"] == sub) & (roi["roi"] == name)].set_index("ses")["mean_cope"]
        row[f"delta_neural_{name}"] = (v[dep] - v[rest]) if {dep, rest} <= set(v.index) else np.nan
    row["delta_unpleasantness"] = pain_unpleasantness(sub, dep) - pain_unpleasantness(sub, rest)
    out.append(row)

table = pd.DataFrame(out)
table.to_csv(f"{RES}/phase4_subject_table.csv", index=False)

# ---------------------------------------------------------------- report (QC + validity only, no outcome statistics)
print(f"Subjects: {len(table)}  ->  " + ", ".join(f"{k}: {v}" for k, v in table["status"].value_counts().items()))
print("\nStatus by AgeGroup:")
print(pd.crosstab(table["status"], table["AgeGroup"]).to_string())
for rule in ("motion", "signal_dropout", "registration_failure", "visual_check_PENDING", "pipeline_incomplete"):
    hit = table[table["qc_flags"].str.contains(rule)]
    if len(hit):
        print(f"\n{rule}: {len(hit)} subject(s) -- " + ", ".join(hit["sub"]) +
              f"  | by AgeGroup: {hit['AgeGroup'].value_counts().to_dict()}")
done = table[table["status"] != "PENDING"]
print(f"\nValidity: deltas missing for {done['delta_neural_combined'].isna().sum()} of {len(done)} finished subjects "
      f"(neural), {done['delta_unpleasantness'].isna().sum()} (behavioral)")
print(f"Wrote {RES}/phase4_session_qc.csv and {RES}/phase4_subject_table.csv")
