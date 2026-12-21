#!/usr/bin/env python3
"""kss_source_audit.py -- structure-only audit of the sourcedata KSS files (Addendum B).

For every sourcedata/PresentationLogFiles/<id>_<ses>_<date>_Presentationlogfiles folder:
  - folder date vs the BIDS sleepiness acq_time date in <sub>_<ses>_scans.tsv
  - number of ratings in KSS.txt
  - response times rebuilt from Sleepiness_sce.log (first code-2 response after each
    120 s fixation ends) vs response_time in the BIDS sleepiness events.tsv
Also: how many distinct KSS_rating sequences exist in the BIDS events files vs KSS.txt.
Does NOT read Sl_cond and does NOT compare sessions by sleep condition.
Writes results/kss_source_audit.csv.
"""
import glob
import os

import pandas as pd

DS = os.environ.get("DATA_DIR", os.path.expanduser("~/ds000201-full"))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.environ.get("RESULTS_DIR", f"{REPO}/results")
SRC = f"{DS}/sourcedata/PresentationLogFiles"


def kss_txt(path):
    lines = [l.strip() for l in open(path, encoding="latin-1").read().splitlines()]
    return [int(l) for l in lines[1:] if l.isdigit()]


def log_rts(path):
    rows = [l.split("\t") for l in open(path, encoding="latin-1").read().splitlines()]
    rows = [r for r in rows if len(r) > 4 and r[1] in ("Picture", "Response")]
    rts, end = [], None
    for r in rows:
        if r[1] == "Picture" and r[2] == "ITI":
            end = int(r[3]) + int(r[6])          # start + duration, 0.1 ms units
        elif r[1] == "Response" and r[2] == "2" and end is not None:
            rts.append((int(r[3]) - end) / 10000)
            end = None
    return rts


rows = []
for d in sorted(glob.glob(f"{SRC}/*_Presentationlogfiles")):
    sid, ses_n, date = os.path.basename(d).split("_")[:3]
    sub, ses = f"sub-{sid}", f"ses-{ses_n}"
    r = dict(folder=os.path.basename(d), sub=sub, ses=ses, folder_date=date)
    st = f"{DS}/{sub}/{ses}/{sub}_{ses}_scans.tsv"
    if os.path.exists(st):
        s = pd.read_csv(st, sep="\t")
        hit = s[s["filename"].str.contains("task-sleepiness_bold")]
        r["bids_sleepiness_date"] = hit["acq_time"].iloc[0][:10].replace("-", "") if len(hit) else ""
        r["bids_any_date"] = s["acq_time"].iloc[0][:10].replace("-", "")
    r["has_kss_txt"] = os.path.exists(f"{d}/KSS.txt")
    r["n_kss_txt"] = len(kss_txt(f"{d}/KSS.txt")) if r["has_kss_txt"] else 0
    r["kss_txt_seq"] = " ".join(map(str, kss_txt(f"{d}/KSS.txt"))) if r["has_kss_txt"] else ""
    r["has_sleepiness_log"] = os.path.exists(f"{d}/Sleepiness_sce.log")
    ev = glob.glob(f"{DS}/{sub}/{ses}/func/*_task-sleepiness_events.tsv")
    if r["has_sleepiness_log"] and ev:
        e = pd.read_csv(ev[0], sep="\t")
        bids = pd.to_numeric(e.loc[e["trial_type"] == "Response", "response_time"], errors="coerce").dropna().tolist()
        lg = log_rts(f"{d}/Sleepiness_sce.log")
        r["n_rt_log"], r["n_rt_bids"] = len(lg), len(bids)
        k = min(len(lg), len(bids))
        r["max_abs_rt_diff_s"] = max(abs(a - b) for a, b in zip(lg[:k], bids[:k])) if k else None
    rows.append(r)

A = pd.DataFrame(rows)
A.to_csv(f"{RES}/kss_source_audit.csv", index=False)
print("folders:", len(A), " duplicates (sub,ses):", A.duplicated(["sub", "ses"]).sum())
print("folder date == BIDS sleepiness date:", (A["folder_date"] == A["bids_sleepiness_date"]).sum(),
      " no BIDS sleepiness run:", (A["bids_sleepiness_date"].fillna("") == "").sum())
print("folder date != BIDS date (where both exist):")
both = A[A["bids_sleepiness_date"].fillna("") != ""]
print(both[both["folder_date"] != both["bids_sleepiness_date"]][["folder", "bids_sleepiness_date"]].to_string())
print("KSS.txt rating counts:", A["n_kss_txt"].value_counts().to_dict())
print("distinct KSS.txt sequences:", A.loc[A["n_kss_txt"] > 0, "kss_txt_seq"].nunique())
m = A.dropna(subset=["max_abs_rt_diff_s"])
print("RT check sessions:", len(m), " count match:", (m["n_rt_log"] == m["n_rt_bids"]).sum(),
      " max |RT diff| s: median", round(m["max_abs_rt_diff_s"].median(), 4), "max", round(m["max_abs_rt_diff_s"].max(), 4))
print("RT diff > 0.01 s:")
print(m[m["max_abs_rt_diff_s"] > 0.01][["folder", "n_rt_log", "n_rt_bids", "max_abs_rt_diff_s"]].to_string())
print("no KSS.txt or not 4 ratings:")
print(A[A["n_kss_txt"] != 4][["folder", "n_kss_txt", "has_sleepiness_log"]].to_string())
