"""pvt_parse.py -- PVT events parser per docs/pvt_hypotheses.md: strip every \\r, split on LF only."""
import glob
import os

import numpy as np

DS = os.environ.get("DATA_DIR", os.path.expanduser("~/ds000201-full"))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.environ.get("RESULTS_DIR", f"{REPO}/results")


def read_pvt(path):
    """Return (onsets, rts) as float arrays, one entry per trial; rt is NaN when missing."""
    text = open(path, "rb").read().decode("ascii").replace("\r", "")
    lines = [l for l in text.split("\n") if l != ""]
    if lines[0].split("\t") != ["onset", "duration", "response_time"]:
        raise SystemExit(f"{path}: unexpected header -- stop and ask")
    on, rt = [], []
    for l in lines[1:]:
        f = l.split("\t")
        if len(f) != 3:
            raise SystemExit(f"{path}: line with {len(f)} fields -- stop and ask")
        try:
            on.append(float(f[0]))
        except ValueError:
            raise SystemExit(f"{path}: non-numeric onset -- stop and ask")
        try:
            rt.append(float(f[2]))
        except ValueError:
            rt.append(np.nan)
    return np.array(on), np.array(rt)


def all_files():
    out = {}
    for f in sorted(glob.glob(f"{DS}/sub-*/ses-*/beh/*_task-PVT_events.tsv")):
        sub, ses = f.split("/")[-4], f.split("/")[-3]
        out[(sub, ses)] = f
    return out
