#!/usr/bin/env python3
"""pvt_units_check.py -- docs/pvt_hypotheses.md units rule: median of ALL non-missing response_time values pooled
over all 171 files, before exclusions, conditions not separated. Prints only the pooled median,
the trial counts and the parser checks."""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pvt_parse import all_files, read_pvt

files = all_files()
pooled, n_trials, n_missing = [], 0, 0
for path in files.values():
    _, rt = read_pvt(path)
    n_trials += len(rt)
    n_missing += int(np.isnan(rt).sum())
    pooled.append(rt[~np.isnan(rt)])
med = float(np.median(np.concatenate(pooled)))
unit = "seconds" if 0.1 <= med <= 2 else "milliseconds" if 100 <= med <= 2000 else "STOP"
print(f"files={len(files)} trials={n_trials} missing_rt={n_missing} pooled_median={med:g} decision={unit}")
