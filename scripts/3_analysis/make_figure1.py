#!/usr/bin/env python3
"""make_figure1.py -- Figure 1 for the report: validation check, Pain > No_Pain contrast by region and
session type (confirmatory version, unscaled units), means with 95% CIs, N = 68.
Values come straight from RESULTS_v2.csv (section 'validation', version 'conf'); nothing is recomputed.
Writes results/figures/Figure1_validation.png (300 dpi) and .pdf."""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.environ.get("RESULTS_DIR", f"{REPO}/results")
R = RES
os.makedirs(f"{R}/figures", exist_ok=True)
d = pd.read_csv(f"{R}/RESULTS_v2.csv")
v = d[(d.section == "validation") & (d.version == "conf")].set_index("key")
assert len(v) == 6 and (v.n == 68).all()

REGIONS = [("combined", "Combined ROI"), ("ant_insula", "Anterior insula"), ("amcc", "aMCC")]
SERIES = [("rest", "Rested", "#2a78d6", "o"), ("dep", "Sleep-deprived", "#eb6834", "s")]
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"

plt.rcParams.update({"font.family": "Arial", "font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
                     "xtick.color": INK, "ytick.color": MUTED})
fig, ax = plt.subplots(figsize=(5.2, 3.6))
ax.axhline(0, color=MUTED, lw=1, ls="--", zorder=1)
for j, (suffix, label, color, marker) in enumerate(SERIES):
    off = -0.13 if j == 0 else 0.13
    for i, (roi, _) in enumerate(REGIONS):
        r = v.loc[f"{roi}_{suffix}"]
        ax.errorbar(i + off, r.est, yerr=[[r.est - r.lo], [r.hi - r.est]], fmt=marker, color=color, ms=7,
                    mec="white", mew=1, elinewidth=2, capsize=0, zorder=3, label=label if i == 0 else None)
ax.set_xticks(range(len(REGIONS)), [lab for _, lab in REGIONS])
ax.set_xlim(-0.5, len(REGIONS) - 0.5)
ax.set_ylabel("Pain > No_Pain contrast (a.u.)")
ax.yaxis.grid(True, color=GRID, lw=0.8)
ax.set_axisbelow(True)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
ax.tick_params(axis="x", length=0)
ax.legend(frameon=False, loc="upper right", ncol=2, fontsize=9, handletextpad=0.3, columnspacing=1.2,
          bbox_to_anchor=(1, 1.12))
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(f"{R}/figures/Figure1_validation.{ext}", dpi=300, facecolor="white")
print(v[["est", "lo", "hi", "p"]].round(3).to_string())
