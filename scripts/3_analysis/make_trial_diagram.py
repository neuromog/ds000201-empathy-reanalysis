import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle, FancyArrowPatch

plt.rcParams.update({"font.family": "serif",
                     "font.serif": ["Times New Roman", "Times", "Liberation Serif", "DejaVu Serif"],
                     "font.size": 9})

screens = [("Fixation cross", "4.0–6.0 s (jittered)", "fix"),
           ("Photograph", "3.5 s", "photo"),
           ("Blank screen", "2.0 s", "blank"),
           ("Unpleasantness rating", "self-paced", "rate")]
W, H, gap = 1.9, 1.4, 0.45
fig, ax = plt.subplots(figsize=(6.5, 2.05))
ax.set_xlim(-0.05, 4 * W + 3 * gap + 0.05)
ax.set_ylim(-0.85, H + 0.05)
ax.set_aspect("equal")
ax.axis("off")
for i, (title, dur, kind) in enumerate(screens):
    x0 = i * (W + gap)
    ax.add_patch(FancyBboxPatch((x0, 0), W, H, boxstyle="round,pad=0,rounding_size=0.06",
                                facecolor="#1a1a1a", edgecolor="black", linewidth=0.8))
    cx, cy = x0 + W / 2, H / 2
    if kind == "fix":
        ax.text(cx, cy, "+", color="white", ha="center", va="center", fontsize=18)
    elif kind == "photo":
        ax.add_patch(Rectangle((x0 + 0.18, 0.22), W - 0.36, H - 0.44, facecolor="#7f7f7f", edgecolor="white", linewidth=0.6))
        ax.text(cx, cy + 0.13, "Hand: needle (Pain)", color="white", ha="center", va="center", fontsize=6.5)
        ax.text(cx, cy - 0.13, "or swab (No Pain)", color="white", ha="center", va="center", fontsize=6.5)
    elif kind == "rate":
        ax.text(cx, H - 0.33, "Unpleasantness", color="white", ha="center", va="center", fontsize=7)
        ax.plot([x0 + 0.25, x0 + W - 0.25], [cy - 0.12, cy - 0.12], color="white", linewidth=1.0)
        ax.plot([x0 + 1.15] * 2, [cy - 0.24, cy], color="#ff7f0e", linewidth=1.6)
        ax.text(x0 + 0.25, cy - 0.38, "0", color="white", ha="center", va="center", fontsize=6.5)
        ax.text(x0 + W - 0.25, cy - 0.38, "100", color="white", ha="center", va="center", fontsize=6.5)
    ax.text(cx, -0.12, title, ha="center", va="top", fontsize=8.5)
    ax.text(cx, -0.42, dur, ha="center", va="top", fontsize=8.5, style="italic" if kind == "rate" else "normal")
    if i < 3:
        ax.add_patch(FancyArrowPatch((x0 + W + 0.05, cy), (x0 + W + gap - 0.05, cy),
                                     arrowstyle="-|>", mutation_scale=9, linewidth=0.9, color="black"))
fig.savefig("Figure1_trial_diagram.png", dpi=300, bbox_inches="tight", pad_inches=0.03)
print("saved")
