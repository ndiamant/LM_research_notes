"""Figure: equal-weight multi-region descent, per-window relative change in held-out loss
(train windows in the gradient vs unseen val windows), R = 8, three estimators.
Usage: python fig_transfer.py PILOT_DIR OUT.png"""
import json
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

pilot, out = sys.argv[1:]
runs = [("REINFORCE (η = 1)", "multidesc_pm_score_eta1_r8"), ("pathwise (all 16 steps)", "multidesc_pm_pw_kall_r8"),
        ("weighted FM", "multidesc_pm_fm_r8")]
col = {"train": "#257de0", "val": "#f47230"}
lab = {"train": "train windows (16, in the gradient)", "val": "val windows (8, unseen)"}
keys = [("grad_0.01", "step α = 0.01"), ("grad_0.03", "step α = 0.03"), ("random_0.03", "random direction, α = 0.03")]
lo, hi = -0.6, 0.9
fig, axes = plt.subplots(1, 3, figsize=(11, 3.2), sharey=True)
rng = np.random.default_rng(0)
for ax, (key, title) in zip(axes, keys):
    for i, (name, d) in enumerate(runs):
        md = json.load(open(f"{pilot}/{d}/snr.json"))[0]["multi_descent"]
        base, delta, roles = np.array(md["base"]), np.array(md[key]), np.array(md["roles"])
        rel = delta / base
        for j, role in enumerate(("train", "val")):
            m = roles == role
            y = i + (0.15 if role == "train" else -0.15)
            x = np.clip(rel[m], lo, hi)
            ax.scatter(x, y + rng.uniform(-0.06, 0.06, m.sum()), s=14, color=col[role], alpha=0.7,
                       edgecolor="white", linewidth=0.5, label=lab[role] if (i == 0 and ax is axes[0]) else None,
                       zorder=3)
            med = np.median(rel[m])
            ax.plot([med, med], [y - 0.11, y + 0.11], color="#222222", lw=2, zorder=4,
                    label="median" if (i == 0 and j == 0 and ax is axes[0]) else None)
    ax.axvline(0, color="#666666", lw=0.8, zorder=1)
    ax.set_xlim(lo - 0.03, hi + 0.03)
    ax.set_title(title, fontsize=10, loc="left")
    ax.set_xlabel("relative change in held-out loss\n(< 0 is better; clipped to [−0.6, 0.9])", fontsize=8.5)
    ax.grid(axis="x", color="#e5e5e5", lw=0.6)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(labelsize=8.5)
axes[0].set_yticks(range(len(runs)), [r[0] for r in runs], fontsize=9)
axes[0].invert_yaxis()
fig.legend(loc="lower center", ncol=3, frameon=False, fontsize=8.5, bbox_to_anchor=(0.55, -0.04))
fig.tight_layout(rect=(0, 0.07, 1, 1))
tmp = out + ".tmp.png"
fig.savefig(tmp, dpi=120)
Image.open(tmp).convert("RGB").quantize(256).save(out, optimize=True)
import os

os.remove(tmp)
