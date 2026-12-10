"""Figure: sampled CRE-pair Spearman (masked and flow, 16 kb e25) by subset, train vs val chromosomes,
with the split-half ceilings (noise-free, and a perfect model scored from 512 sampled reads).
Same statistics as pairs_compare.py; 95% bootstrap intervals over pairs (1,000 resamples).
Usage: python make_fig.py OUT.png"""

import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

R = "/scratch/users/diamant/smfnet_figwig"
SETS = {"Train (chr12, chr18)": f"{R}/eval16_pairs_train/long16_pairs_pairs_{{}}_e25.tsv",
        "Val (chr8, chr20)": f"{R}/eval16_pairs/long16_pairs_pairs_{{}}_e25.tsv"}
MODELS = {"masked": "#257de0", "flow": "#f47230"}
N_READS = 512
sp = lambda x, y: stats.spearmanr(x, y)[0]  # noqa: E731


def subsets(t):
    return {"all": t.index == t.index, "≥75 mol.": t.n_molecules >= 75,
            "2–5 kb": (t.distance >= 2000) & (t.distance < 5000),
            "5–10 kb": (t.distance >= 5000) & (t.distance < 10000),
            "10–15 kb": t.distance >= 10000}


def ceilings(t):
    h = t[["partial_r_half1", "partial_r_half2"]].dropna()
    rh = sp(h.partial_r_half1, h.partial_r_half2)
    rel = max(2 * rh / (1 + rh), 0)
    signal = rel * t.partial_r.var()
    rel_m = signal / (signal + 1 / (N_READS - 3)) if signal > 0 else 0
    return rel**0.5, (rel * rel_m) ** 0.5


fig, axes = plt.subplots(1, 2, figsize=(9, 3.6), sharey=True, dpi=130)
rng = np.random.default_rng(0)
for ax, (title, pattern) in zip(axes, SETS.items(), strict=True):
    tabs = {m: pd.read_csv(pattern.format(m), sep="\t", index_col=0) for m in MODELS}
    for g, (name, k) in enumerate(subsets(tabs["masked"]).items()):
        c0, c512 = ceilings(tabs["masked"][k])
        ax.hlines(c0, g - 0.32, g + 0.32, color="#c4c4c4", lw=2)
        ax.hlines(c512, g - 0.32, g + 0.32, color="#666666", lw=2)
        for j, (m, color) in enumerate(MODELS.items()):
            t = tabs[m][k]
            x, o = t.sampled_partial_r.values, t.partial_r.values
            boots = [sp(x[i], o[i]) for i in (rng.integers(0, len(x), len(x)) for _ in range(1000))]
            lo, hi = np.percentile(boots, [2.5, 97.5])
            xpos = g + (j - 0.5) * 0.3
            ax.vlines(xpos, lo, hi, color=color, lw=2)
            ax.plot(xpos, sp(x, o), "o", ms=8, color=color, mec="white", mew=2,
                    label=m if g == 0 else None)
        ax.text(g, -0.17, f"n={k.sum():,}", ha="center", fontsize=7.5, color="#666666")
    ax.set_xticks(range(5), list(subsets(tabs["masked"]).keys()), fontsize=8.5)
    ax.set_title(title, fontsize=10, color="#191919")
    ax.axhline(0, color="#e7e7e7", lw=1, zorder=0)
    ax.set_ylim(-0.2, 0.6)
    ax.grid(axis="y", color="#e7e7e7", lw=0.6)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#c4c4c4")
    ax.tick_params(colors="#666666")
axes[0].set_ylabel("Spearman, sampled vs observed\npair partial r", fontsize=9, color="#191919")
h, lab = axes[0].get_legend_handles_labels()
h += [plt.Line2D([], [], color="#666666", lw=2), plt.Line2D([], [], color="#c4c4c4", lw=2)]
lab += ["ceiling, perfect model at 512 reads", "ceiling, noise-free"]
fig.legend(h, lab, loc="upper center", ncol=4, frameon=False, fontsize=8.5, bbox_to_anchor=(0.5, 1.02))
fig.tight_layout(rect=(0, 0, 1, 0.92))
fig.savefig(sys.argv[1])
