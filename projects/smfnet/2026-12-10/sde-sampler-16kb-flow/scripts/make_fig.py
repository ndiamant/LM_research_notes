"""Figure: flow e25 (16 kb) under the stochastic bridge sampler, by noise level eta (0 = ODE): left, the
read-mean SD ratio (sampled / observed, median over 1,000 val windows); right, the CRE-pair Spearman on
the pair-dense windows (3,494 pairs; 95% bootstrap over pairs). Masked e25 as a reference line.
Usage: python make_fig.py OUT.png"""

import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

S = os.environ["SCRATCH"] + "/smfnet_figwig"
ETAS = [0.0, 0.25, 0.5, 1.0]
FLOW, MASKED, INK, MUTED, GRID = "#f47230", "#257de0", "#191919", "#666666", "#e7e7e7"


def long16(eta):
    p = f"{S}/eval16_matched/long16_flow_e25.json" if eta == 0 else f"{S}/eval16_sde/long16_std_flow_e25_eta{eta}.json"
    return next(iter(json.load(open(p)).values()))["read_mean_sd_ratio_median"]


def pairs(eta):
    if eta == "masked":
        return pd.read_csv(f"{S}/eval16_pairs/long16_pairs_pairs_masked_e25.tsv", sep="\t", index_col=0)
    p = (f"{S}/eval16_pairs/long16_pairs_pairs_flow_e25.tsv" if eta == 0
         else f"{S}/eval16_sde/long16_pairs_flow_e25_eta{eta}_pairs_flow_e25_eta{eta}.tsv")
    return pd.read_csv(p, sep="\t", index_col=0)


rng = np.random.default_rng(0)


def spearman_ci(t):
    x, o = t.sampled_partial_r.values, t.partial_r.values
    boots = [stats.spearmanr(x[j], o[j])[0] for j in (rng.integers(0, len(x), len(x)) for _ in range(1000))]
    return stats.spearmanr(x, o)[0], *np.percentile(boots, [2.5, 97.5])


fig, (a, b) = plt.subplots(1, 2, figsize=(8, 3.2), dpi=130)
sd = [long16(e) for e in ETAS]
a.plot(ETAS, sd, "-o", color=FLOW, lw=2, ms=8, mec="white", mew=2, label="flow e25")
masked_sd = next(iter(json.load(open(f"{S}/eval16_matched/long16_masked_e25.json")).values()))["read_mean_sd_ratio_median"]
a.axhline(masked_sd, color=MASKED, lw=2, ls="--", label="masked e25")
a.axhline(1.0, color=MUTED, lw=1, label="observed")
a.set_ylim(0.6, 1.05)
a.set_ylabel("read-mean SD ratio\n(sampled / observed)", fontsize=9, color=INK)
a.set_title("Per-molecule level spread", fontsize=10, color=INK)
sp = [spearman_ci(pairs(e)) for e in ETAS]
b.vlines(ETAS, [s[1] for s in sp], [s[2] for s in sp], color=FLOW, lw=2)
b.plot(ETAS, [s[0] for s in sp], "-o", color=FLOW, lw=2, ms=8, mec="white", mew=2)
b.axhline(spearman_ci(pairs("masked"))[0], color=MASKED, lw=2, ls="--")
b.set_ylim(0, 0.25)
b.set_ylabel("Spearman, sampled vs\nobserved pair partial r", fontsize=9, color=INK)
b.set_title("CRE pairs (3,494, val)", fontsize=10, color=INK)
for ax in (a, b):
    ax.set_xticks(ETAS, ["0\n(ODE)", "0.25", "0.5", "1.0"], fontsize=8.5)
    ax.set_xlabel("sampler noise level η", fontsize=9, color=INK)
    ax.grid(axis="y", color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#c4c4c4")
    ax.tick_params(colors=MUTED)
h, lab = a.get_legend_handles_labels()
fig.legend(h, lab, loc="upper center", ncol=3, frameon=False, fontsize=8.5, bbox_to_anchor=(0.5, 1.02))
fig.tight_layout(rect=(0, 0, 1, 0.9))
fig.savefig(sys.argv[1])
