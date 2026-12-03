"""Figures for the covariation-decline research note (2026-12-02)."""
import glob, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from PIL import Image
D = os.environ["SCRATCH"] + "/smfnet_figwig/residual"
OUT = os.environ["SCRATCH"] + "/smfnet_figwig/note_figs"
RES, ALL = "covariation_residual_corr_of_corr_pearson", "covariation_residual_corr_of_corr_pearson_all_reads"
med = lambda n, c: pd.read_csv(f"{D}/{n}/metrics.tsv", sep="\t")[c].median()
EP = (24, 49, 74, 99, 199, 299, 399)
RUNS = {"original (cosine LR to ~1%)": ("2kb_val_e{}", "#0072B2"), "A: LR floor 85%": ("lrfloor085_val_e{}", "#E69F00"),
        "B: linear schedule, weight cap 10": ("linear_w10_val_e{}", "#009E73")}
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})

fig, axes = plt.subplots(1, 2, figsize=(8, 3.2), dpi=120, sharex=True)
for label, (pat, col) in RUNS.items():
    x = [e + 1 for e in EP]
    for ax, c in zip(axes, (RES, ALL)):
        ax.plot(x, [med(pat.format(e), c) for e in EP], color=col, lw=2, marker="o", ms=4, label=label)
axes[0].set_title("matched reads (as first reported)", fontsize=9)
axes[1].set_title("all 1,024 model reads (pattern only)", fontsize=9)
for ax in axes:
    ax.set_xlabel("epoch"); ax.grid(axis="y", color="#ddd", lw=0.6)
axes[0].set_ylabel("residual corr-of-corr (median, val)")
axes[0].legend(frameon=False, fontsize=7.5, loc="lower left")
fig.tight_layout(); fig.savefig(f"{OUT}/epoch_scan_matched_vs_all_reads.png")

rows = []
for d in sorted(glob.glob(f"{D}/*/metrics.tsv")):
    n = d.split("/")[-2]
    if "train" in n or n.startswith(("centres", "cropped", "smoke")) or "donor" in n: continue
    t = pd.read_csv(d, sep="\t")
    rows.append((n, t.run_length_zeros_mean_model.median(), t[RES].median(), t[ALL].median()))
r = pd.DataFrame(rows, columns=["name", "rl0", "res", "all"])
avg = r.name.str.startswith("avg_A")
fig, ax = plt.subplots(figsize=(4.2, 3.2), dpi=120)
ax.axvline(2.964, color="#888", lw=1, ls="--"); ax.text(2.975, r.res.min(), "observed", color="#555", fontsize=7.5, rotation=90, va="bottom")
ax.axhline(0.1882, color="#888", lw=1, ls=":"); ax.text(2.72, 0.1892, "pseudo-replicate", color="#555", fontsize=7.5)
ax.scatter(r.rl0[~avg], r.res[~avg], s=22, color="#0072B2", edgecolor="white", lw=0.6, label="checkpoints, samplers")
ax.scatter(r.rl0[avg], r.res[avg], s=30, color="#CC79A7", edgecolor="white", lw=0.6, label="run A checkpoint averages")
ax.set_xlabel("mean accessible run length in samples (sites)"); ax.set_ylabel("matched residual corr-of-corr")
ax.legend(frameon=False, fontsize=7.5, loc="lower right"); ax.grid(color="#eee", lw=0.6)
fig.tight_layout(); fig.savefig(f"{OUT}/corr_of_corr_vs_run_length.png")
for f in ("epoch_scan_matched_vs_all_reads.png", "corr_of_corr_vs_run_length.png"):
    p = f"{OUT}/{f}"; Image.open(p).convert("RGB").quantize(256).save(p, optimize=True); print(f, os.path.getsize(p))
