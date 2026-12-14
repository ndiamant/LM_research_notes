"""Figure: which kernel carries CRE-pair coupling with the least noise (diag_val_donor.tsv).
Usage: python fig_kernels.py DIAG.tsv OUT.png"""
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image

df = pd.read_csv(sys.argv[1], sep="\t")
names = {"tanimoto_res": "soft Tanimoto (residuals)", "pair_energy_res": "pair-energy (residuals)",
         "energy_res": "energy (residuals)", "rbf_res": "RBF (residuals)", "energy_raw": "energy (raw shares)",
         "tanimoto_raw": "soft Tanimoto (raw shares)", "quad_res": "quadratic (residuals)",
         "pair_prod_res": "pair-product (residuals)"}
z = lambda v: v.mean() / (v.std(ddof=1) / np.sqrt(len(v)))
rows = []
for k, t in df.groupby("kernel"):
    rows.append(dict(kernel=k, t1=z(t.t1), t2=z(t.t2), cpl=t.coef_coupling.mean(),
                     cpl_se=t.coef_coupling.std(ddof=1) / np.sqrt(len(t))))
s = pd.DataFrame(rows).sort_values("cpl")
y = np.arange(len(s))
BLUE, ORANGE, INK, INK2, GRID = "#257de0", "#f47230", "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK, "font.family": "DejaVu Sans"})
fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4.4), sharey=True, gridspec_kw={"width_ratios": [1.2, 1]})
for ax in (a, b):
    ax.grid(axis="x", color=GRID, lw=0.8); ax.set_axisbelow(True)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
a.axvline(0, color=INK2, lw=0.8)
a.scatter(s.t1, y + 0.12, s=42, color=BLUE, edgecolor="white", lw=1.5, zorder=3, label="T1: observed coupling vs shuffled (target halves)")
a.scatter(s.t2, y - 0.12, s=42, color=ORANGE, edgecolor="white", lw=1.5, zorder=3, label="T2: model coupling vs shuffled, against observed")
a.set_yticks(y, [names[k] for k in s.kernel]); a.set_xlabel("z over 1,000 windows")
a.set_title("Is the coupling visible to the kernel?", loc="left", color=INK, fontsize=11)
a.legend(loc="upper center", bbox_to_anchor=(0.45, -0.17), frameon=False, fontsize=8.5, ncol=1)
b.axvline(0, color=INK2, lw=0.8)
b.errorbar(s.cpl, y, xerr=1.96 * s.cpl_se, fmt="o", ms=6.5, color=BLUE, mec="white", mew=1.5, ecolor=BLUE, elinewidth=1.5, capsize=0, zorder=3)
for xi, yi in zip(s.cpl, y):
    b.text(xi + 0.012, yi + 0.18, f"{xi:.2f}", fontsize=8.5, color=INK2)
b.set_xlabel("correlation between target halves")
b.set_title("Reproducibility of the coupling part\nof each read's kCGM coefficient", loc="left", color=INK, fontsize=11)
fig.tight_layout()
fig.savefig(sys.argv[2], dpi=130, facecolor="white")
im = Image.open(sys.argv[2]).convert("RGB").quantize(256); im.save(sys.argv[2], optimize=True)
