"""Make density-colored scatter plots of GM12878 scATAC accessibility vs
b_m-controlled Fiber-seq accessibility (chr8 + chr20, +-250 bp) in $SCRATCH.
"""

from __future__ import annotations

import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LogNorm
from scipy import stats
from scipy.ndimage import gaussian_filter

IN_DIR = Path("/home/users/diamant/.gemini/antigravity-cli/brain/2894ea4b-b31f-4e49-8915-a562f8659c48/scratch/scatac_fs_out")
OUT_BASE = Path("/scratch/users/diamant/smfnet_figwig/long_range/scatac/scatac_vs_bm_fiberseq_density")

el = pd.read_csv(IN_DIR / "elements_chr8_chr20_hw250.tsv", sep="\t")
pdf = pd.read_csv(IN_DIR / "pairs_chr8_chr20_bm_comparison.tsv", sep="\t")


def density_scatter(
    ax: plt.Axes,
    x: np.ndarray,
    y: np.ndarray,
    *,
    y_log: bool = False,
    bins: int = 160,
    sigma: float = 1.8,
    s: float = 6.0,
    cmap: str = "viridis",
) -> matplotlib.collections.PathCollection:
    """Scatter plot with points colored by smoothed 2D histogram density, densest on top."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    ok = np.isfinite(x) & np.isfinite(y)
    if y_log:
        ok &= y > 0
    x, y = x[ok], y[ok]

    yt = np.log10(y) if y_log else y
    x_lo, x_hi = np.percentile(x, [0.1, 99.9])
    y_lo, y_hi = np.percentile(yt, [0.1, 99.9])
    x_pad = 0.03 * (x_hi - x_lo + 1e-12)
    y_pad = 0.03 * (y_hi - y_lo + 1e-12)

    H, xe, ye = np.histogram2d(
        x, yt, bins=bins, range=[[x_lo - x_pad, x_hi + x_pad], [y_lo - y_pad, y_hi + y_pad]]
    )
    H = gaussian_filter(H, sigma=sigma)

    ix = np.clip(np.searchsorted(xe, x, side="right") - 1, 0, bins - 1)
    iy = np.clip(np.searchsorted(ye, yt, side="right") - 1, 0, bins - 1)
    z = H[ix, iy]
    z = np.maximum(z, 1e-3)

    order = np.argsort(z)
    sc = ax.scatter(
        x[order],
        y[order],
        c=z[order],
        s=s,
        cmap=cmap,
        norm=LogNorm(vmin=max(np.percentile(z, 1), 1e-2), vmax=z.max()),
        edgecolors="none",
        alpha=0.88,
        rasterized=True,
    )
    return sc


def overlay_binned_trend(
    ax: plt.Axes,
    x: np.ndarray,
    y: np.ndarray,
    n_bins: int = 16,
    color: str = "#d62728",
    label: str = "Binned median (IQR)",
) -> None:
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    q = pd.qcut(x, q=n_bins, duplicates="drop")
    g = pd.DataFrame({"x": x, "y": y, "q": q}).groupby("q", observed=True)
    xm = g["x"].median().to_numpy()
    ym = g["y"].median().to_numpy()
    y25 = g["y"].quantile(0.25).to_numpy()
    y75 = g["y"].quantile(0.75).to_numpy()
    ax.fill_between(xm, y25, y75, color=color, alpha=0.18, lw=0)
    ax.plot(xm, ym, color=color, lw=2.1, label=label)


fig, axes = plt.subplots(2, 2, figsize=(12.2, 10.2), dpi=160)
fig.suptitle(
    "GM12878 scATAC vs $b_m$-Controlled Fiber-seq Accessibility (chr8 + chr20, ±250 bp)",
    fontsize=13,
    fontweight="bold",
    y=0.985,
)

# Panel A: p(b_m=0) vs scATAC mean (log y)
ax = axes[0, 0]
xA = el["p_b0_fix1"].to_numpy()
yA = el["scatac_mean"].to_numpy() + 1e-4
scA = density_scatter(ax, xA, yA, y_log=True)
overlay_binned_trend(ax, xA, yA, n_bins=18)
ax.axvline(0.0911, color="#333333", ls=":", lw=1.3, label="Closed BG floor (0.091)")
ax.set_yscale("log")
ax.set_xlim(0.03, 0.72)
ax.set_ylim(8e-4, 2.5)
spA = stats.spearmanr(el["p_b0_fix1"], el["scatac_mean"]).statistic
prA = stats.pearsonr(el["p_b0_fix1"], el["scatac_mean"]).statistic
ax.set_xlabel("Fiber-seq $b_m$-controlled m6A rate, $p(b_m=0)$")
ax.set_ylabel("scATAC mean insertions / cell (log scale)")
ax.set_title(f"A. Element accessibility, log scale (n={len(el):,}; Sp={spA:.3f}, Pr={prA:.3f})")
ax.legend(fontsize=8, loc="lower right", framealpha=0.9)
ax.grid(alpha=0.25)
cbA = fig.colorbar(scA, ax=ax, pad=0.02, fraction=0.045)
cbA.set_label("Local point density", fontsize=8)

# Panel B: p(b_m=0) vs scATAC mean (linear-linear)
ax = axes[0, 1]
xB = el["p_b0_fix1"].to_numpy()
yB = el["scatac_mean"].to_numpy()
scB = density_scatter(ax, xB, yB, y_log=False)
overlay_binned_trend(ax, xB, yB, n_bins=18)
ax.axvline(0.0911, color="#333333", ls=":", lw=1.3, label="Closed BG floor (0.091)")
ax.set_xlim(0.03, 0.68)
ax.set_ylim(-0.02, 1.35)
ax.set_xlabel("Fiber-seq $b_m$-controlled m6A rate, $p(b_m=0)$")
ax.set_ylabel("scATAC mean insertions / cell")
ax.set_title(f"B. Element accessibility, linear scale (Sp={spA:.3f}, Pr={prA:.3f})")
ax.legend(fontsize=8, loc="upper left", framealpha=0.9)
ax.grid(alpha=0.25)
cbB = fig.colorbar(scB, ax=ax, pad=0.02, fraction=0.045)
cbB.set_label("Local point density", fontsize=8)

# Panel C: b_m-controlled open-molecule fraction pi_e vs scATAC mean (linear-linear)
ax = axes[1, 0]
xC = el["pi_mix_50"].to_numpy()
yC = el["scatac_mean"].to_numpy()
scC = density_scatter(ax, xC, yC, y_log=False)
overlay_binned_trend(ax, xC, yC, n_bins=18)
xs = np.linspace(0, 1.0, 100)
ax.plot(xs, 0.60 * xs, color="#222222", ls="--", lw=1.5, label="0.60 cuts/cell per open chr ($\\pi_e$)")
ax.set_xlim(-0.02, 1.02)
ax.set_ylim(-0.02, 1.35)
spC = stats.spearmanr(el["pi_mix_50"], el["scatac_mean"]).statistic
prC = stats.pearsonr(el["pi_mix_50"], el["scatac_mean"]).statistic
ax.set_xlabel("Fiber-seq $b_m$-controlled open-molecule fraction, $\\pi_e$")
ax.set_ylabel("scATAC mean insertions / cell")
ax.set_title(f"C. Open-molecule fraction vs scATAC (Sp={spC:.3f}, Pr={prC:.3f})")
ax.legend(fontsize=8, loc="upper left", framealpha=0.9)
ax.grid(alpha=0.25)
cbC = fig.colorbar(scC, ax=ax, pad=0.02, fraction=0.045)
cbC.set_label("Local point density", fontsize=8)

# Panel D: Pair-level co-accessibility (cubic b_m-controlled Fiber-seq r vs scATAC r)
ax = axes[1, 1]
okp = pdf["r_b_poly3"].notna() & pdf["scatac_r"].notna()
xD = pdf.loc[okp, "r_b_poly3"].to_numpy()
yD = pdf.loc[okp, "scatac_r"].to_numpy() * 1000.0
scD = density_scatter(ax, xD, yD, y_log=False, bins=130, sigma=2.0, s=7.5)
dtab = pd.DataFrame({"x": xD, "y": yD}).groupby(pd.qcut(xD, 10, labels=False)).agg(
    xm=("x", "mean"), ym=("y", "mean"), se=("y", lambda s: s.std() / math.sqrt(len(s)))
)
ax.errorbar(
    dtab["xm"], dtab["ym"], yerr=1.96 * dtab["se"],
    fmt="o-", color="#d62728", lw=2.1, ms=4.5, capsize=2.5, label="Decile mean ± 95% CI", zorder=5
)
ax.axhline(0, color="#444444", ls=":", lw=1.0, alpha=0.7)
ax.axvline(0, color="#444444", ls=":", lw=1.0, alpha=0.7)
ax.set_xlim(-0.42, 0.62)
ax.set_ylim(-25, 45)
spD = stats.spearmanr(xD, yD).statistic
prD = stats.pearsonr(xD, yD).statistic
ax.set_xlabel("Fiber-seq CRE-pair $r$ (cubic global $b_m$ removed)")
ax.set_ylabel("scATAC CRE-pair $r \\times 10^3$")
ax.set_title(f"D. Pair co-accessibility, 2–15 kb (n={okp.sum():,}; Sp={spD:.3f}, Pr={prD:.3f})")
ax.legend(fontsize=8, loc="upper left", framealpha=0.9)
ax.grid(alpha=0.25)
cbD = fig.colorbar(scD, ax=ax, pad=0.02, fraction=0.045)
cbD.set_label("Local point density", fontsize=8)

plt.tight_layout(rect=[0, 0, 1, 0.965])
png_path = OUT_BASE.with_suffix(".png")
pdf_path = OUT_BASE.with_suffix(".pdf")
fig.savefig(png_path)
fig.savefig(pdf_path)
plt.close(fig)
print(f"Wrote {png_path} ({png_path.stat().st_size / 1024:.1f} KB)")
print(f"Wrote {pdf_path} ({pdf_path.stat().st_size / 1024:.1f} KB)")
