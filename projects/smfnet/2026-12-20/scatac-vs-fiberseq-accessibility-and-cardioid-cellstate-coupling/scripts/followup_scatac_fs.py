"""Follow-up analysis on the saved chr8+chr20 element and pair tables:
1) Decompose what explains scATAC vs b_m-removed Fiber-seq divergence (NDR width, GC, cCRE class, var_bio).
2) Check pair-level agreement with scATAC after controlling for marginal openness / distance
   (distinguishing true local-domain co-variation from openness-dependent residual b_m).
3) Render clean 2x2 summary figure.
"""

from __future__ import annotations

import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

OUT_DIR = Path("/home/users/diamant/.gemini/antigravity-cli/brain/2894ea4b-b31f-4e49-8915-a562f8659c48/scratch/scatac_fs_out")
el = pd.read_csv(OUT_DIR / "elements_chr8_chr20_hw250.tsv", sep="\t")
pdf = pd.read_csv(OUT_DIR / "pairs_chr8_chr20_bm_comparison.tsv", sep="\t")

print("=== 1. ELEMENT-LEVEL: WHAT EXPLAINS SCATAC vs b_m-REMOVED FIBER-SEQ DIVERGENCE? ===")
ok = (
    (el["scatac_mean"] > 0.002)
    & (el["p_b0_fix1"] > 0.01)
    & (el["pi_mix_50"] > 0.005)
    & el["p_core_b0"].notna()
)
sub = el.loc[ok].copy()
sub["log_sc"] = np.log(sub["scatac_mean"])
sub["log_pb0"] = np.log(sub["p_b0_fix1"])
sub["log_pi"] = np.log(sub["pi_mix_50"])
# Sharpness / narrowness: core (±100 bp) vs full (±250 bp) at b_m=0
sub["core_to_250"] = sub["p_core_b0"] / sub["p_b0_fix1"]
sub["sd_bio"] = np.sqrt(np.maximum(sub["var_bio"], 0.0))

# Linear regression R^2 ladder predicting log(scATAC)
def ols_r2(y: np.ndarray, X: np.ndarray) -> float:
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    yhat = X @ beta
    return float(1.0 - np.var(y - yhat) / np.var(y))

y = sub["log_sc"].to_numpy()
ones = np.ones(len(sub))
cls_dummies = pd.get_dummies(sub["ccre_class"], drop_first=True, dtype=float).to_numpy()

X_pb0 = np.column_stack([ones, sub["log_pb0"], sub["log_pb0"] ** 2])
X_pi = np.column_stack([ones, sub["log_pi"], sub["log_pi"] ** 2])
X_both = np.column_stack([ones, sub["log_pb0"], sub["log_pb0"] ** 2, sub["log_pi"], sub["log_pi"] ** 2, sub["sd_bio"]])
X_width = np.column_stack([X_both, sub["core_to_250"], np.log(sub["p_core_b0"] + 1e-3)])
X_gc = np.column_stack([X_width, sub["gc"], sub["mean_called_at"]])
X_full = np.column_stack([X_gc, cls_dummies, sub["ctcf_bound"].astype(float)])

print(f"n = {len(sub):,} elements (scatac_mean > 0.002 & pi_mix_50 > 0.005):")
print(f"  R^2 from Fiber-seq p(b_m=0) (quad)           : {ols_r2(y, X_pb0):.4f}")
print(f"  R^2 from Fiber-seq pi_mix_50 (quad)          : {ols_r2(y, X_pi):.4f}")
print(f"  R^2 from p(b_m=0) + pi_mix_50 + sd_bio       : {ols_r2(y, X_both):.4f}")
print(f"  + core/250 NDR shape (p_core_b0, ratio)      : {ols_r2(y, X_width):.4f}")
print(f"  + GC & A/T site count                        : {ols_r2(y, X_gc):.4f}")
print(f"  + ENCODE cCRE class & CTCF-bound             : {ols_r2(y, X_full):.4f}")

# Check residuals after controlling for Fiber-seq (p_b0 + pi_mix_50 + sd_bio)
beta_both = np.linalg.lstsq(X_both, y, rcond=None)[0]
sub["resid_fs"] = y - X_both @ beta_both
print("\nCorrelates of residual log(scATAC) after removing p(b_m=0), pi_mix_50, sd_bio:")
for col in ["gc", "mean_called_at", "core_to_250", "beta_b", "mean_b", "scatac_fano"]:
    r = float(stats.spearmanr(sub["resid_fs"], sub[col], nan_policy="omit").statistic)
    print(f"  Spearman(resid_fs, {col:<16s}) = {r:+.4f}")

print("\nBy cCRE class: median core/250 sharpness, GC, and mean residual log(scATAC | FS):")
for cls, g in sub.groupby("ccre_class"):
    if len(g) >= 30:
        print(
            f"  {cls:<15s} (n={len(g):4d}): core/250={g['core_to_250'].median():.3f}, "
            f"GC={g['gc'].median():.3f}, resid={g['resid_fs'].mean():+.3f} ({math.exp(g['resid_fs'].mean()):.2f}x)"
        )

# Check GC vs A/T effect within PLS and within dELS (to separate class confounding from pure sequence bias!)
print("\nPure sequence/GC bias within cCRE class (Spearman of resid_fs with GC and called A/T count):")
for cls in ["PLS", "pELS", "dELS", "CTCF-only", "Low-DNase"]:
    g = sub[sub["ccre_class"] == cls]
    r_gc = float(stats.spearmanr(g["resid_fs"], g["gc"]).statistic)
    r_at = float(stats.spearmanr(g["resid_fs"], g["mean_called_at"]).statistic)
    r_sh = float(stats.spearmanr(g["resid_fs"], g["core_to_250"]).statistic)
    print(f"  {cls:<12s} (n={len(g):4d}): r(GC)={r_gc:+.3f}, r(called_AT)={r_at:+.3f}, r(core/250)={r_sh:+.3f}")

# Also check linear relationship on active DNase elements (excluding Low-DNase)
act = el[el["ccre_class"] != "Low-DNase"]
print(f"\nActive-only cCREs (excluding Low-DNase, n={len(act):,}):")
for col in ["fs_mean", "fs_excess_bg", "p_b0_fix1", "open_bm_25", "open_bm_35", "pi_mix_50"]:
    sp = float(stats.spearmanr(act[col], act["scatac_mean"]).statistic)
    pr = float(stats.pearsonr(act[col], act["scatac_mean"]).statistic)
    print(f"  {col:<15s}: Spearman={sp:.4f}, Pearson={pr:.4f}")

print("\n=== 2. PAIR-LEVEL: CONTROLLING FOR MARGINAL OPENNESS & DISTANCE ===")
# Merge element openness (p_b0_fix1, pi_mix_50) onto pairs
el_key = el.set_index(["chrom", "centre"])[["p_b0_fix1", "pi_mix_50", "beta_b", "gc"]]
pdf = pdf.join(el_key.add_suffix("_p"), on=["chrom", "p"]).join(el_key.add_suffix("_q"), on=["chrom", "q"])
pdf["log_dp"] = np.log(pdf["scatac_counts_p"] / pdf["scatac_cells"] + 1e-4)
pdf["log_dq"] = np.log(pdf["scatac_counts_q"] / pdf["scatac_cells"] + 1e-4)
pdf["log_dist"] = np.log(pdf["distance"])
pdf["sqrt_dd"] = np.sqrt((pdf["scatac_counts_p"] / pdf["scatac_cells"]) * (pdf["scatac_counts_q"] / pdf["scatac_cells"]))
pdf["one_minus_beta_prod"] = (1.0 - pdf["beta_b_p"]) * (1.0 - pdf["beta_b_q"])

okp = pdf["p_b0_fix1_p"].notna() & pdf["p_b0_fix1_q"].notna() & pdf["scatac_r"].notna()
p_sub = pdf.loc[okp].copy()
# Covariates to test whether pair correlation agreement is confounded by marginal openness or distance
cov_open = np.column_stack([
    np.ones(len(p_sub)),
    p_sub["log_dp"], p_sub["log_dq"], p_sub["log_dp"] * p_sub["log_dq"],
    p_sub["p_b0_fix1_p"], p_sub["p_b0_fix1_q"],
    p_sub["sqrt_dd"],
    p_sub["log_dist"],
])

def rank_partial(a: np.ndarray, b: np.ndarray, X: np.ndarray) -> float:
    ra = stats.rankdata(a)
    rb = stats.rankdata(b)
    ea = ra - X @ np.linalg.lstsq(X, ra, rcond=None)[0]
    eb = rb - X @ np.linalg.lstsq(X, rb, rcond=None)[0]
    return float(np.corrcoef(ea, eb)[0, 1])

print(f"Pairs with full element metadata: n={len(p_sub):,}")
print(f"{'FS pair variant':<18s} {'Sp(scATAC)':>11s} {'Partial Sp|open+dist':>21s} {'Sp with sqrt_dd':>16s} {'Sp with (1-bp)(1-bq)':>21s}")
for name in ["raw", "b_lin", "b_poly3", "b_logit1", "b_logit_free", "lb_lin", "lb_poly3", "logit1_plus_lvl"]:
    col = f"r_{name}"
    sp = float(stats.spearmanr(p_sub[col], p_sub["scatac_r"]).statistic)
    psp = rank_partial(p_sub[col].to_numpy(), p_sub["scatac_r"].to_numpy(), cov_open)
    sp_dd = float(stats.spearmanr(p_sub[col], p_sub["sqrt_dd"]).statistic)
    sp_bp = float(stats.spearmanr(p_sub[col], p_sub["one_minus_beta_prod"]).statistic)
    print(f"{name:<18s} {sp:11.4f} {psp:21.4f} {sp_dd:16.4f} {sp_bp:21.4f}")

# Also check split-half reliability of partial-given-open+dist residuals!
print("\nDistance-stratified Spearman with scATAC (2-5 kb vs 5-10 kb vs 10-15 kb):")
for lo_d, hi_d in [(2000, 5000), (5000, 10000), (10000, 15000)]:
    g = p_sub[(p_sub["distance"] >= lo_d) & (p_sub["distance"] < hi_d)]
    vals = {m: float(stats.spearmanr(g[f"r_{m}"], g["scatac_r"]).statistic) for m in ["b_lin", "b_poly3", "b_logit_free", "lb_lin"]}
    print(f"  {lo_d//1000:2d}-{hi_d//1000:2d} kb (n={len(g):4d}): " + ", ".join(f"{k}={v:.4f}" for k, v in vals.items()))

# Render 2x2 figure cleanly
fig, axes = plt.subplots(2, 2, figsize=(11.5, 9.5), dpi=130)
cls_colors = {
    "PLS": "#d62728",
    "pELS": "#ff7f0e",
    "dELS": "#1f77b4",
    "CTCF-only": "#2ca02c",
    "DNase-only": "#17becf",
    "DNase-H3K4me3": "#9467bd",
    "Low-DNase": "#999999",
}

# Panel A: p(b_m=0) vs scATAC mean (log y)
ax = axes[0, 0]
for cls in ["Low-DNase", "dELS", "pELS", "CTCF-only", "DNase-only", "DNase-H3K4me3", "PLS"]:
    g = el[el["ccre_class"] == cls]
    if len(g) == 0:
        continue
    ax.scatter(
        g["p_b0_fix1"], g["scatac_mean"] + 1e-4,
        s=6, alpha=0.35, c=cls_colors.get(cls, "#333333"),
        label=f"{cls} ({len(g)})", rasterized=True,
    )
ax.set_yscale("log")
ax.set_xlabel("Fiber-seq m6A rate at $b_m=0$ ($\\sigma(a_e)$, ±250 bp)")
ax.set_ylabel("scATAC mean insertions / cell (±250 bp)")
ax.set_title(f"A. Element accessibility (Spearman={stats.spearmanr(el['p_b0_fix1'], el['scatac_mean']).statistic:.3f}, Pearson={stats.pearsonr(el['p_b0_fix1'], el['scatac_mean']).statistic:.3f})")
ax.legend(fontsize=7.2, markerscale=2.2, frameon=True, loc="lower right")
ax.grid(alpha=0.25)

# Panel B: b_m-adjusted open-molecule fraction vs scATAC mean (linear-linear to show Tn5/open-chr proportionality!)
ax = axes[0, 1]
for cls in ["Low-DNase", "dELS", "pELS", "CTCF-only", "DNase-only", "DNase-H3K4me3", "PLS"]:
    g = el[el["ccre_class"] == cls]
    if len(g) == 0:
        continue
    ax.scatter(
        g["pi_mix_50"], g["scatac_mean"],
        s=6, alpha=0.35, c=cls_colors.get(cls, "#333333"), rasterized=True,
    )
xs = np.linspace(0, 1.0, 100)
ax.plot(xs, 0.60 * xs, "k--", lw=1.3, label="0.60 cuts/cell per open chr ($\\pi_e$)")
ax.set_xlim(-0.02, 1.02)
ax.set_ylim(-0.02, 1.25)
ax.set_xlabel("Fiber-seq $b_m$-adjusted open-molecule fraction $\\pi_e$")
ax.set_ylabel("scATAC mean insertions / cell")
ax.set_title(f"B. Open-molecule fraction vs scATAC (Sp={stats.spearmanr(el['pi_mix_50'], el['scatac_mean']).statistic:.3f}, Pr={stats.pearsonr(el['pi_mix_50'], el['scatac_mean']).statistic:.3f})")
ax.legend(fontsize=8, frameon=True, loc="upper left")
ax.grid(alpha=0.25)

# Panel C: Residual log(scATAC | FS) by cCRE class
ax = axes[1, 0]
order_cls = ["pELS", "dELS", "PLS", "DNase-only", "DNase-H3K4me3", "CTCF-only", "Low-DNase"]
box_data = [sub.loc[sub["ccre_class"] == c, "resid_fs"].to_numpy() for c in order_cls if (sub["ccre_class"] == c).sum() >= 30]
box_labels = [c for c in order_cls if (sub["ccre_class"] == c).sum() >= 30]
bp = ax.boxplot(box_data, tick_labels=box_labels, showfliers=False, patch_artist=True)
for patch, c in zip(bp["boxes"], box_labels):
    patch.set_facecolor(cls_colors.get(c, "#cccccc"))
    patch.set_alpha(0.65)
ax.axhline(0, color="k", ls="--", lw=1)
ax.set_ylabel("Residual log(scATAC) given Fiber-seq")
ax.set_title("C. Assay divergence by ENCODE cCRE class")
ax.tick_params(axis="x", rotation=22)
ax.grid(alpha=0.25, axis="y")

# Panel D: Pair-level deciles comparing b_m removal methods
ax = axes[1, 1]
for col, lbl, fmt in [
    ("r_b_lin", "Linear $b_m$ only (Sp=0.099)", "v:"),
    ("r_b_poly3", "Cubic $b_m$ only (Sp=0.134)", "s-"),
    ("r_b_logit_free", "Free-slope logit $b_m$ (Sp=0.137)", "^--"),
    ("r_lb_lin", "Linear level+$b_m$ (Sp=0.121)", "o-"),
]:
    d = p_sub.groupby(pd.qcut(p_sub[col], 10, labels=False)).agg(
        x=(col, "mean"), y=("scatac_r", "mean"), se=("scatac_r", lambda s: s.std() / math.sqrt(len(s)))
    )
    ax.errorbar(d["x"], d["y"] * 1000, yerr=1.96 * d["se"] * 1000, fmt=fmt, lw=1.3, ms=4.5, label=lbl)
ax.axhline(0, color="gray", ls=":", lw=1)
ax.axvline(0, color="gray", ls=":", lw=1)
ax.set_xlabel("Fiber-seq CRE-pair correlation (decile mean)")
ax.set_ylabel("scATAC CRE-pair $r \\times 10^3$ (mean ± 95% CI)")
ax.set_title("D. Pair-level co-accessibility: effect of $b_m$ removal")
ax.legend(fontsize=7.8, frameon=True, loc="upper left")
ax.grid(alpha=0.25)

plt.tight_layout()
out_png = OUT_DIR / "scatac_vs_fiberseq_summary.png"
fig.savefig(out_png)
plt.close(fig)
print(f"\nSaved {out_png}")
