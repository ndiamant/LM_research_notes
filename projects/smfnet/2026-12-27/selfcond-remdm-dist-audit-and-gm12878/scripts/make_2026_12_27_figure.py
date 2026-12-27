"""Build the 3-panel summary figure for the 2026-12-27 research note:
  Panel A: Cardioid 8 kb Pareto frontier (local RL0_W1 vs long-range 2-7 kb Gap, colored by CovAll,
           comparing Exp 7, Exp 8b, and Exp 8c across par 32, ReMDM-64 r=0.05, ReMDM-128 r=0.15/0.25,
           ReMDM-48 r=0.4, ReMDM-64 r=0.6, ReMDM-96 r=0.6, and two-phase TP-64 t>=0.40).
  Panel B: Short-range fragmentation diagnosis across BOTH Cardioid (127 val) & GM12878 (999 val):
           RL0_W1 and r(10-50 bp) vs per-step remask / training stage, showing zero penalty from
           self-conditioning itself and full local recovery under small per-step remask (0.05-0.15).
  Panel C: GM12878 16 kb Val eval16_pairs (3,493 2-15 kb pairs, R=512): Spearman partial r (all & n>=75)
           and mean partial r / obs across prior 16 kb baselines and Stage 1 / Stage 2 / Stage 2c (+SC).
Saves a 256-color quantized PNG (< 200 KB).
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

OUT_DIR = Path("/home/users/diamant/repos/LM_research_notes/projects/smfnet/2026-12-27/selfcond-remdm-dist-audit-and-gm12878")
OUT_DIR.mkdir(parents=True, exist_ok=True)
RAW_PNG = OUT_DIR / "selfcond_remdm_pareto_and_gm12878_raw.png"
OUT_PNG = OUT_DIR / "selfcond_remdm_pareto_and_gm12878.png"


def main() -> None:
    plt.rcParams.update({
        "font.size": 8.5,
        "axes.titlesize": 9.5,
        "axes.labelsize": 8.5,
        "xtick.labelsize": 7.8,
        "ytick.labelsize": 7.8,
        "legend.fontsize": 7.3,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.2), dpi=135)

    # ------------------------------------------------------------------
    # Panel A: Cardioid 8 kb Pareto Frontier (RL0_W1 vs Long-Range Gap)
    # ------------------------------------------------------------------
    ax = axes[0]
    # (name, RL0_W1, Gap, Sp, group, dx, dy, ha)
    pts_8b = [
        ("Exp7 par32", 0.15, 0.0160, 0.0563, 0.000, 0.0020, "center"),
        ("8b par32",   0.38, 0.0226, 0.0644, -0.020, 0.0008, "left"),
        ("8b R48(.4)", 0.64, 0.0284, 0.1827, 0.020, -0.0005, "right"),
        ("8b R64(.6)", 0.77, 0.0351, 0.1203, 0.000, -0.0022, "center"),
    ]
    pts_8c = [
        ("8c par32",       0.37, 0.0195, 0.0869, 0.022, -0.0005, "right"),
        ("8c R64(.05)",    0.28, 0.0140, 0.0907, 0.000, -0.0022, "center"),
        ("8c R128(.15)",   0.28, 0.0147, 0.1305, 0.025, 0.0014, "right"),
        ("8c R128(.25)*",  0.36, 0.0318, 0.1696, -0.022, 0.0005, "left"),
        ("8c R48(.4)",     0.59, 0.0270, 0.1069, -0.020, -0.0015, "left"),
        ("8c R64(.6)*",    0.65, 0.0378, 0.2377, 0.025, 0.0002, "right"),
        ("8c R96(.6)",     0.61, 0.0304, 0.1722, -0.020, 0.0008, "left"),
        ("8c TP64(t>=.4)", 0.72, 0.0401, 0.1843, 0.000, 0.0022, "center"),
    ]

    ax.axvline(0.14, color="#777777", ls=":", lw=1.0, label="Obs RL0_W1 (0.14)")
    # Plot Exp 7/8b
    x8b = [p[1] for p in pts_8b]
    y8b = [p[2] for p in pts_8b]
    ax.plot(x8b[1:], y8b[1:], color="#888888", ls="--", lw=1.1, alpha=0.7)
    ax.scatter(x8b[0], y8b[0], s=55, marker="D", color="#555555", zorder=4, label="Exp 7")
    ax.scatter(x8b[1:], y8b[1:], s=55, marker="s", color="#3b75af", zorder=4, label="Exp 8b (WSD+span)")

    # Plot Exp 8c
    x8c = [p[1] for p in pts_8c]
    y8c = [p[2] for p in pts_8c]
    ax.scatter(x8c, y8c, s=[90 if "*" in p[0] else 55 for p in pts_8c], marker="o", color="#d95f02", edgecolor="black", lw=0.6, zorder=5, label="Exp 8c (+SC)")
    # Highlight Pareto knee
    pareto_x = [0.28, 0.36, 0.65, 0.72]
    pareto_y = [0.0147, 0.0318, 0.0378, 0.0401]
    ax.plot(pareto_x, pareto_y, color="#d95f02", lw=1.4, alpha=0.75)

    for lbl, x, y, sp, dx, dy, ha in pts_8b + pts_8c:
        weight = "bold" if "*" in lbl or "TP64" in lbl else "normal"
        ax.text(x + dx, y + dy, lbl.replace("*", ""), fontsize=6.7, ha=ha, va="center", fontweight=weight)

    ax.set_xlabel("Accessible Run-Length W1 (RL0_W1, lower = better)")
    ax.set_ylabel("2-7 kb Val Same - Disjoint Gap (R=512)")
    ax.set_title("A. Cardioid 8 kb: Local Fidelity vs Long-Range Gap")
    ax.set_xlim(0.08, 0.85)
    ax.set_ylim(0.010, 0.045)
    ax.invert_xaxis()  # right = better local fidelity!
    ax.legend(loc="upper right", frameon=True, framealpha=0.9)
    ax.grid(alpha=0.22)

    # ------------------------------------------------------------------
    # Panel B: Short-Range Fragmentation Diagnosis (Cardioid & GM12878)
    # ------------------------------------------------------------------
    ax = axes[1]
    labels_b = ["S1 / Exp7\npar32", "S2 / 8b\npar32", "S2c / 8c\npar32", "8c R128\nr=0.15", "8c R128\nr=0.25", "S2c / 8c\nR48 (.4)", "S2c / 8c\nR64 (.6)", "S2c / 8c\nR96 (.6)"]
    x = np.arange(len(labels_b))
    card_rl0 = [0.15, 0.38, 0.37, 0.28, 0.36, 0.59, 0.65, 0.61]
    gm_rl0   = [0.24, 0.45, 0.48, np.nan, np.nan, 0.76, 0.95, 0.93]
    card_r10 = [0.1921, 0.1659, 0.1664, 0.1765, 0.1620, 0.1386, 0.1253, 0.1278]
    gm_r10   = [0.1654, 0.1483, 0.1443, np.nan, np.nan, 0.1097, 0.0840, 0.0845]

    ax.plot(x, card_rl0, "o-", color="#d95f02", lw=1.8, ms=5.5, label="Cardioid RL0_W1")
    ok_gm = ~np.isnan(gm_rl0)
    ax.plot(x[ok_gm], np.array(gm_rl0)[ok_gm], "s-", color="#1b9e77", lw=1.8, ms=5.5, label="GM12878 RL0_W1")
    ax.axhline(0.14, color="#d95f02", ls=":", lw=0.9, alpha=0.6)
    ax.axhline(0.17, color="#1b9e77", ls=":", lw=0.9, alpha=0.6)
    ax.set_ylabel("RL0_W1 (bp, lower = better)", color="#222222")
    ax.set_ylim(0.0, 1.15)
    ax.set_xticks(x)
    ax.set_xticklabels(labels_b, fontsize=6.8)
    ax.set_title("B. Local Run-Length W1 & r(10-50 bp) vs Remask")
    ax.grid(alpha=0.22)

    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    ax2.plot(x, card_r10, "o--", color="#d95f02", lw=1.2, ms=4.0, alpha=0.65, label="Cardioid r(10-50)")
    ax2.plot(x[ok_gm], np.array(gm_r10)[ok_gm], "s--", color="#1b9e77", lw=1.2, ms=4.0, alpha=0.65, label="GM12878 r(10-50)")
    ax2.set_ylabel("r(10-50 bp) (dashed, obs ~0.21)", color="#555555")
    ax2.set_ylim(0.05, 0.24)

    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper left", fontsize=6.7, frameon=True, framealpha=0.9)

    # ------------------------------------------------------------------
    # Panel C: GM12878 16 kb Val eval16_pairs (3,493 2-15 kb pairs)
    # ------------------------------------------------------------------
    ax = axes[2]
    gm_names = [
        "Prior\nMask", "Prior\nFlow", "Prior\nAdd",
        "S1\npar32", "S2\npar32", "S2\nR48", "S2\nR64",
        "2c+SC\npar32", "2c+SC\nR48", "2c+SC\nR64", "2c+SC\nR96",
    ]
    gm_sp = [0.125, 0.142, 0.161, 0.151, 0.163, 0.160, 0.148, 0.159, 0.152, 0.157, 0.130]
    gm_mean_r = [np.nan, np.nan, np.nan, 0.013, 0.017, 0.020, 0.031, 0.017, 0.020, 0.027, 0.032]
    colors_c = ["#999999"] * 3 + ["#6baed6"] + ["#2171b5"] * 3 + ["#e6550d"] * 4

    xc = np.arange(len(gm_names))
    bars = ax.bar(xc, gm_sp, width=0.68, color=colors_c, edgecolor="black", lw=0.45, alpha=0.9)
    for b, v in zip(bars, gm_sp):
        ax.text(b.get_x() + b.get_width() / 2, v + 0.003, f"{v:.3f}", ha="center", va="bottom", fontsize=6.3, rotation=0)

    ax.axhline(0.161, color="#666666", ls="--", lw=0.9, label="Prior best (Add+mix 0.161)")
    ax.set_xticks(xc)
    ax.set_xticklabels(gm_names, fontsize=6.4)
    ax.set_ylabel("Val Spearman partial r (3,493 pairs)")
    ax.set_ylim(0.08, 0.195)
    ax.set_title("C. GM12878 16 kb Val eval16_pairs (R=512)")
    ax.grid(axis="y", alpha=0.22)

    ax3 = ax.twinx()
    ax3.spines["top"].set_visible(False)
    ok_mr = ~np.isnan(gm_mean_r)
    ax3.plot(xc[ok_mr], np.array(gm_mean_r)[ok_mr], "ko-", lw=1.2, ms=4.0, label="Mean partial r (obs 0.030)")
    ax3.axhline(0.030, color="black", ls=":", lw=0.9, alpha=0.6)
    ax3.set_ylabel("Mean partial r (obs = 0.030)", color="#222222")
    ax3.set_ylim(0.005, 0.042)

    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax3.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper left", fontsize=6.6, frameon=True, framealpha=0.9)

    fig.tight_layout(w_pad=2.2)
    fig.savefig(RAW_PNG, dpi=135)
    plt.close(fig)

    # Quantize to 256 colors to keep well under 200 KB
    im = Image.open(RAW_PNG).convert("RGB").quantize(256)
    im.save(OUT_PNG, optimize=True)
    RAW_PNG.unlink()
    sz = OUT_PNG.stat().st_size
    print(f"Wrote {OUT_PNG} ({sz / 1024:.1f} KB)", flush=True)


if __name__ == "__main__":
    main()
