"""Render 3-panel summary figure for Exp 4 (8 kb SMF) evaluation and calibration audit.

Usage:
  pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml \
    python make_exp4_summary_fig.py <out.png>
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image

SAMP24 = Path("/scratch/users/diamant/smfnet_condition/cre_pairs_val_8kb/scores_exp4_ep24_sampled.tsv")
SAMP38 = Path("/scratch/users/diamant/smfnet_condition/cre_pairs_val_8kb/scores_exp4_ep38_sampled.tsv")
TEST1 = Path("/scratch/users/diamant/smfnet_condition/eval_exp4_8kb_v1/test1_steps128_2to7kb.tsv")


def main() -> None:
    out_path = Path(sys.argv[1])
    df24 = pd.read_csv(SAMP24, sep="\t")
    df38 = pd.read_csv(SAMP38, sep="\t")
    t1 = pd.read_csv(TEST1, sep="\t")

    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1), dpi=140)
    plt.subplots_adjust(wspace=0.32, left=0.055, right=0.985, top=0.86, bottom=0.17)

    # --- Panel A: Same - Disjoint gap by distance band (lin_lin) + 128-step check ---
    ax = axes[0]
    bands = [("1–2 kb", 1000, 2000), ("2–4 kb", 2000, 4000), ("4–7 kb", 4000, 7000)]
    x = np.arange(len(bands))
    w = 0.25

    def gap_se(df: pd.DataFrame, col: str, dlo: int, dhi: int) -> tuple[float, float]:
        g = df[(df["ptype"] == "lin_lin") & (df["distance"].between(dlo, dhi))].dropna(subset=[col])
        s = g.loc[g["jaccard"] >= 0.5, col].to_numpy()
        d = g.loc[g["jaccard"] == 0, col].to_numpy()
        gap = float(s.mean() - d.mean())
        se = float(np.sqrt(s.var(ddof=1) / len(s) + d.var(ddof=1) / len(d)))
        return gap, se

    real_m, real_se = zip(*(gap_se(df24, "r_b3_pool", a, b) for _, a, b in bands))
    e24_m, e24_se = zip(*(gap_se(df24, "samp_r_uncond", a, b) for _, a, b in bands))
    e38_m, e38_se = zip(*(gap_se(df38, "samp_r_uncond", a, b) for _, a, b in bands))

    ax.bar(x - w, real_m, w, yerr=real_se, capsize=2.5, color="#264653", label="Real (r_b3_pool)")
    ax.bar(x, e24_m, w, yerr=e24_se, capsize=2.5, color="#2a9d8f", label="Exp 4 ep24 (32 steps)")
    ax.bar(x + w, e38_m, w, yerr=e38_se, capsize=2.5, color="#e76f51", label="Exp 4 ep38 (32 steps)")

    # Overlay 128-step 2-7 kb gap as a marker between 2-4 and 4-7 kb
    s128 = t1.loc[t1["jaccard"] >= 0.5, "samp_r_128steps"].dropna().to_numpy()
    d128 = t1.loc[t1["jaccard"] == 0, "samp_r_128steps"].dropna().to_numpy()
    g128 = float(s128.mean() - d128.mean())
    se128 = float(np.sqrt(s128.var(ddof=1) / len(s128) + d128.var(ddof=1) / len(d128)))
    ax.errorbar([1.5], [g128], yerr=[se128], fmt="D", color="#6a4c93", markersize=5.5, capsize=3,
                label="ep24 128 steps (2–7 kb)", zorder=5)

    ax.axhline(0, color="#666666", lw=0.8, ls="--")
    ax.set_xticks(x)
    ax.set_xticklabels([b[0] for b in bands], fontsize=9)
    ax.set_ylabel("Same (J≥0.5) − Disjoint (J=0)  Δr", fontsize=9)
    ax.set_title("A. Lineage co-accessibility cliff past 2 kb", fontsize=10, fontweight="bold")
    ax.set_ylim(-0.025, 0.145)
    ax.legend(fontsize=7.3, loc="upper right", frameon=True)
    ax.text(0.14, 0.068, "0.42×\np=0.033", ha="center", fontsize=7.5, color="#1d6f65", fontweight="bold")
    ax.text(1.42, 0.036, "128-step:\n+0.017 (n.s.)", ha="center", fontsize=7.2, color="#6a4c93",
            bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.8))

    # --- Panel B: Cross-validated quintiles (uniform ~0.34x) + ptype breakdown ---
    ax = axes[1]
    ok = df24.dropna(subset=["r1_b3_pool", "r2_b3_pool", "samp_r_uncond"]).copy()
    ok["q"] = pd.qcut(ok["r1_b3_pool"], 5, labels=["Q1", "Q2", "Q3", "Q4", "Q5"])
    qs = ["Q1", "Q2", "Q3", "Q4", "Q5"]
    xq = np.arange(len(qs))
    r2_m = [ok.loc[ok["q"] == q, "r2_b3_pool"].mean() for q in qs]
    r2_se = [ok.loc[ok["q"] == q, "r2_b3_pool"].sem() for q in qs]
    sp_m = [ok.loc[ok["q"] == q, "samp_r_uncond"].mean() for q in qs]
    sp_se = [ok.loc[ok["q"] == q, "samp_r_uncond"].sem() for q in qs]

    ax.errorbar(xq, r2_m, yerr=r2_se, fmt="o-", color="#264653", lw=1.8, capsize=3, label="Real half-2 (r2_b3)")
    ax.errorbar(xq, sp_m, yerr=sp_se, fmt="s-", color="#2a9d8f", lw=1.8, capsize=3, label="Exp 4 ep24 sampled")
    ax.plot(xq, [0.34 * v for v in r2_m], ":", color="#888888", lw=1.2, label="0.34 × Real")
    for i, (rv, sv, se) in enumerate(zip(r2_m, sp_m, sp_se)):
        ax.text(i, sv + se + 0.0035, f"{sv/rv:.2f}×", ha="center", fontsize=7.3, color="#1d6f65", fontweight="bold")

    ax.axhline(0, color="#666666", lw=0.8, ls="--")
    ax.set_xticks(xq)
    ax.set_xticklabels([f"{q}\n(r1)" for q in qs], fontsize=8.5)
    ax.set_ylabel("Mean pair correlation r", fontsize=9)
    ax.set_title("B. Uniform ~0.34× attenuation (CV quintiles)", fontsize=10, fontweight="bold")
    ax.set_ylim(-0.022, 0.112)
    ax.legend(fontsize=7.3, loc="upper left", frameon=True)
    ax.text(
        0.98, 0.03,
        "2–7 kb Sp: const_const +0.144 (LL +0.278) | lin_const +0.159 | lin_lin +0.064 (LL +0.004)",
        transform=ax.transAxes, ha="right", va="bottom", fontsize=6.4,
        bbox=dict(boxstyle="round,pad=0.25", fc="#f7f7f7", ec="#cccccc"),
    )

    # --- Panel C: Exp 2 vs Exp 3 vs Exp 4 (ep24) on 1,500 lineage peaks & 800 kept_n10 ---
    ax = axes[2]
    metrics = [
        "1.5k lin\nCore R²",
        "1.5k lin\nNNLS Δr\n(CFG w=3)",
        "1.5k lin\nNNLS slope\n(w=1)",
        "1.5k lin\nNNLS slope\n(CFG w=3)",
        "800 n10\npart. r\n(CFG w=3)",
    ]
    exp2 = [0.4965, 0.940, 0.277, 0.585, 0.1578]
    exp3 = [0.5796, 0.812, 0.210, 0.538, 0.1460]
    exp4 = [0.5425, 0.865, 0.121, 0.464, 0.1181]

    xm = np.arange(len(metrics))
    wm = 0.25
    ax.bar(xm - wm, exp2, wm, color="#457b9d", label="Exp 2 (1 kb, n10, 100 ep)")
    ax.bar(xm, exp3, wm, color="#e9c46a", label="Exp 3 (1 kb, n2, 100 ep)")
    ax.bar(xm + wm, exp4, wm, color="#2a9d8f", label="Exp 4 (8 kb, n2, ep 24)")
    ax.set_xticks(xm)
    ax.set_xticklabels(metrics, fontsize=7.5)
    ax.set_ylabel("Score / slope", fontsize=9)
    ax.set_title("C. Exp 4 vs 1 kb ablations (Tests 2 & 3)", fontsize=10, fontweight="bold")
    ax.set_ylim(0, 1.08)
    ax.legend(fontsize=7.2, loc="upper right", frameon=True)

    fig.suptitle("Cardioid Exp 4 (8 kb SMF, 1 Mb AG + pooled b_m): Long-Range Coupling Cliff & Benchmark Summary",
                 fontsize=11, fontweight="bold", y=0.97)

    tmp = out_path.with_suffix(".raw.png")
    fig.savefig(tmp, dpi=140)
    plt.close(fig)
    Image.open(tmp).convert("RGB").quantize(256).save(out_path, optimize=True)
    tmp.unlink()
    print(f"Wrote {out_path} ({out_path.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
