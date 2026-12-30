"""Build the 3-panel summary figure for the 2026-12-29 research note (Exp 9 + Exp 10):
  Panel A: Cardioid 8 kb 2x2 (Masked vs Flow x +-SC, 25 ep floor85): Pairing Gap & Sp vs CovAll & CFG lineage shift.
  Panel B: GM12878 16 kb 2x2 (Masked vs Flow x +-SC, 25 ep floor85 + S2): Val Pair Sp vs RL1_W1 & CovAll.
  Panel C: Short-range single-molecule realism (r(10-50 bp) and occupied run length RL1_bp vs Observed)
           across Cardioid and GM12878, illustrating the exact local-vs-long-range split.
Saves a 256-color quantized PNG (< 200 KB).
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

OUT_DIR = Path("/home/users/diamant/repos/LM_research_notes/projects/smfnet/2026-12-29/from-scratch-selfcond-and-flow-matching")
OUT_DIR.mkdir(parents=True, exist_ok=True)
RAW_PNG = OUT_DIR / "masked_vs_flow_2x2_summary_raw.png"
OUT_PNG = OUT_DIR / "masked_vs_flow_2x2_summary.png"


def main() -> None:
    plt.rcParams.update({
        "font.size": 8.4,
        "axes.titlesize": 9.3,
        "axes.labelsize": 8.4,
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.6,
        "legend.fontsize": 7.2,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.1), dpi=135)

    # ------------------------------------------------------------------
    # Panel A: Cardioid 8 kb 2x2 (Pairing Gap vs Local CovAll)
    # ------------------------------------------------------------------
    ax = axes[0]
    card_labels = ["Masked\nno-SC\n(Exp 7)", "Masked\n+SC S1\n(Exp 9)", "Masked\n+SC S2\n(Exp 9)", "Flow\nno-SC\n(Exp 10a)", "Flow\n+SC\n(Exp 10b)"]
    card_gap = [0.0160, 0.0321, 0.0313, 0.0190, 0.0156]
    card_sp  = [0.056,  0.205,  0.221,  0.066,  0.104]
    card_cov = [0.408,  0.404,  0.381,  0.437,  0.435]
    colors_a = ["#4e79a7", "#e15759", "#f28e2b", "#59a14f", "#2ca02c"]

    x = np.arange(len(card_labels))
    bars = ax.bar(x, card_gap, width=0.58, color=colors_a, edgecolor="black", lw=0.45, alpha=0.9)
    for b, g, sp in zip(bars, card_gap, card_sp):
        ax.text(b.get_x() + b.get_width() / 2, g + 0.0008, f"{g:.3f}\n(Sp {sp:.2f})", ha="center", va="bottom", fontsize=6.4)
    ax.set_xticks(x)
    ax.set_xticklabels(card_labels, fontsize=7.0)
    ax.set_ylabel("2-7 kb Val Same - Disjoint Gap (par32/ODE64)")
    ax.set_ylim(0.0, 0.043)
    ax.set_title("A. Cardioid 8 kb: 2x2 Pairing vs Local CovAll")
    ax.grid(axis="y", alpha=0.22)

    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    ax2.plot(x, card_cov, "ko-", lw=1.5, ms=5.0, label="2kb CovAll (right)")
    ax2.set_ylabel("Center-2kb CovAll (black line)", color="#222222")
    ax2.set_ylim(0.355, 0.455)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.9)

    # ------------------------------------------------------------------
    # Panel B: GM12878 16 kb 2x2 (Val Pair Sp vs Occupied Run-Length W1)
    # ------------------------------------------------------------------
    ax = axes[1]
    gm_labels = ["Masked\nno-SC S1", "Masked\nno-SC S2", "Masked\n+SC S1", "Masked\n+SC S2", "Flow\nno-SC", "Flow\n+SC"]
    gm_sp  = [0.151, 0.163, 0.130, 0.151, 0.108, 0.111]
    gm_rl1 = [3.56,  4.14,  4.09,  4.89,  2.27,  2.18]
    colors_b = ["#4e79a7", "#2b5c8f", "#e15759", "#f28e2b", "#59a14f", "#2ca02c"]

    xb = np.arange(len(gm_labels))
    bars = ax.bar(xb, gm_sp, width=0.58, color=colors_b, edgecolor="black", lw=0.45, alpha=0.9)
    for b, v in zip(bars, gm_sp):
        ax.text(b.get_x() + b.get_width() / 2, v + 0.0025, f"{v:.3f}", ha="center", va="bottom", fontsize=6.8)
    ax.set_xticks(xb)
    ax.set_xticklabels(gm_labels, fontsize=6.9)
    ax.set_ylabel("2-15 kb Val Pair Spearman r (R=512)")
    ax.set_ylim(0.06, 0.195)
    ax.set_title("B. GM12878 16 kb: Pairing vs Occupied RL1_W1")
    ax.grid(axis="y", alpha=0.22)

    ax3 = ax.twinx()
    ax3.spines["top"].set_visible(False)
    ax3.plot(xb, gm_rl1, "kd-", lw=1.5, ms=5.0, label="RL1_W1 bp (lower=better)")
    ax3.axhline(1.84, color="#333333", ls=":", lw=1.0, label="Obs pseudo-rep (1.84)")
    ax3.set_ylabel("Occupied Run-Length W1 (bp, lower=better)", color="#222222")
    ax3.set_ylim(1.2, 5.6)
    ax3.legend(loc="upper right", frameon=True, framealpha=0.9, fontsize=6.7)

    # ------------------------------------------------------------------
    # Panel C: Short-Range Realism (r(10-50 bp) & RL1_bp vs Observed)
    # ------------------------------------------------------------------
    ax = axes[2]
    groups = ["Cardioid\nMasked\n(Exp7/9S1)", "Cardioid\nFlow\n(Exp10a/b)", "GM12878\nMasked\n(S1/SC-S1)", "GM12878\nFlow\n(noSC/+SC)"]
    # Plot fraction of observed r(10-50 bp) and fraction of observed RL1_bp
    r10_pct = [0.187 / 0.2189 * 100, 0.2205 / 0.2189 * 100, 0.1607 / 0.2099 * 100, 0.2005 / 0.2099 * 100]
    rl1_pct = [22.4 / 25.3 * 100, 25.2 / 25.3 * 100, 21.9 / 25.5 * 100, 24.55 / 25.5 * 100]
    xc = np.arange(len(groups))
    w = 0.34
    b1 = ax.bar(xc - w / 2, r10_pct, width=w, color="#4e79a7", edgecolor="black", lw=0.45, label="r(10-50 bp) % of obs")
    b2 = ax.bar(xc + w / 2, rl1_pct, width=w, color="#59a14f", edgecolor="black", lw=0.45, label="Mean RL1 (bp) % of obs")
    ax.axhline(100.0, color="#222222", ls="--", lw=1.0, label="Observed (100%)")
    for bars_g in (b1, b2):
        for b in bars_g:
            v = b.get_height()
            ax.text(b.get_x() + b.get_width() / 2, v + 0.8, f"{v:.0f}%", ha="center", va="bottom", fontsize=6.8)
    ax.set_xticks(xc)
    ax.set_xticklabels(groups, fontsize=7.0)
    ax.set_ylabel("% of Observed Value (100% = exact match)")
    ax.set_ylim(65, 112)
    ax.set_title("C. Short-Range Calibration: Flow vs Masked")
    ax.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=6.8)
    ax.grid(axis="y", alpha=0.22)

    fig.tight_layout(w_pad=2.3)
    fig.savefig(RAW_PNG, dpi=135)
    plt.close(fig)

    im = Image.open(RAW_PNG).convert("RGB").quantize(256)
    im.save(OUT_PNG, optimize=True)
    RAW_PNG.unlink()
    print(f"Wrote {OUT_PNG} ({OUT_PNG.stat().st_size / 1024:.1f} KB)", flush=True)


if __name__ == "__main__":
    main()
