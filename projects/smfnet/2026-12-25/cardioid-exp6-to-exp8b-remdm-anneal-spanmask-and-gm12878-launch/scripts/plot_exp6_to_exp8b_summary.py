"""Generate 4-panel summary PNG for Cardioid Exp 6 -> Exp 8b + ReMDM decoding ablation."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

OUT_DIR = Path(
    "/home/users/diamant/repos/LM_research_notes/projects/smfnet/2026-12-25/"
    "cardioid-exp6-to-exp8b-remdm-anneal-spanmask-and-gm12878-launch"
)
OUT_DIR.mkdir(parents=True, exist_ok=True)
RAW_PNG = OUT_DIR / "_tmp_summary.png"
FINAL_PNG = OUT_DIR / "exp6_to_exp8b_summary.png"


def main() -> None:
    plt.rcParams.update({"font.size": 8.5, "axes.titlesize": 9.5, "axes.labelsize": 8.5})
    fig, axes = plt.subplots(2, 2, figsize=(11.2, 7.6), dpi=130)

    # Panel A: Held-out Val LL_beta_J (2-7 kb lin_lin) across Exp 4 -> Exp 8b
    ax = axes[0, 0]
    models_a = ["Exp4\nep24", "Exp5\nctrl", "Exp5\npairs", "Exp6\n20%", "Exp6b\n6->FT", "Exp7\n50%", "Exp8a\nanneal", "Exp8b\n+span"]
    ll_bj = [0.0433, 0.0467, 0.0523, 0.0555, 0.0653, 0.0755, 0.0863, 0.0807]
    pvals_a = ["3.8e-2", "2.4e-2", "1.8e-2", "1.3e-2", "5.1e-3", "2.4e-4", "2.9e-5", "1.6e-4"]
    cols_a = ["#9ca3af", "#9ca3af", "#60a5fa", "#3b82f6", "#2563eb", "#0ea5e9", "#f59e0b", "#10b981"]
    x = np.arange(len(models_a))
    bars = ax.bar(x, ll_bj, color=cols_a, edgecolor="#1f2937", linewidth=0.6)
    for b, v, pv in zip(bars, ll_bj, pvals_a):
        ax.text(b.get_x() + b.get_width() / 2, v + 0.002, f"{v:.3f}\n({pv})", ha="center", va="bottom", fontsize=6.7)
    ax.set_xticks(x)
    ax.set_xticklabels(models_a, fontsize=7.5)
    ax.set_ylabel("Val LL_beta_J (mnats / J)")
    ax.set_ylim(0, 0.105)
    ax.set_title("A. Held-Out Val Likelihood Lineage Slope (2–7 kb lin_lin)")
    ax.grid(axis="y", alpha=0.3, linestyle="--")

    # Panel B: R=512 2-7 kb Val Same - Disjoint Gap & Sp(real)
    ax = axes[0, 1]
    arms_b = [
        "Exp5\nctrl", "Exp6\npar32", "Exp6b\npar32", "Exp7\npar32",
        "Exp7\nReM48", "Exp7\nReM64", "Exp7\nReM96",
        "Exp8b\npar32", "Exp8b\nReM48", "Exp8b\nReM64",
    ]
    gaps_b = [0.0128, 0.0133, 0.0208, 0.0160, 0.0300, 0.0316, 0.0331, 0.0226, 0.0284, 0.0351]
    sps_b = [0.0495, 0.0601, 0.0975, 0.0563, 0.0841, 0.1381, 0.1157, 0.0644, 0.1827, 0.1203]
    cols_b = ["#9ca3af", "#3b82f6", "#2563eb", "#38bdf8", "#0284c7", "#0369a1", "#075985", "#6ee7b7", "#10b981", "#047857"]
    xb = np.arange(len(arms_b))
    ax.bar(xb, gaps_b, color=cols_b, edgecolor="#1f2937", linewidth=0.6, label="Same - Disj Gap")
    ax.set_xticks(xb)
    ax.set_xticklabels(arms_b, fontsize=6.7)
    ax.set_ylabel("Same - Disjoint r Gap (R=512)")
    ax.set_ylim(0, 0.044)
    for i, g in enumerate(gaps_b):
        ax.text(i, g + 0.0008, f"{g:.3f}", ha="center", va="bottom", fontsize=6.4)
    ax2 = ax.twinx()
    ax2.plot(xb, sps_b, color="#dc2626", marker="o", markersize=4.5, linewidth=1.4, label="Sp(real)")
    ax2.set_ylabel("Spearman vs Real (338 pairs)", color="#dc2626")
    ax2.tick_params(axis="y", colors="#dc2626")
    ax2.set_ylim(0, 0.22)
    ax.set_title("B. Held-Out R=512 Coupling Gap & Rank Sp (Real Gap=+0.097)")
    ax.grid(axis="y", alpha=0.3, linestyle="--")

    # Panel C: Decoding mechanisms (All\B->B OOD fix + ReMDM calibration)
    ax = axes[1, 0]
    cats = ["Exp6b\nAll\\B->B", "Exp7\nAll\\B->B", "Exp8b(+span)\nAll\\B->B", "Exp7\npar32", "Exp7\nReM64", "Exp8b\nReM64"]
    same_v = [-0.0023, -0.0011, 0.0473, 0.0356, 0.0593, 0.0627]
    disj_v = [-0.0094, -0.0011, 0.0256, 0.0196, 0.0277, 0.0276]
    xc = np.arange(len(cats))
    w = 0.36
    ax.bar(xc - w / 2, same_v, width=w, color="#059669", edgecolor="#1f2937", linewidth=0.6, label="Same (J>=0.5)")
    ax.bar(xc + w / 2, disj_v, width=w, color="#f97316", edgecolor="#1f2937", linewidth=0.6, label="Disjoint (J=0)")
    ax.axhline(0, color="#374151", linewidth=0.8)
    ax.axvline(2.5, color="#6b7280", linestyle=":", linewidth=1.0)
    ax.text(1.0, 0.066, "Block-masked decoding\n(span mask cures OOD)", ha="center", fontsize=7.2, color="#374151")
    ax.text(4.0, 0.066, "In-dist ReMDM\n(cal 0.41x -> 0.67x)", ha="center", fontsize=7.2, color="#374151")
    ax.set_xticks(xc)
    ax.set_xticklabels(cats, fontsize=7.2)
    ax.set_ylabel("Sampled pair correlation r (R=512)")
    ax.set_ylim(-0.016, 0.076)
    ax.legend(loc="lower right", fontsize=7.2, frameon=True)
    ax.set_title("C. Span Masking Cures All\\B->B Collapse; ReMDM Doubles Coupling")
    ax.grid(axis="y", alpha=0.3, linestyle="--")

    # Panel D: 1,500-peak marginal openness R^2 (core & pi) + CFG w=3 28-cl ALL
    ax = axes[1, 1]
    mods_d = ["Exp4\nep24", "Exp5\npairs", "Exp6\n20%", "Exp6b\n6->FT", "Exp7\n50%", "Exp8a\nanneal", "Exp8b\n+span"]
    core_r2 = [0.5425, 0.4781, 0.5582, 0.5762, 0.5664, 0.6284, 0.6369]
    pi_r2 = [0.3276, 0.2295, 0.3543, 0.3702, 0.3544, 0.4461, 0.4630]
    cl28_w3 = [0.749, 0.793, 0.785, 0.853, 0.809, 0.836, 0.869]
    xd = np.arange(len(mods_d))
    ax.plot(xd, core_r2, marker="o", linewidth=2.0, color="#2563eb", label="core R² (vs p_b0)")
    ax.plot(xd, pi_r2, marker="s", linewidth=2.0, color="#0d9488", label="pi R² (vs pi_mix)")
    ax.plot(xd, cl28_w3, marker="^", linewidth=1.8, linestyle="--", color="#9333ea", label="CFG w=3 28-cl ALL r")
    for i, (c, p, cl) in enumerate(zip(core_r2, pi_r2, cl28_w3)):
        if i in (0, 3, 5, 6):
            ax.text(i, c + 0.018, f"{c:.3f}", ha="center", fontsize=6.6, color="#1d4ed8")
            ax.text(i, p - 0.042, f"{p:.3f}", ha="center", fontsize=6.6, color="#0f766e")
            ax.text(i, cl + 0.018, f"{cl:.3f}", ha="center", fontsize=6.6, color="#7e22ce")
    ax.set_xticks(xd)
    ax.set_xticklabels(mods_d, fontsize=7.5)
    ax.set_ylim(0.15, 0.96)
    ax.set_ylabel("Held-Out R² / Pearson r (1,500 val peaks)")
    ax.legend(loc="lower left", fontsize=7.2, frameon=True)
    ax.set_title("D. WSD Cooldown + Span Mask Boost Marginal R² & Cell-Type Shifts")
    ax.grid(axis="y", alpha=0.3, linestyle="--")

    fig.tight_layout(pad=1.2)
    fig.savefig(RAW_PNG, dpi=130)
    plt.close(fig)

    im = Image.open(RAW_PNG).convert("RGB").quantize(256)
    im.save(FINAL_PNG, optimize=True)
    RAW_PNG.unlink()
    print(f"Wrote {FINAL_PNG} ({FINAL_PNG.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
