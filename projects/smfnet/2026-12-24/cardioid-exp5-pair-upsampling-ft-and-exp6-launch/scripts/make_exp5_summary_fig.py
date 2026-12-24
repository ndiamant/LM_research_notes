"""Render 3-panel summary figure for Exp 5 (co-lineage pair-window upsampling fine-tune).

Usage:
  pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml \
    python make_exp5_summary_fig.py <out.png>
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

OUT = Path("/scratch/users/diamant/smfnet_condition/exp5_pairs_ft")
R512_TSV = OUT / "confirm_r512_val_338.tsv"
VAL_P_SP = OUT / "scores_val_exp5_pairs_ep3_sampled.tsv"
VAL_C_SP = OUT / "scores_val_exp5_ctrl_ep3_sampled.tsv"
TR_P_SP = OUT / "scores_tr1218_exp5_pairs_ep3_sampled.tsv"
TR_C_SP = OUT / "scores_tr1218_exp5_ctrl_ep3_sampled.tsv"
META_TSV = OUT / "exp5_pair_windows_meta.tsv"


def main() -> None:
    out_path = Path(sys.argv[1])
    r512 = pd.read_csv(R512_TSV, sep="\t")
    vp = pd.read_csv(VAL_P_SP, sep="\t")
    vc = pd.read_csv(VAL_C_SP, sep="\t")
    tp = pd.read_csv(TR_P_SP, sep="\t")
    tc = pd.read_csv(TR_C_SP, sep="\t")
    meta = pd.read_csv(META_TSV, sep="\t")

    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.2), dpi=140)
    plt.subplots_adjust(wspace=0.33, left=0.055, right=0.985, top=0.85, bottom=0.18)

    # --- Panel A: Held-out val chr8+chr20 Likelihood Sp + R=512 Gap ---
    ax = axes[0]
    cats = ["All 1–7 kb\nLL Sp", "2–7 kb\nLL Sp", "2–7 kb\nlin_lin\nLL Sp", "2–7 kb\nSame−Disj\n(R=512)"]
    base_v = [0.0815, 0.0675, 0.0036, 0.0021]  # last is R=128 ep24 base
    ctrl_v = [0.0725, 0.0545, -0.0101, 0.0128]
    pair_v = [0.1057, 0.1001, 0.0445, 0.0208]
    x = np.arange(len(cats))
    w = 0.26

    ax.bar(x - w, base_v, w, color="#457b9d", label="Exp 4 ep24 (base)")
    ax.bar(x, ctrl_v, w, color="#e9c46a", label="Exp 5 ctrl ep3")
    ax.bar(x + w, pair_v, w, color="#2a9d8f", label="Exp 5 pairs ep3")
    ax.axhline(0, color="#666666", lw=0.8, ls="--")

    annots = [
        (0, 0.111, "+0.033*"),
        (1, 0.106, "+0.046*"),
        (2, 0.052, "+0.055***"),
        (3, 0.028, "+0.008*\n(p=3.9e-4)"),
    ]
    for xi, yi, txt in annots:
        ax.text(xi + w, yi, txt, ha="center", va="bottom", fontsize=7.0, color="#1d6f65", fontweight="bold")

    ax.set_xticks(x)
    ax.set_xticklabels(cats, fontsize=7.8)
    ax.set_ylabel("Held-out Val Score (Sp or Δr)", fontsize=9)
    ax.set_title("A. Held-out chr8+chr20: LL & R=512 gains", fontsize=9.8, fontweight="bold")
    ax.set_ylim(-0.02, 0.135)
    ax.legend(fontsize=7.3, loc="upper right", frameon=True)

    # --- Panel B: Generalization vs memorization audit (Delta = pairs - ctrl on 2-7 kb lin_lin) ---
    ax = axes[1]
    meta_same = set(zip(meta.loc[meta["pair_group"] == "same", "chrom"], meta.loc[meta["pair_group"] == "same", "p"], meta.loc[meta["pair_group"] == "same", "q"]))
    meta_all = set(zip(meta["chrom"], meta["p"], meta["q"]))
    tm = tp[["pair_id", "chrom", "p", "q", "ptype", "distance", "jaccard", "samp_r_uncond"]].merge(
        tc[["pair_id", "samp_r_uncond"]], on="pair_id", suffixes=("_p", "_c")
    ).dropna()
    tm["in_same"] = [((r.chrom, int(r.p), int(r.q)) in meta_same) for r in tm.itertuples(index=False)]
    tm["in_meta"] = [((r.chrom, int(r.p), int(r.q)) in meta_all) for r in tm.itertuples(index=False)]
    t27 = tm[(tm["ptype"] == "lin_lin") & (tm["distance"].between(2000, 7000))]

    groups = [
        ("Val Same\n(R=512)", r512.loc[r512["jaccard"] >= 0.5, "pairs_r512"] - r512.loc[r512["jaccard"] >= 0.5, "ctrl_r512"], "#2a9d8f"),
        ("Val Disj\n(R=512)", r512.loc[r512["jaccard"] == 0, "pairs_r512"] - r512.loc[r512["jaccard"] == 0, "ctrl_r512"], "#94d2bd"),
        ("Train Same\nNOT in meta", t27.loc[(t27["jaccard"] >= 0.5) & (~t27["in_same"]), "samp_r_uncond_p"] - t27.loc[(t27["jaccard"] >= 0.5) & (~t27["in_same"]), "samp_r_uncond_c"], "#264653"),
        ("Train Mid\nNOT in meta", t27.loc[(t27["jaccard"] > 0) & (t27["jaccard"] < 0.5) & (~t27["in_meta"]), "samp_r_uncond_p"] - t27.loc[(t27["jaccard"] > 0) & (t27["jaccard"] < 0.5) & (~t27["in_meta"]), "samp_r_uncond_c"], "#52796f"),
        ("Train Disj\nNOT in meta", t27.loc[(t27["jaccard"] == 0) & (~t27["in_meta"]), "samp_r_uncond_p"] - t27.loc[(t27["jaccard"] == 0) & (~t27["in_meta"]), "samp_r_uncond_c"], "#84a98c"),
        ("Train Same\nIN meta", t27.loc[(t27["jaccard"] >= 0.5) & (t27["in_same"]), "samp_r_uncond_p"] - t27.loc[(t27["jaccard"] >= 0.5) & (t27["in_same"]), "samp_r_uncond_c"], "#e76f51"),
    ]
    xb = np.arange(len(groups))
    means = [float(s.dropna().mean()) for _, s, _ in groups]
    ses = [float(s.dropna().sem()) for _, s, _ in groups]
    cols = [c for _, _, c in groups]
    ax.bar(xb, means, 0.62, yerr=ses, capsize=2.5, color=cols)
    ax.axhline(0, color="#666666", lw=0.8, ls="--")
    for xi, m, se in zip(xb, means, ses):
        ax.text(xi, m + se + 0.0012, f"{m:+.3f}", ha="center", va="bottom", fontsize=7.0, fontweight="bold")
    ax.set_xticks(xb)
    ax.set_xticklabels([g[0] for g in groups], fontsize=6.9)
    ax.set_ylabel("Δ sampled r  (pairs − ctrl)", fontsize=9)
    ax.set_title("B. Generalization vs locus memorization (2–7 kb)", fontsize=9.8, fontweight="bold")
    ax.set_ylim(-0.003, 0.039)

    # --- Panel C: Cross-validated calibration Q1..Q5 (Val) ---
    ax = axes[2]
    vm = vp[["pair_id", "r1_b3_pool", "r2_b3_pool", "samp_r_uncond"]].merge(
        vc[["pair_id", "samp_r_uncond"]], on="pair_id", suffixes=("_p", "_c")
    ).dropna()
    vm["q"] = pd.qcut(vm["r1_b3_pool"], 5, labels=["Q1", "Q2", "Q3", "Q4", "Q5"])
    qs = ["Q1", "Q2", "Q3", "Q4", "Q5"]
    xq = np.arange(len(qs))
    r2_m = [vm.loc[vm["q"] == q, "r2_b3_pool"].mean() for q in qs]
    r2_se = [vm.loc[vm["q"] == q, "r2_b3_pool"].sem() for q in qs]
    c_m = [vm.loc[vm["q"] == q, "samp_r_uncond_c"].mean() for q in qs]
    c_se = [vm.loc[vm["q"] == q, "samp_r_uncond_c"].sem() for q in qs]
    p_m = [vm.loc[vm["q"] == q, "samp_r_uncond_p"].mean() for q in qs]
    p_se = [vm.loc[vm["q"] == q, "samp_r_uncond_p"].sem() for q in qs]

    ax.errorbar(xq, r2_m, yerr=r2_se, fmt="o-", color="#264653", lw=1.8, capsize=3, label="Real half-2 (r2_b3)")
    ax.errorbar(xq, p_m, yerr=p_se, fmt="s-", color="#2a9d8f", lw=1.8, capsize=3, label="Exp 5 pairs (0.47×)")
    ax.errorbar(xq, c_m, yerr=c_se, fmt="^--", color="#e9c46a", lw=1.6, capsize=3, label="Exp 5 ctrl (0.31×)")
    for i, (rv, pv) in enumerate(zip(r2_m, p_m)):
        ax.text(i, pv + p_se[i] + 0.003, f"{pv/rv:.2f}×", ha="center", fontsize=7.0, color="#1d6f65", fontweight="bold")
    ax.axhline(0, color="#666666", lw=0.8, ls="--")
    ax.set_xticks(xq)
    ax.set_xticklabels([f"{q}\n(r1)" for q in qs], fontsize=8.2)
    ax.set_ylabel("Mean pair correlation r", fontsize=9)
    ax.set_title("C. Val calibration lift & 1.5k lineage check", fontsize=9.8, fontweight="bold")
    ax.set_ylim(-0.018, 0.115)
    ax.legend(fontsize=7.2, loc="upper left", frameon=True)
    ax.text(
        0.98, 0.03,
        "1.5k lin (CFG w=3): NNLS Δr +0.865→+0.877 | slope 0.46→0.61 | d_pb0 +0.070→+0.088",
        transform=ax.transAxes, ha="right", va="bottom", fontsize=6.1,
        bbox=dict(boxstyle="round,pad=0.25", fc="#f7f7f7", ec="#cccccc"),
    )

    fig.suptitle("Cardioid Exp 5 (Co-Lineage Pair-Window Upsampling Fine-Tune vs Control, 4 × 2k steps off Exp 4 ep24)",
                 fontsize=10.8, fontweight="bold", y=0.97)

    tmp = out_path.with_suffix(".raw.png")
    fig.savefig(tmp, dpi=140)
    plt.close(fig)
    Image.open(tmp).convert("RGB").quantize(256).save(out_path, optimize=True)
    tmp.unlink()
    print(f"Wrote {out_path} ({out_path.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
