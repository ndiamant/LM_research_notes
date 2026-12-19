"""Plot 3-page PDF and preview PNG from motif_footprints_5bp.tsv."""

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from PIL import Image

OUT_DIR = Path("/scratch/users/diamant/smfnet_condition/eval_v1/motif_footprints")
MATRICES_JSON = "/scratch/users/diamant/smfnet_condition/eval_v1/cardioid_motif_matrices.json"
MOTIF_ORDER = [
    ("CTCF", 0.90, "Architectural"),
    ("NRF1", 0.90, "Promoter"),
    ("REST", 0.85, "Repressor"),
    ("GATA4", 0.95, "Pre-cardiac meso"),
    ("EOMES", 0.95, "Mesendoderm"),
    ("TEAD4", 0.95, "Mesoderm / YAP"),
    ("FOXA2", 0.95, "Endoderm"),
    ("TFAP2A", 0.90, "Ectoderm (Ci_28)"),
    ("OCT4::SOX2", 0.90, "Pluripotent"),
]
FLANK = 200
C_F, C_P = "#1f77b4", "#d62728"

mats = json.loads(Path(MATRICES_JSON).read_text())
table = pd.read_csv(OUT_DIR / "motif_footprints_5bp.tsv", sep="\t")
centers = np.sort(table["bin_center_bp"].unique())

print("=== Real (b_m-matched) vs SMFNet 5 bp footprint profile correlation ([-200, +200] bp) ===")
corr_summary = {}
for name, _, _ in MOTIF_ORDER:
    sub = table[(table["motif"] == name) & (table["mode"] == "relative_pp")]
    rf = sub[sub["track"] == "real_match_father"]["mean"].values
    rp = sub[sub["track"] == "real_match_proband"]["mean"].values
    sf = sub[sub["track"] == "samp_father"]["mean"].values
    sp = sub[sub["track"] == "samp_proband"]["mean"].values
    ok = np.isfinite(rf) & np.isfinite(rp) & np.isfinite(sf) & np.isfinite(sp)
    r_f = float(np.corrcoef(rf[ok], sf[ok])[0, 1])
    r_p = float(np.corrcoef(rp[ok], sp[ok])[0, 1])
    r_pool = float(np.corrcoef(0.5 * (rf[ok] + rp[ok]), 0.5 * (sf[ok] + sp[ok]))[0, 1])
    corr_summary[name] = (r_pool, r_f, r_p)
    c_idx = (np.abs(centers) <= 10) & ok
    f_idx = (np.abs(centers) >= 25) & (np.abs(centers) <= 60) & ok
    dip_r = float(0.5 * (rf + rp)[f_idx].max() - 0.5 * (rf + rp)[c_idx].min())
    dip_s = float(0.5 * (sf + sp)[f_idx].max() - 0.5 * (sf + sp)[c_idx].min())
    print(f"  {name:12s}: profile r={r_pool:+.3f} (father {r_f:+.3f}, proband {r_p:+.3f}) | central dip: real={dip_r:+.1f} pp, SMFNet={dip_s:+.1f} pp")

pdf_path = OUT_DIR / "cardioid_motif_footprints_5bp.pdf"
with PdfPages(pdf_path) as pdf:
    # PAGE 1: 3x3 Overlay — Relative to region mean (pp)
    fig, axes = plt.subplots(3, 3, figsize=(13.5, 9.8), sharex=True)
    for ax, (name, thr, role) in zip(axes.flat, MOTIF_ORDER):
        sub = table[(table["motif"] == name) & (table["mode"] == "relative_pp")]
        half = sub["width_bp"].iloc[0] / 2.0
        n_reg = int(sub["n_regions"].iloc[0])
        ax.axvspan(-half, half, color="#e6e6e6", lw=0, zorder=0)
        ax.axhline(0, color="0.55", lw=0.7, ls=":")
        for cname, col in (("father", C_F), ("proband", C_P)):
            rm = sub[sub["track"] == f"real_match_{cname}"]
            sm = sub[sub["track"] == f"samp_{cname}"]
            ax.fill_between(rm["bin_center_bp"], rm["ci_lo"], rm["ci_hi"], color=col, alpha=0.14, lw=0)
            ax.plot(rm["bin_center_bp"], rm["mean"], color=col, lw=1.7, ls="-")
            ax.plot(sm["bin_center_bp"], sm["mean"], color=col, lw=1.6, ls="--")
        r_pool = corr_summary[name][0]
        ax.set_title(f"{name} ({mats[name]['jaspar_id']}) — {role}", fontsize=9.5, fontweight="bold")
        ax.text(0.97, 0.94, f"n={n_reg}, r={r_pool:.2f}", transform=ax.transAxes, ha="right", va="top",
                fontsize=8, bbox=dict(boxstyle="round,pad=0.2", fc="white", alpha=0.82))
        ax.set_xlim(-FLANK, FLANK)
        ax.set_xticks([-200, -100, 0, 100, 200])
        ax.grid(alpha=0.18)
    for ax in axes[-1, :]:
        ax.set_xlabel("Strand-oriented distance to motif centre (bp)", fontsize=9)
    for ax in axes[:, 0]:
        ax.set_ylabel("m6A accessibility relative\nto 1 kb region mean (pp)", fontsize=9)
    handles = [
        Line2D([], [], color=C_F, lw=1.8, ls="-", label="Observed Father (002_3, b_m-matched)"),
        Line2D([], [], color=C_P, lw=1.8, ls="-", label="Observed Proband (002_1, b_m-matched)"),
        Line2D([], [], color=C_F, lw=1.8, ls="--", label="SMFNet Sampled Father (cond=0)"),
        Line2D([], [], color=C_P, lw=1.8, ls="--", label="SMFNet Sampled Proband (cond=1)"),
    ]
    fig.legend(handles=handles, loc="upper center", ncol=2, frameon=True, fontsize=9, bbox_to_anchor=(0.5, 0.965))
    fig.suptitle(
        "Endogenous TF motif footprints on held-out val chroms (chr8, chr20) — 5 bp bins, relative to region mean",
        fontsize=12, fontweight="bold", y=0.995,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.915])
    pdf.savefig(fig, bbox_inches="tight", dpi=140)
    raw_png = OUT_DIR / "cardioid_motif_footprints_5bp.raw.png"
    fig.savefig(raw_png, bbox_inches="tight", dpi=120)
    plt.close(fig)
    q_png = OUT_DIR / "cardioid_motif_footprints_5bp.png"
    Image.open(raw_png).convert("RGB").quantize(256).save(q_png, optimize=True)
    raw_png.unlink()
    print(f"Saved preview PNG: {q_png} ({q_png.stat().st_size / 1024:.1f} KB)")

    # PAGE 2: 3x3 Absolute m6A accessibility (%)
    fig, axes = plt.subplots(3, 3, figsize=(13.5, 9.8), sharex=True)
    for ax, (name, thr, role) in zip(axes.flat, MOTIF_ORDER):
        sub = table[(table["motif"] == name) & (table["mode"] == "absolute_pct")]
        half = sub["width_bp"].iloc[0] / 2.0
        n_reg = int(sub["n_regions"].iloc[0])
        ax.axvspan(-half, half, color="#e6e6e6", lw=0, zorder=0)
        for cname, col in (("father", C_F), ("proband", C_P)):
            rr = sub[sub["track"] == f"real_raw_{cname}"]
            rm = sub[sub["track"] == f"real_match_{cname}"]
            sm = sub[sub["track"] == f"samp_{cname}"]
            ax.plot(rr["bin_center_bp"], rr["mean"], color=col, lw=1.0, ls=":", alpha=0.65)
            ax.fill_between(rm["bin_center_bp"], rm["ci_lo"], rm["ci_hi"], color=col, alpha=0.12, lw=0)
            ax.plot(rm["bin_center_bp"], rm["mean"], color=col, lw=1.7, ls="-")
            ax.plot(sm["bin_center_bp"], sm["mean"], color=col, lw=1.6, ls="--")
        ax.set_title(f"{name} ({mats[name]['jaspar_id']}) — {role} (n={n_reg})", fontsize=9.5, fontweight="bold")
        ax.set_xlim(-FLANK, FLANK)
        ax.set_xticks([-200, -100, 0, 100, 200])
        ax.grid(alpha=0.18)
    for ax in axes[-1, :]:
        ax.set_xlabel("Strand-oriented distance to motif centre (bp)", fontsize=9)
    for ax in axes[:, 0]:
        ax.set_ylabel("Absolute m6A accessibility (%)", fontsize=9)
    handles2 = [
        Line2D([], [], color=C_F, lw=1.8, ls="-", label="Observed Father (b_m-matched)"),
        Line2D([], [], color=C_P, lw=1.8, ls="-", label="Observed Proband (b_m-matched)"),
        Line2D([], [], color=C_F, lw=1.1, ls=":", label="Observed Father (raw)"),
        Line2D([], [], color=C_P, lw=1.1, ls=":", label="Observed Proband (raw)"),
        Line2D([], [], color=C_F, lw=1.8, ls="--", label="SMFNet Sampled Father (cond=0)"),
        Line2D([], [], color=C_P, lw=1.8, ls="--", label="SMFNet Sampled Proband (cond=1)"),
    ]
    fig.legend(handles=handles2, loc="upper center", ncol=3, frameon=True, fontsize=8.5, bbox_to_anchor=(0.5, 0.965))
    fig.suptitle(
        "Endogenous TF motif footprints (chr8, chr20) — 5 bp bins, absolute m6A accessibility (%)",
        fontsize=12, fontweight="bold", y=0.995,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.91])
    pdf.savefig(fig, bbox_inches="tight", dpi=140)
    plt.close(fig)

    # PAGE 3: Supp. Fig. 4 style — Row 1 Observed (b_m-matched), Row 2 SMFNet, shared y-axis per motif
    fig, axes = plt.subplots(2, len(MOTIF_ORDER), figsize=(18.5, 5.2), sharex=True, sharey="col")
    for col_i, (name, thr, role) in enumerate(MOTIF_ORDER):
        sub = table[(table["motif"] == name) & (table["mode"] == "relative_pp")]
        half = sub["width_bp"].iloc[0] / 2.0
        n_reg = int(sub["n_regions"].iloc[0])
        for row_i, (prefix, rlabel) in enumerate((("real_match", "Observed\n(b_m-matched)"), ("samp", "SMFNet\n(sampled)"))):
            ax = axes[row_i, col_i]
            ax.axvspan(-half, half, color="#e6e6e6", lw=0, zorder=0)
            ax.axhline(0, color="0.55", lw=0.7, ls=":")
            for cname, col in (("father", C_F), ("proband", C_P)):
                line = sub[sub["track"] == f"{prefix}_{cname}"]
                ax.fill_between(line["bin_center_bp"], line["ci_lo"], line["ci_hi"], color=col, alpha=0.16, lw=0)
                ax.plot(line["bin_center_bp"], line["mean"], color=col, lw=1.4)
            ax.set_xlim(-FLANK, FLANK)
            ax.set_xticks([-200, 0, 200])
            ax.tick_params(labelsize=7.5)
            ax.grid(alpha=0.18)
            if row_i == 0:
                ax.set_title(f"{name}\n({role}, n={n_reg})", fontsize=8.5, fontweight="bold")
            if row_i == 1:
                ax.set_xlabel("Dist (bp)", fontsize=8)
            if col_i == 0:
                ax.set_ylabel(f"{rlabel}\nΔ m6A (pp)", fontsize=8.5)
    fig.legend(
        handles=[
            Line2D([], [], color=C_F, lw=1.6, label="Father (002_3 / cond=0)"),
            Line2D([], [], color=C_P, lw=1.6, label="Proband (002_1 / cond=1)"),
        ],
        loc="upper center", ncol=2, frameon=True, fontsize=9, bbox_to_anchor=(0.5, 0.97),
    )
    fig.suptitle(
        "Supp. Fig. 4 style: Observed (b_m-matched) vs SMFNet motif footprints (5 bp bins, chr8+chr20)",
        fontsize=11.5, fontweight="bold", y=1.01,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.90])
    pdf.savefig(fig, bbox_inches="tight", dpi=140)
    plt.close(fig)

print(f"Saved 3-page PDF to {pdf_path}")
