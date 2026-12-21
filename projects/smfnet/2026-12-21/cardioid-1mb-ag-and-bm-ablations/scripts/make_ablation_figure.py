"""Render 2x2 summary figure for the cardioid 1 kb controlled ablations (Exp 0 -> Exp 1 -> Exp 2)."""

from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image
from scipy import stats

sys.path.insert(0, "/scratch/users/diamant/smfnet_condition/eval_1mb_v1")
from score_cellstate_cpu import ELEMS_PKL, LINEAGE_GROUPS, PEAKS_DIR, bitmask_to_matrix, load_paired_val_elements

OUT_DIR = Path("/home/users/diamant/repos/LM_research_notes/projects/smfnet/2026-12-21/cardioid-1mb-ag-and-bm-ablations")
OUT_PNG = OUT_DIR / "ablation_exp0_exp1_exp2_summary.png"


def main() -> None:
    df_lin = pd.read_csv("/scratch/users/diamant/smfnet_condition/eval_1mb_bm_v1/lineage_specific_1500_eval.tsv", sep="\t")
    el_val = load_paired_val_elements(pd.read_pickle(ELEMS_PKL))
    el_ok = el_val.dropna(subset=["pi_0", "pi_1", "pb0_0", "pb0_1"]).copy()
    lin_all = el_ok[(el_ok["n_sets"].between(2, 8)) & (~el_ok["in_dom"])].copy()
    lin_all["base_pi"] = 0.5 * (lin_all["pi_0"] + lin_all["pi_1"])
    lin_all["base_pb0"] = 0.5 * (lin_all["pb0_0"] + lin_all["pb0_1"])
    X_la = np.column_stack([
        np.ones(len(lin_all)),
        lin_all["base_pi"], lin_all["base_pi"] ** 2, lin_all["base_pi"] ** 3,
        lin_all["base_pb0"], lin_all["base_pb0"] ** 2, lin_all["base_pb0"] ** 3,
        lin_all["n_sets"],
    ])
    lin_all["d_pb0_ctrl"] = lin_all["d_pb0"].to_numpy() - X_la @ np.linalg.lstsq(X_la, lin_all["d_pb0"].to_numpy(), rcond=None)[0]

    cluster_names = [f.name.replace("_peaks_bpnet.narrowPeak", "") for f in sorted(PEAKS_DIR.glob("Ci_*_peaks_bpnet.narrowPeak"))]
    c2l = {c: g for g, cs in LINEAGE_GROUPS.items() for c in cs}
    X_all = bitmask_to_matrix(lin_all["bitmask"].to_numpy())
    X_sub = bitmask_to_matrix(df_lin["bitmask"].to_numpy())
    real_28 = np.array([lin_all["d_pb0_ctrl"].to_numpy()[X_all[:, k] > 0.5].mean() for k in range(28)])
    pred2_28_w3 = np.array([df_lin["Exp2_1Mb_bm_dc_CFG w=3.0"].to_numpy()[X_sub[:, k] > 0.5].mean() for k in range(28)])

    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2), dpi=130)
    models = ["Exp 0\n(2 kb)", "Exp 1\n(+1 Mb AG)", "Exp 2\n(+1 Mb + b_m)"]
    x = np.arange(3)
    w = 0.25

    # Panel A: Per-region non-domain differential r (kept_n10, n=2,458)
    ax = axes[0, 0]
    r_core_w1 = [0.0421, 0.0835, 0.1048]
    r_core_w3 = [0.0692, 0.1117, 0.1450]
    r_win_w3 = [0.0251, 0.0725, 0.1407]
    b1 = ax.bar(x - w, r_core_w1, width=w, color="#8ecae6", edgecolor="0.25", label="Partial r(core), w=1.0")
    b2 = ax.bar(x,     r_core_w3, width=w, color="#219ebc", edgecolor="0.25", label="Partial r(core), CFG w=3")
    b3 = ax.bar(x + w, r_win_w3,  width=w, color="#023047", edgecolor="0.25", label="Partial r(win),  CFG w=3")
    for bars in (b1, b2, b3):
        for bar in bars:
            h = bar.get_height()
            ax.text(bar.get_x() + bar.get_width() / 2, h + 0.003, f"{h:.3f}", ha="center", va="bottom", fontsize=7.5)
    ax.set_xticks(x)
    ax.set_xticklabels(models, fontsize=9)
    ax.set_ylim(0, 0.185)
    ax.set_ylabel("Partial Pearson r (non-domain val)")
    ax.set_title("A. Per-region differential accuracy (kept_n10, n=2,458)", fontsize=10, fontweight="bold")
    ax.legend(fontsize=8, loc="upper left", framealpha=0.9)
    ax.grid(axis="y", alpha=0.25)

    # Panel B: Enzyme artifact elimination
    ax = axes[0, 1]
    bg_db = [0.213, 0.213, 0.003]
    open_bias_w1 = [0.256, 0.270, 0.019]
    open_bias_w3 = [0.345, 0.348, 0.039]
    b1 = ax.bar(x - w, bg_db,        width=w, color="#e76f51", edgecolor="0.25", label="|BG Δb_m| (logits)")
    b2 = ax.bar(x,     open_bias_w1, width=w, color="#f4a261", edgecolor="0.25", label="|r(d_core, open)|, w=1.0")
    b3 = ax.bar(x + w, open_bias_w3, width=w, color="#e9c46a", edgecolor="0.25", label="|r(d_core, open)|, CFG w=3")
    for bars in (b1, b2, b3):
        for bar in bars:
            h = bar.get_height()
            ax.text(bar.get_x() + bar.get_width() / 2, h + 0.007, f"{h:.3f}", ha="center", va="bottom", fontsize=7.5)
    ax.set_xticks(x)
    ax.set_xticklabels(models, fontsize=9)
    ax.set_ylim(0, 0.43)
    ax.set_ylabel("Magnitude of enzyme artifact (lower = cleaner)")
    ax.set_title("B. Global Hia5 b_m & openness-slope artifact removed", fontsize=10, fontweight="bold")
    ax.legend(fontsize=8, loc="upper right", framealpha=0.9)
    ax.grid(axis="y", alpha=0.25)

    # Panel C: RAW 28-cluster cell-state shift on 1,500 lineage-specific peaks (2<=n_sets<=8)
    ax = axes[1, 0]
    r28_w1_sub = [0.538, 0.659, 0.774]
    r28_w3_all = [0.748, 0.852, 0.885]
    r9_nnls = [0.730, 0.398, 0.798]
    b1 = ax.bar(x - w, r28_w1_sub, width=w, color="#a7c957", edgecolor="0.25", label="28-cl RAW w=1 (vs same 1.5k)")
    b2 = ax.bar(x,     r28_w3_all, width=w, color="#386641", edgecolor="0.25", label="28-cl RAW CFG w=3 (vs all 2..8)")
    b3 = ax.bar(x + w, r9_nnls,    width=w, color="#bc4749", edgecolor="0.25", label="9-lineage NNLS Δ% (w=1)")
    for bars in (b1, b2, b3):
        for bar in bars:
            h = bar.get_height()
            ax.text(bar.get_x() + bar.get_width() / 2, h + 0.015, f"{h:.2f}", ha="center", va="bottom", fontsize=7.5)
    ax.set_xticks(x)
    ax.set_xticklabels(models, fontsize=9)
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("Pearson r (RAW, no post-hoc residualization)")
    ax.set_title("C. Lineage-specific peaks (2≤n_sets≤8, n=1,500): cell-state shift", fontsize=10, fontweight="bold")
    ax.legend(fontsize=7.8, loc="lower right", framealpha=0.9)
    ax.grid(axis="y", alpha=0.25)

    # Panel D: Scatter of Exp 2 RAW CFG w=3 vs real ALL-val 2..8 across all 28 Ci_* clusters
    ax = axes[1, 1]
    lin_palette = {
        "pacemaker_CM": "#d62728",
        "endoderm": "#ff7f0e",
        "ectoderm": "#9467bd",
        "pluripotent": "#1f77b4",
        "pre_cardiac_meso": "#2ca02c",
        "mesendoderm": "#17becf",
        "epicardial_mesench": "#8c564b",
        "vCM": "#e377c2",
        "endothelial": "#7f7f7f",
        "other": "#bbbbbb",
    }
    plotted = set()
    for k, cname in enumerate(cluster_names):
        lg = c2l.get(cname, "other")
        lbl = lg if lg not in plotted else None
        plotted.add(lg)
        ax.scatter(
            real_28[k] * 100, pred2_28_w3[k] * 100,
            color=lin_palette[lg], s=48, edgecolor="0.2", lw=0.6, label=lbl, zorder=3,
        )
        if cname in ("Ci_29", "Ci_10", "Ci_19", "Ci_28", "Ci_20", "Ci_16", "Ci_6", "Ci_13"):
            ax.annotate(cname, (real_28[k] * 100, pred2_28_w3[k] * 100), xytext=(4, 3), textcoords="offset points", fontsize=7)
    r_sc, p_sc = stats.pearsonr(real_28, pred2_28_w3)
    m_fit, b_fit = np.polyfit(real_28 * 100, pred2_28_w3 * 100, 1)
    xs = np.linspace(real_28.min() * 100, real_28.max() * 100, 50)
    ax.plot(xs, m_fit * xs + b_fit, color="0.3", ls="--", lw=1.2, zorder=2)
    ax.axhline(0, color="0.7", lw=0.8, ls=":")
    ax.axvline(0, color="0.7", lw=0.8, ls=":")
    ax.set_xlabel("Real b_m-controlled d_pb0 shift (×10⁻², all val 2≤n_sets≤8)")
    ax.set_ylabel("Exp 2 RAW CFG w=3 d_core (×10⁻², b_m=0)")
    ax.set_title(f"D. Exp 2 RAW 28-cluster shift (r = +{r_sc:.3f}, p = {p_sc:.1e})", fontsize=10, fontweight="bold")
    ax.legend(fontsize=6.6, loc="upper left", ncol=2, framealpha=0.88)
    ax.grid(alpha=0.25)

    fig.suptitle("Cardioid Day-3.5 Controlled 1 kb Ablations: Exp 0 (2 kb) → Exp 1 (+1 Mb AG) → Exp 2 (+1 Mb AG + b_m)", fontsize=12, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    tmp_png = OUT_DIR / "_tmp_summary.png"
    fig.savefig(tmp_png, dpi=130)
    plt.close(fig)
    Image.open(tmp_png).convert("RGB").quantize(256).save(OUT_PNG, optimize=True)
    tmp_png.unlink()
    print(f"Saved {OUT_PNG} ({OUT_PNG.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
