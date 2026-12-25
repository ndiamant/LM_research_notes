#!/usr/bin/env python
"""Plot the Exp 0 cross-modal lift trajectories from the Lightning CSV logger.

Usage (from the SMFNet checkout, which has matplotlib and Pillow):

    CONDA_OVERRIDE_CUDA=12 pixi run -e cpu python \
        projects/smfnet/2026-12-25/chromsmf-two-channel-loader-and-exp0-100ep/plot_lifts.py \
        /scratch/diamant/chromsmf/models/chromsmf_s2_2ch_cnn_unet_attn_muon_ema_k9_dilated_uniform_100ep/csv/metrics.csv \
        projects/smfnet/2026-12-25/chromsmf-two-channel-loader-and-exp0-100ep/cross_modal_lift.png
"""

import csv
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image

# dataviz reference palette, light surface, categorical slots 1 and 2.
GENOME = "#257de0"
CRE = "#f47230"
TEXT = "#191919"
MUTED = "#666666"


def main(metrics_csv: str, out_png: str) -> None:
    with open(metrics_csv) as handle:
        rows = [r for r in csv.DictReader(handle) if r["val/loss"]]
    epochs = [int(r["epoch"]) for r in rows]
    series = {
        key: [float(r[f"val/{key}"]) for r in rows]
        for key in (
            "lift_smf_given_pol2",
            "lift_smf_given_pol2_cre",
            "lift_pol2_given_smf",
            "lift_pol2_given_smf_cre",
        )
    }

    fig, axes = plt.subplots(1, 2, figsize=(8.2, 3.3), dpi=140, sharex=True)
    panels = [
        (axes[0], "SMF predicted with Pol II revealed", "lift_smf_given_pol2"),
        (axes[1], "Pol II predicted with SMF revealed", "lift_pol2_given_smf"),
    ]
    for ax, title, key in panels:
        ax.axhline(0.0, color=MUTED, lw=0.8, alpha=0.5)
        ax.plot(epochs, series[key], color=GENOME, lw=2.0)
        ax.plot(epochs, series[key + "_cre"], color=CRE, lw=2.0)
        ax.annotate(
            "CRE windows",
            (epochs[-1], series[key + "_cre"][-1]),
            xytext=(-4, 7),
            textcoords="offset points",
            ha="right",
            color=CRE,
            fontsize=9,
            fontweight="medium",
        )
        ax.annotate(
            "genome-wide",
            (epochs[-1], series[key][-1]),
            xytext=(-4, -14),
            textcoords="offset points",
            ha="right",
            color=GENOME,
            fontsize=9,
            fontweight="medium",
        )
        ax.set_title(title, fontsize=10, color=TEXT, pad=8)
        ax.set_xlabel("epoch", fontsize=9, color=MUTED)
        ax.grid(axis="y", color="#e6e6e6", lw=0.8)
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_color("#cccccc")
        ax.tick_params(colors=MUTED, labelsize=8)

    axes[0].set_ylabel("lift (nats/site)", fontsize=9, color=MUTED)
    fig.tight_layout()
    fig.savefig(out_png, facecolor="white")
    Image.open(out_png).convert("RGB").quantize(256).save(out_png, optimize=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
