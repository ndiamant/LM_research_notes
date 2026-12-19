"""Endogenous TF motif footprint aggregation on held-out val chroms (chr8 + chr20):
Observed (002_3 father & 002_1 proband, b_m-matched and raw) vs SMFNet (epoch 97, cond 0 & 1).

Adapted from ~/repos/SMFNet/paper_analysis/prep/motif_aggregate.py and
figures/supp_fig4_motif_aggregate.py for Fiber-seq m6A with 5 bp bins over +/-200 bp.
"""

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
import torch
from pyfaidx import Fasta

from smf_net.cli import load_model_for_inference
from smf_net.data import dna_str_to_tensor
from smf_net.figwig_data import MoleculeLanes

CKPT = (
    "/scratch/users/diamant/smf_models/"
    "cardioid_002_cond_fiberseq_figwig_alphagenome_unet_attn_muon_ema_k9_dilated_ci_n10_scratch_floor85_100ep/"
    "epoch97-step104370.ckpt"
)
FASTA = "/scratch/groups/btrippe/ndiamant/reference/hg38.fa"
FIGWIG_0 = "/scratch/users/diamant/fiberseq/002_3/figwig"
FIGWIG_1 = "/scratch/users/diamant/fiberseq/002_1/figwig"
EFF_0 = "/scratch/users/diamant/smfnet_condition/diff_bench/eff_002_3"
EFF_1 = "/scratch/users/diamant/smfnet_condition/diff_bench/eff_002_1"
BENCH_TSV = "/scratch/users/diamant/smfnet_condition/diff_bench/val_diff_benchmark_chr8_chr20.tsv"
MATRICES_JSON = "/scratch/users/diamant/smfnet_condition/eval_v1/cardioid_motif_matrices.json"
OUT_DIR = Path("/scratch/users/diamant/smfnet_condition/eval_v1/motif_footprints")

# Ordered by biological group (architectural/repressor, cardiac mesoderm, endoderm/ectoderm/pluripotent)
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
MAX_REGIONS_PER_MOTIF = 400
FLANK = 200
BIN = 5
RESAMPLES = 500
R_SAMP = 64

_CODES = np.full(256, -1, dtype=np.int8)
_CODES[np.frombuffer(b"ACGT", dtype=np.uint8)] = [0, 1, 2, 3]


def match_by_b(b0: np.ndarray, b1: np.ndarray, caliper: float = 0.15):
    o0, o1 = np.argsort(b0), np.argsort(b1)
    i = j = 0
    m0, m1 = [], []
    while i < len(o0) and j < len(o1):
        diff = b0[o0[i]] - b1[o1[j]]
        if abs(diff) <= caliper:
            m0.append(o0[i])
            m1.append(o1[j])
            i += 1
            j += 1
        elif diff < 0:
            i += 1
        else:
            j += 1
    return np.array(m0, dtype=np.int64), np.array(m1, dtype=np.int64)


def find_best_hit_per_region(dna_mat: np.ndarray, pwm: np.ndarray, threshold: float):
    """For each region, find the single highest-scoring hit with center in [FLANK, 1024-FLANK).
    Returns dict: region_idx -> (score, center, strand). Using 1 best hit per region avoids
    palindromic double-counting and keeps regions independent for bootstrapping."""
    L = pwm.shape[1]
    low, high = pwm.min(0).sum(), pwm.max(0).sum()
    s_lo = max(0, int(np.ceil(FLANK - (L - 1) / 2)))
    s_hi = min(1024 - L, int(np.floor((1024 - FLANK) - (L - 1) / 2)))
    sub = dna_mat[:, s_lo : s_hi + L]
    win = np.lib.stride_tricks.sliding_window_view(sub, L, axis=1)
    valid = (win >= 0).all(-1)
    safe = np.clip(win, 0, 3)

    sc_f = np.where(valid, (pwm[safe, np.arange(L)].sum(-1) - low) / (high - low), -1.0)
    rc = pwm[::-1, ::-1]
    sc_r = np.where(valid, (rc[safe, np.arange(L)].sum(-1) - low) / (high - low), -1.0)

    is_f = sc_f >= sc_r
    best_sc = np.where(is_f, sc_f, sc_r)
    pos_idx = best_sc.argmax(axis=1)
    row_sc = best_sc[np.arange(len(dna_mat)), pos_idx]
    row_strand = np.where(is_f[np.arange(len(dna_mat)), pos_idx], 1, -1)
    row_center = s_lo + pos_idx + (L - 1) / 2.0

    hits = {}
    for ridx in np.flatnonzero(row_sc >= threshold):
        hits[int(ridx)] = (float(row_sc[ridx]), float(row_center[ridx]), int(row_strand[ridx]))
    return hits


def bootstrap_bins(per_region_sum: np.ndarray, per_region_cnt: np.ndarray, rng: np.random.Generator):
    """per_region_sum/cnt: (n_regions, n_bins) -> (mean, ci_lo, ci_hi)."""
    n_reg = len(per_region_sum)
    tot_sum = per_region_sum.sum(0)
    tot_cnt = per_region_cnt.sum(0)
    mean = np.where(tot_cnt > 0, tot_sum / np.maximum(tot_cnt, 1), np.nan)
    w = rng.multinomial(n_reg, np.full(n_reg, 1.0 / n_reg), size=RESAMPLES)
    b_sum = w @ per_region_sum
    b_cnt = w @ per_region_cnt
    with np.errstate(invalid="ignore", divide="ignore"):
        boot = b_sum / b_cnt
    lo, hi = np.nanpercentile(boot, [2.5, 97.5], axis=0)
    return mean, lo, hi


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    mats = json.loads(Path(MATRICES_JSON).read_text())
    pwms = {}
    for name, e in mats.items():
        c = np.array([e["pfm"][b] for b in "ACGT"], dtype=float) + 0.25
        pwms[name] = np.log2(c / c.sum(0) / 0.25)

    bench = pd.read_csv(BENCH_TSV, sep="\t")
    fasta = Fasta(FASTA, as_raw=True, sequence_always_upper=True)

    print(f"Loading 1,024 bp SMF DNA for {len(bench)} active val windows...", flush=True)
    dnas_smf = []
    for _, r in bench.iterrows():
        mid = (int(r.start) + int(r.end)) // 2
        s = str(fasta[r.chrom][mid - 512 : mid + 512])
        dnas_smf.append(_CODES[np.frombuffer(s.encode(), dtype=np.uint8)])
    dna_mat = np.stack(dnas_smf, axis=0)

    # Scan each motif and keep up to MAX_REGIONS_PER_MOTIF top-scoring regions (ties broken deterministically)
    rng = np.random.default_rng(0)
    motif_hits: dict[str, list[tuple[int, float, float, int]]] = {}
    needed_regions: set[int] = set()
    for name, thr, role in MOTIF_ORDER:
        hits = find_best_hit_per_region(dna_mat, pwms[name], thr)
        # Sort by score descending, break ties randomly with seeded rng
        items = list(hits.items())
        order = np.lexsort((rng.random(len(items)), [-v[0] for _, v in items]))
        picked = [(items[k][0], *items[k][1]) for k in order[:MAX_REGIONS_PER_MOTIF]]
        motif_hits[name] = picked
        for ridx, _, _, _ in picked:
            needed_regions.add(ridx)
        min_s = min(p[1] for p in picked) if picked else np.nan
        print(f"  {name:12s} ({role:16s}): {len(hits):5d} >= {thr:.2f} -> kept {len(picked):4d} (min score {min_s:.3f})", flush=True)

    region_list = sorted(needed_regions)
    ridx_to_pos = {ridx: i for i, ridx in enumerate(region_list)}
    print(f"Total unique active val windows to sample & load: {len(region_list)}", flush=True)

    # Sample selected regions on H100 (cond=0 father, cond=1 proband, w=1.0, R=64)
    model = load_model_for_inference(CKPT, "cuda")
    dna_2048 = []
    at_masks = []
    for ridx in region_list:
        r = bench.iloc[ridx]
        mid = (int(r.start) + int(r.end)) // 2
        seq = str(fasta[r.chrom][mid - 1024 : mid + 1024])
        dna_2048.append(dna_str_to_tensor(seq))
        s = np.frombuffer(seq[512:1536].encode(), dtype=np.uint8)
        at_masks.append((s == ord("A")) | (s == ord("T")))
    dna_tensor = torch.stack(dna_2048, dim=0)
    at_masks = np.stack(at_masks, axis=0)  # (U, 1024)

    # Per-site accessibility means (U, 1024) float32 (NaN at non-AT or uncalled)
    samp_mean = {}
    B = 64
    for cname, cond in (("father", 0), ("proband", 1)):
        means = np.full((len(region_list), 1024), np.nan, dtype=np.float32)
        for s0 in range(0, len(region_list), B):
            s1 = min(s0 + B, len(region_list))
            gen = torch.Generator(device="cuda").manual_seed(2000 + s0)
            out = model.sample(
                dna_tensor[s0:s1],
                reads_per_region=R_SAMP,
                sample_steps=32,
                generator=gen,
                compute_dtype=torch.bfloat16,
                condition=cond,
                guidance_scale=1.0,
            ).cpu().numpy()
            acc = np.where(out == -1, -1, 1 - out)  # 1=accessible
            at_b = at_masks[s0:s1][:, None, :]
            valid = (acc != -1) & at_b
            cnt = valid.sum(1)
            hits_acc = ((acc == 1) & valid).sum(1)
            with np.errstate(invalid="ignore", divide="ignore"):
                means[s0:s1] = np.where(cnt > 0, hits_acc / cnt, np.nan)
        samp_mean[cname] = means
        print(f"Sampled {cname} (cond={cond}, R={R_SAMP}): mean={np.nanmean(means):.4f}", flush=True)

    # Load real reads (raw AND b_m-matched) for the exact same unique regions
    lanes0 = {c: MoleculeLanes(Path(FIGWIG_0) / f"{c}.fw") for c in ("chr8", "chr20")}
    lanes1 = {c: MoleculeLanes(Path(FIGWIG_1) / f"{c}.fw") for c in ("chr8", "chr20")}
    eff0 = {c: np.load(Path(EFF_0) / f"{c}.efficiency.npz")["efficiency"] for c in ("chr8", "chr20")}
    eff1 = {c: np.load(Path(EFF_1) / f"{c}.efficiency.npz")["efficiency"] for c in ("chr8", "chr20")}

    real_match_mean = {
        "father": np.full((len(region_list), 1024), np.nan, dtype=np.float32),
        "proband": np.full((len(region_list), 1024), np.nan, dtype=np.float32),
    }
    real_raw_mean = {
        "father": np.full((len(region_list), 1024), np.nan, dtype=np.float32),
        "proband": np.full((len(region_list), 1024), np.nan, dtype=np.float32),
    }
    for i, ridx in enumerate(region_list):
        r = bench.iloc[ridx]
        chrom, start, end = r.chrom, int(r.start), int(r.end)
        smf_lo = (start + end) // 2 - 512
        at_m = at_masks[i]

        mols0 = lanes0[chrom].overlapping(start, end, end - start)
        mols1 = lanes1[chrom].overlapping(start, end, end - start)
        b0, b1 = eff0[chrom][mols0], eff1[chrom][mols1]
        ok0, ok1 = np.isfinite(b0), np.isfinite(b1)
        mols0, b0 = mols0[ok0], b0[ok0]
        mols1, b1 = mols1[ok1], b1[ok1]
        c0 = lanes0[chrom].calls(mols0, smf_lo, 1024).numpy()
        c1 = lanes1[chrom].calls(mols1, smf_lo, 1024).numpy()
        c0 = np.where(c0 == -1, -1, 1 - c0)
        c1 = np.where(c1 == -1, -1, 1 - c1)
        m0, m1 = match_by_b(b0, b1, caliper=0.15)

        for dest, arr0, arr1 in ((real_raw_mean, c0, c1), (real_match_mean, c0[m0], c1[m1])):
            for cname, arr in (("father", arr0), ("proband", arr1)):
                if len(arr) < 5:
                    continue
                valid = (arr != -1) & at_m[None, :]
                cnt = valid.sum(0)
                acc = ((arr == 1) & valid).sum(0)
                with np.errstate(invalid="ignore", divide="ignore"):
                    dest[cname][i] = np.where(cnt >= 5, acc / cnt, np.nan)
    print(
        f"Loaded real reads: b_m-matched father={np.nanmean(real_match_mean['father']):.4f}, "
        f"proband={np.nanmean(real_match_mean['proband']):.4f} | "
        f"raw father={np.nanmean(real_raw_mean['father']):.4f}, proband={np.nanmean(real_raw_mean['proband']):.4f}",
        flush=True,
    )

    # Aggregate 5 bp bins over [-FLANK, +FLANK] for both relative-to-region (pp) and absolute (%)
    edges = np.arange(-FLANK, FLANK + BIN, BIN, dtype=float)
    centers = 0.5 * (edges[:-1] + edges[1:])
    n_bins = len(centers)
    pos_grid = np.arange(1024, dtype=float)

    tracks = {
        "real_match_father": real_match_mean["father"],
        "real_match_proband": real_match_mean["proband"],
        "real_raw_father": real_raw_mean["father"],
        "real_raw_proband": real_raw_mean["proband"],
        "samp_father": samp_mean["father"],
        "samp_proband": samp_mean["proband"],
    }

    rows = []
    boot_rng = np.random.default_rng(123)
    for name, thr, role in MOTIF_ORDER:
        picked = motif_hits[name]
        w_bp = mats[name]["width"]
        n_reg = len(picked)
        for mode in ("relative_pp", "absolute_pct"):
            for tname, mat in tracks.items():
                reg_sum = np.zeros((n_reg, n_bins), dtype=np.float64)
                reg_cnt = np.zeros((n_reg, n_bins), dtype=np.float64)
                for k, (ridx, score, ctr, strand) in enumerate(picked):
                    ui = ridx_to_pos[ridx]
                    vals = mat[ui]
                    ok = np.isfinite(vals)
                    if ok.sum() < 20:
                        continue
                    dist = (pos_grid - ctr) * strand
                    in_w = ok & (dist >= -FLANK) & (dist < FLANK)
                    if not in_w.any():
                        continue
                    y = vals[in_w]
                    if mode == "relative_pp":
                        y = 100.0 * (y - float(np.nanmean(vals)))
                    else:
                        y = 100.0 * y
                    b_id = np.clip(np.digitize(dist[in_w], edges) - 1, 0, n_bins - 1)
                    np.add.at(reg_sum[k], b_id, y)
                    np.add.at(reg_cnt[k], b_id, 1.0)
                keep_r = reg_cnt.sum(1) > 0
                mean, lo, hi = bootstrap_bins(reg_sum[keep_r], reg_cnt[keep_r], boot_rng)
                for b_c, m_, l_, h_ in zip(centers, mean, lo, hi):
                    rows.append({
                        "motif": name, "role": role, "jaspar_id": mats[name]["jaspar_id"],
                        "width_bp": w_bp, "threshold": thr, "n_regions": int(keep_r.sum()),
                        "mode": mode, "track": tname, "bin_center_bp": b_c,
                        "mean": m_, "ci_lo": l_, "ci_hi": h_,
                    })
    table = pd.DataFrame(rows)
    table.to_csv(OUT_DIR / "motif_footprints_5bp.tsv", sep="\t", index=False)
    print(f"Saved binned table to {OUT_DIR / 'motif_footprints_5bp.tsv'}", flush=True)

    # Quantitative agreement check: Pearson r between Real (b_m-matched) and Sampled 5 bp footprint profile
    print("\n=== Real (b_m-matched) vs SMFNet 5 bp footprint profile correlation ([-200, +200] bp) ===")
    corr_summary = {}
    for name, _, _ in MOTIF_ORDER:
        sub = table[(table.motif == name) & (table.mode == "relative_pp")]
        rf = sub[sub.track == "real_match_father"]["mean"].values
        rp = sub[sub.track == "real_match_proband"]["mean"].values
        sf = sub[sub.track == "samp_father"]["mean"].values
        sp = sub[sub.track == "samp_proband"]["mean"].values
        r_f = float(np.corrcoef(rf, sf)[0, 1])
        r_p = float(np.corrcoef(rp, sp)[0, 1])
        r_pool = float(np.corrcoef(0.5 * (rf + rp), 0.5 * (sf + sp))[0, 1])
        corr_summary[name] = (r_pool, r_f, r_p)
        # Central dip depth (max in [-60,-20]/[20,60] minus min in [-10,10])
        c_idx = np.abs(centers) <= 10
        f_idx = (np.abs(centers) >= 25) & (np.abs(centers) <= 60)
        dip_r = 0.5 * (rf + rp)[f_idx].max() - 0.5 * (rf + rp)[c_idx].min()
        dip_s = 0.5 * (sf + sp)[f_idx].max() - 0.5 * (sf + sp)[c_idx].min()
        print(f"  {name:12s}: profile r={r_pool:+.3f} (father {r_f:+.3f}, proband {r_p:+.3f}) | footprint dip: real={dip_r:+.1f} pp, SMFNet={dip_s:+.1f} pp")

    # Build 3-page PDF + compact quantized PNG of Page 1
    pdf_path = OUT_DIR / "cardioid_motif_footprints_5bp.pdf"
    C_F, C_P = "#1f77b4", "#d62728"

    with PdfPages(pdf_path) as pdf:
        # PAGE 1: 3x3 Overlay — Relative to region mean (pp), Real b_m-matched (solid+CI) vs SMFNet (dashed)
        fig, axes = plt.subplots(3, 3, figsize=(13.5, 9.8), sharex=True)
        for ax, (name, thr, role) in zip(axes.flat, MOTIF_ORDER):
            sub = table[(table.motif == name) & (table.mode == "relative_pp")]
            half = sub.width_bp.iloc[0] / 2.0
            n_reg = int(sub.n_regions.iloc[0])
            ax.axvspan(-half, half, color="#e6e6e6", lw=0, zorder=0)
            ax.axhline(0, color="0.55", lw=0.7, ls=":")
            for cname, col in (("father", C_F), ("proband", C_P)):
                rm = sub[sub.track == f"real_match_{cname}"]
                sm = sub[sub.track == f"samp_{cname}"]
                ax.fill_between(rm.bin_center_bp, rm.ci_lo, rm.ci_hi, color=col, alpha=0.14, lw=0)
                ax.plot(rm.bin_center_bp, rm["mean"], color=col, lw=1.7, ls="-")
                ax.plot(sm.bin_center_bp, sm["mean"], color=col, lw=1.6, ls="--")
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
        # Also save compact quantized PNG of Page 1 for quick inspection / notes
        raw_png = OUT_DIR / "cardioid_motif_footprints_5bp.raw.png"
        fig.savefig(raw_png, bbox_inches="tight", dpi=125)
        plt.close(fig)
        q_png = OUT_DIR / "cardioid_motif_footprints_5bp.png"
        Image.open(raw_png).convert("RGB").quantize(256).save(q_png, optimize=True)
        raw_png.unlink()
        print(f"Saved preview PNG: {q_png} ({q_png.stat().st_size / 1024:.1f} KB)", flush=True)

        # PAGE 2: 3x3 Absolute m6A accessibility (%), showing raw real, b_m-matched real, and sampled
        fig, axes = plt.subplots(3, 3, figsize=(13.5, 9.8), sharex=True)
        for ax, (name, thr, role) in zip(axes.flat, MOTIF_ORDER):
            sub = table[(table.motif == name) & (table.mode == "absolute_pct")]
            half = sub.width_bp.iloc[0] / 2.0
            n_reg = int(sub.n_regions.iloc[0])
            ax.axvspan(-half, half, color="#e6e6e6", lw=0, zorder=0)
            for cname, col in (("father", C_F), ("proband", C_P)):
                rr = sub[sub.track == f"real_raw_{cname}"]
                rm = sub[sub.track == f"real_match_{cname}"]
                sm = sub[sub.track == f"samp_{cname}"]
                ax.plot(rr.bin_center_bp, rr["mean"], color=col, lw=1.0, ls=":", alpha=0.65)
                ax.fill_between(rm.bin_center_bp, rm.ci_lo, rm.ci_hi, color=col, alpha=0.12, lw=0)
                ax.plot(rm.bin_center_bp, rm["mean"], color=col, lw=1.7, ls="-")
                ax.plot(sm.bin_center_bp, sm["mean"], color=col, lw=1.6, ls="--")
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
            sub = table[(table.motif == name) & (table.mode == "relative_pp")]
            half = sub.width_bp.iloc[0] / 2.0
            n_reg = int(sub.n_regions.iloc[0])
            for row_i, (prefix, rlabel) in enumerate((("real_match", "Observed\n(b_m-matched)"), ("samp", "SMFNet\n(sampled)"))):
                ax = axes[row_i, col_i]
                ax.axvspan(-half, half, color="#e6e6e6", lw=0, zorder=0)
                ax.axhline(0, color="0.55", lw=0.7, ls=":")
                for cname, col in (("father", C_F), ("proband", C_P)):
                    line = sub[sub.track == f"{prefix}_{cname}"]
                    ax.fill_between(line.bin_center_bp, line.ci_lo, line.ci_hi, color=col, alpha=0.16, lw=0)
                    ax.plot(line.bin_center_bp, line["mean"], color=col, lw=1.4)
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

    print(f"Saved 3-page PDF to {pdf_path}", flush=True)


if __name__ == "__main__":
    main()
