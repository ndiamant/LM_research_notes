"""Generate 10-page comparison PDF for Controlled Experiment 2 (1 Mb AG + clamped pooled b_m,
epoch 96, sampled at fixed efficiency = 0.0) on the exact same 10 differential val regions as
eval_v1/val_diff_regions_means_corrs_cfg.pdf and eval_1mb_v1/val_diff_regions_means_corrs_cfg_1mb.pdf."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
import pandas as pd
import torch
from pyfaidx import Fasta

from smf_net.cli import load_model_for_inference
from smf_net.data import dna_str_to_tensor
from smf_net.figwig_data import MoleculeLanes
from smf_net.long_range_dna import LongRangeDNAStore

CKPT = (
    "/scratch/users/diamant/smf_models/"
    "cardioid_002_cond_fiberseq_figwig_alphagenome_1mb_bm_unet_attn_muon_ema_k9_dilated_ci_n10_scratch_floor85_100ep/"
    "epoch96-step103305.ckpt"
)
LR_DIR = "/scratch/users/diamant/alphagenome_1mb_hg38_bf16"
FASTA = "/scratch/groups/btrippe/ndiamant/reference/hg38.fa"
FIGWIG_0 = "/scratch/users/diamant/fiberseq/002_3/figwig"  # father
FIGWIG_1 = "/scratch/users/diamant/fiberseq/002_1/figwig"  # proband
EFF_0 = "/scratch/users/diamant/smfnet_condition/diff_bench/eff_002_3"
EFF_1 = "/scratch/users/diamant/smfnet_condition/diff_bench/eff_002_1"
BENCH_TSV = "/scratch/users/diamant/smfnet_condition/diff_bench/val_diff_benchmark_chr8_chr20.tsv"
OUT_PDF = "/scratch/users/diamant/smfnet_condition/eval_1mb_bm_v1/val_diff_regions_means_corrs_cfg_1mb_bm.pdf"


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


def smooth_profile(calls_acc: np.ndarray, at_mask: np.ndarray, sigma_bp: float = 12.0) -> np.ndarray:
    valid = (calls_acc != -1) & at_mask[None, :]
    n_obs = valid.sum(0).astype(float)
    n_acc = ((calls_acc == 1) & valid).sum(0).astype(float)
    x = np.arange(-40, 41)
    k = np.exp(-0.5 * (x / sigma_bp) ** 2)
    num = np.convolve(n_acc, k, mode="same")
    den = np.convolve(n_obs, k, mode="same")
    return np.where(den > 1e-6, num / den, np.nan)


def binned_corr(calls_acc: np.ndarray, n_bins: int = 64) -> np.ndarray:
    R, L = calls_acc.shape
    bw = L // n_bins
    mat = np.full((R, n_bins), np.nan, dtype=np.float64)
    for b in range(n_bins):
        sub = calls_acc[:, b * bw : (b + 1) * bw]
        obs = (sub != -1).sum(1)
        mat[:, b] = np.where(obs >= 1, (sub == 1).sum(1) / np.maximum(obs, 1), np.nan)
    corr = np.full((n_bins, n_bins), np.nan, dtype=np.float64)
    for i in range(n_bins):
        xi = mat[:, i]
        for j in range(i, n_bins):
            xj = mat[:, j]
            ok = np.isfinite(xi) & np.isfinite(xj)
            if ok.sum() >= 10:
                a, b_ = xi[ok], xj[ok]
                sa, sb = a.std(), b_.std()
                if sa > 1e-9 and sb > 1e-9:
                    r = float(np.corrcoef(a, b_)[0, 1])
                    corr[i, j] = corr[j, i] = r
    np.fill_diagonal(corr, np.nan)
    return corr


def main():
    Path(OUT_PDF).parent.mkdir(parents=True, exist_ok=True)
    bench = pd.read_csv(BENCH_TSV, sep="\t")

    targets = [
        ("chr8", 141859952, "8q24.3 domain — strongest proband >> father hit"),
        ("chr20", 60205346, "20q13.33 domain (MIR646HG/CDH4) — proband >> father"),
        ("chr20", 60626873, "20q13.33 domain — sharpest localized peak shape hit"),
        ("chr20", 60588748, "20q13.33 domain — strongest chr20 core_ols hit"),
        ("chr20", 25254065, "Isolated non-domain — father >> proband core hit"),
        ("chr8", 64398379, "Isolated non-domain — father >> proband core & bin hit"),
        ("chr8", 143469183, "Isolated (MAFA/ZC3H3) — proband >> father core hit"),
        ("chr8", 94893937, "Isolated high-open CRE — father >> proband window hit"),
        ("chr20", 37520951, "Isolated father haplotype-biased (cis-SNP, hp_t0=-5.5)"),
    ]
    rows = []
    for chrom, start, desc in targets:
        m = bench[(bench.chrom == chrom) & (bench.start == start)]
        assert len(m) == 1, f"Missing {chrom}:{start}"
        r = m.iloc[0].to_dict()
        r["desc"] = desc
        rows.append(r)

    ctrl = bench[
        (~bench.in_dom)
        & (bench.mean_core0 > 0.40)
        & (bench.mean_core1 > 0.40)
        & (bench.d_core_match.abs() < 0.02)
        & (bench.n_pairs >= 35)
    ].sort_values("mean_core0", ascending=False).iloc[0].to_dict()
    ctrl["desc"] = "High-open non-differential control CRE (real father ~ proband)"
    rows.append(ctrl)

    print(f"Selected {len(rows)} regions; loading 1 Mb + b_m model on CUDA...", flush=True)
    model = load_model_for_inference(CKPT, "cuda")
    fasta = Fasta(FASTA, as_raw=True, sequence_always_upper=True)
    lr_store = LongRangeDNAStore(LR_DIR, rc_mode="strand")

    dna_list, lr_list, seqs_smf = [], [], []
    for r in rows:
        mid = (int(r["start"]) + int(r["end"])) // 2
        dna_seq = str(fasta[r["chrom"]][mid - 1024 : mid + 1024])
        dna_list.append(dna_str_to_tensor(dna_seq))
        lr_list.append(lr_store.slice_window(r["chrom"], mid - 1024, 2048, reverse_complement=False))
        seqs_smf.append(dna_seq[512:1536])
    dna = torch.stack(dna_list, dim=0)
    lr_dna = torch.stack(lr_list, dim=0)

    R_SAMP = 256
    configs = [
        ("uncond", None, 1.0),
        ("f_w1", 0, 1.0),
        ("p_w1", 1, 1.0),
        ("f_w3", 0, 3.0),
        ("p_w3", 1, 3.0),
        ("p_w5", 1, 5.0),
    ]
    sampled = {}
    for key, cond, w in configs:
        gen = torch.Generator(device="cuda").manual_seed(0)
        print(f"Sampling {key} (cond={cond}, w={w}, eff=0.0, R={R_SAMP})...", flush=True)
        out = model.sample(
            dna,
            reads_per_region=R_SAMP,
            sample_steps=32,
            generator=gen,
            compute_dtype=torch.bfloat16,
            condition=cond,
            guidance_scale=w,
            efficiency=0.0,
            long_range_dna=lr_dna,
        ).cpu().numpy()
        sampled[key] = np.where(out == -1, -1, 1 - out).astype(np.int8)

    lanes0 = {c: MoleculeLanes(Path(FIGWIG_0) / f"{c}.fw") for c in {"chr8", "chr20"}}
    lanes1 = {c: MoleculeLanes(Path(FIGWIG_1) / f"{c}.fw") for c in {"chr8", "chr20"}}
    eff0 = {c: np.load(Path(EFF_0) / f"{c}.efficiency.npz")["efficiency"] for c in {"chr8", "chr20"}}
    eff1 = {c: np.load(Path(EFF_1) / f"{c}.efficiency.npz")["efficiency"] for c in {"chr8", "chr20"}}

    x_bp = np.arange(-512, 512)
    core_mask = np.zeros(1024, dtype=bool)
    core_mask[512 - 150 : 512 + 151] = True

    print("\n=== Per-region summary (1 Mb AG + b_m ep 96, eff=0.0) ===")
    print(f"{'region':24s} | {'real_f':>6s} {'real_p':>6s} {'d_real':>7s} | {'f_w1':>6s} {'p_w1':>6s} {'d_w1':>7s} | {'f_w3':>6s} {'p_w3':>6s} {'d_w3':>7s} | desc")

    with PdfPages(OUT_PDF) as pdf:
        for i, r in enumerate(rows):
            chrom, start, end = r["chrom"], int(r["start"]), int(r["end"])
            mid = (start + end) // 2
            smf_lo = mid - 512
            at_mask = np.frombuffer(seqs_smf[i].encode(), dtype=np.uint8)
            at_mask = (at_mask == ord("A")) | (at_mask == ord("T"))

            mols0 = lanes0[chrom].overlapping(start, end, end - start)
            mols1 = lanes1[chrom].overlapping(start, end, end - start)
            b0 = eff0[chrom][mols0]
            b1 = eff1[chrom][mols1]
            ok0, ok1 = np.isfinite(b0), np.isfinite(b1)
            mols0, b0 = mols0[ok0], b0[ok0]
            mols1, b1 = mols1[ok1], b1[ok1]
            raw0 = lanes0[chrom].calls(mols0, smf_lo, 1024).numpy()
            raw1 = lanes1[chrom].calls(mols1, smf_lo, 1024).numpy()
            raw0 = np.where(raw0 == -1, -1, 1 - raw0).astype(np.int8)
            raw1 = np.where(raw1 == -1, -1, 1 - raw1).astype(np.int8)
            m0, m1 = match_by_b(b0, b1, caliper=0.15)
            mat0, mat1 = raw0[m0], raw1[m1]

            s_un = sampled["uncond"][i]
            s_f1 = sampled["f_w1"][i]
            s_p1 = sampled["p_w1"][i]
            s_f3 = sampled["f_w3"][i]
            s_p3 = sampled["p_w3"][i]
            s_p5 = sampled["p_w5"][i]

            def mean_rate(arr, mask=None):
                m = at_mask if mask is None else (at_mask & mask)
                v = (arr != -1) & m[None, :]
                return float(((arr == 1) & v).sum() / max(v.sum(), 1))

            print(
                f"{chrom}:{start:<18d} | {mean_rate(mat0, core_mask):6.3f} {mean_rate(mat1, core_mask):6.3f} "
                f"{mean_rate(mat1, core_mask)-mean_rate(mat0, core_mask):+7.3f} | "
                f"{mean_rate(s_f1, core_mask):6.3f} {mean_rate(s_p1, core_mask):6.3f} "
                f"{mean_rate(s_p1, core_mask)-mean_rate(s_f1, core_mask):+7.3f} | "
                f"{mean_rate(s_f3, core_mask):6.3f} {mean_rate(s_p3, core_mask):6.3f} "
                f"{mean_rate(s_p3, core_mask)-mean_rate(s_f3, core_mask):+7.3f} | {r['desc']}"
            )

            p_r0m = smooth_profile(mat0, at_mask)
            p_r1m = smooth_profile(mat1, at_mask)
            p_r0raw = smooth_profile(raw0, at_mask)
            p_r1raw = smooth_profile(raw1, at_mask)
            p_un = smooth_profile(s_un, at_mask)
            p_f1 = smooth_profile(s_f1, at_mask)
            p_p1 = smooth_profile(s_p1, at_mask)
            p_f3 = smooth_profile(s_f3, at_mask)
            p_p3 = smooth_profile(s_p3, at_mask)
            p_p5 = smooth_profile(s_p5, at_mask)

            ymax = min(
                1.0,
                max(
                    0.35,
                    float(np.nanmax([p_r0m, p_r1m, p_f1, p_p1, p_f3, p_p3, p_p5])) * 1.15,
                ),
            )

            fig = plt.figure(figsize=(17, 10.5))
            gs = fig.add_gridspec(2, 5, height_ratios=[1.15, 1.0], hspace=0.35, wspace=0.28)
            gs_top = gs[0, :].subgridspec(1, 3, wspace=0.22)
            ax1 = fig.add_subplot(gs_top[0, 0])
            ax2 = fig.add_subplot(gs_top[0, 1])
            ax3 = fig.add_subplot(gs_top[0, 2])

            ax1.axvspan(-150, 150, color="#f0f0f0", zorder=0)
            ax1.plot(x_bp, p_r0raw, color="#1f77b4", ls="--", lw=1.0, alpha=0.45, label=f"Father raw (n={len(raw0)}, μ={mean_rate(raw0):.3f})")
            ax1.plot(x_bp, p_r1raw, color="#d62728", ls="--", lw=1.0, alpha=0.45, label=f"Proband raw (n={len(raw1)}, μ={mean_rate(raw1):.3f})")
            ax1.plot(x_bp, p_r0m, color="#1f77b4", lw=2.0, label=f"Father b-matched (n={len(mat0)}, μ={mean_rate(mat0):.3f})")
            ax1.plot(x_bp, p_r1m, color="#d62728", lw=2.0, label=f"Proband b-matched (n={len(mat1)}, μ={mean_rate(mat1):.3f})")
            ax1.set_ylim(0, ymax)
            ax1.set_xlim(-512, 512)
            ax1.set_xlabel("Offset from window centre (bp)")
            ax1.set_ylabel("m6A accessibility (σ=12 bp)")
            ax1.set_title("Real reads (raw dashed, b_m-matched solid)", fontsize=10, fontweight="bold")
            ax1.legend(fontsize=7.5, loc="upper right", framealpha=0.85)
            ax1.grid(alpha=0.2)

            ax2.axvspan(-150, 150, color="#f0f0f0", zorder=0)
            ax2.plot(x_bp, p_r0m, color="#1f77b4", ls=":", lw=1.1, alpha=0.5, label="Real Father (b-matched)")
            ax2.plot(x_bp, p_r1m, color="#d62728", ls=":", lw=1.1, alpha=0.5, label="Real Proband (b-matched)")
            ax2.plot(x_bp, p_un, color="0.45", ls="--", lw=1.3, label=f"Sampled Uncond b_m=0 (μ={mean_rate(s_un):.3f})")
            ax2.plot(x_bp, p_f1, color="#1f77b4", lw=2.0, label=f"Sampled Father w=1, b_m=0 (μ={mean_rate(s_f1):.3f})")
            ax2.plot(x_bp, p_p1, color="#d62728", lw=2.0, label=f"Sampled Proband w=1, b_m=0 (μ={mean_rate(s_p1):.3f})")
            ax2.set_ylim(0, ymax)
            ax2.set_xlim(-512, 512)
            ax2.set_xlabel("Offset from window centre (bp)")
            ax2.set_title(f"1 Mb AG + b_m Sampled (R={R_SAMP}, b_m=0, w=1.0)", fontsize=10, fontweight="bold")
            ax2.legend(fontsize=7.5, loc="upper right", framealpha=0.85)
            ax2.grid(alpha=0.2)

            ax3.axvspan(-150, 150, color="#f0f0f0", zorder=0)
            ax3.plot(x_bp, p_f3, color="#08306b", lw=1.8, ls="-.", label=f"Father CFG w=3 (μ={mean_rate(s_f3):.3f})")
            ax3.plot(x_bp, p_f1, color="#1f77b4", lw=1.4, alpha=0.8, label=f"Father w=1 (μ={mean_rate(s_f1):.3f})")
            ax3.plot(x_bp, p_p1, color="#d62728", lw=1.4, alpha=0.8, label=f"Proband w=1 (μ={mean_rate(s_p1):.3f})")
            ax3.plot(x_bp, p_p3, color="#a50f15", lw=1.8, ls="-.", label=f"Proband CFG w=3 (μ={mean_rate(s_p3):.3f})")
            ax3.plot(x_bp, p_p5, color="#7a0177", lw=2.0, label=f"Proband CFG w=5 (μ={mean_rate(s_p5):.3f})")
            ax3.set_ylim(0, ymax)
            ax3.set_xlim(-512, 512)
            ax3.set_xlabel("Offset from window centre (bp)")
            ax3.set_title("1 Mb AG + b_m CFG exaggeration (b_m=0; w=1, 3, 5)", fontsize=10, fontweight="bold")
            ax3.legend(fontsize=7.5, loc="upper right", framealpha=0.85)
            ax3.grid(alpha=0.2)

            corr_items = [
                ("Real Father\n(b_m-matched)", mat0),
                ("Real Proband\n(b_m-matched)", mat1),
                ("1Mb+b_m Father\n(cond=0, b_m=0, w=1)", s_f1),
                ("1Mb+b_m Proband\n(cond=1, b_m=0, w=1)", s_p1),
                ("1Mb+b_m Proband CFG\n(cond=1, b_m=0, w=3)", s_p3),
            ]
            im = None
            for k, (title, arr) in enumerate(corr_items):
                ax = fig.add_subplot(gs[1, k])
                C = binned_corr(arr, n_bins=64)
                im = ax.imshow(
                    C, cmap="RdBu_r", vmin=-0.35, vmax=0.35, origin="lower",
                    extent=[-512, 512, -512, 512], interpolation="nearest",
                )
                ax.set_title(title, fontsize=9.5, fontweight="bold")
                ax.set_xticks([-500, 0, 500])
                ax.set_yticks([-500, 0, 500])
                ax.tick_params(labelsize=7.5)
                if k == 0:
                    ax.set_ylabel("Offset (bp)")
                ax.set_xlabel("Offset (bp)", fontsize=8)
                off = C[np.triu_indices(64, k=2)]
                off = off[np.isfinite(off)]
                ax.text(
                    0.03, 0.96, f"off-diag μ={off.mean():+.3f}\nSD={off.std():.3f}",
                    transform=ax.transAxes, va="top", ha="left", fontsize=7.5,
                    bbox=dict(boxstyle="round,pad=0.2", fc="white", alpha=0.8),
                )

            cbar_ax = fig.add_axes([0.925, 0.11, 0.012, 0.34])
            fig.colorbar(im, cax=cbar_ax, label="16 bp bin Pearson r")

            hp_str = f"hp_t0={r['hp_t0']:+.2f}" if np.isfinite(r["hp_t0"]) else "hp_t0=NA"
            hp_str += f", hp_t1={r['hp_t1']:+.2f}" if np.isfinite(r["hp_t1"]) else ", hp_t1=NA"
            fig.suptitle(
                f"[1 Mb AG + b_m ep 96, b_m=0.0]  {chrom}:{start:,}-{end:,}  |  {r['desc']}\n"
                f"Real b_m-matched: d_win={r['d_win_match']:+.3f} (t={r['t_win_match']:+.2f}), "
                f"d_core={r['d_core_match']:+.3f} (t={r['t_core_match']:+.2f}), "
                f"max_bin_t={r['max_bin_t']:+.2f}, {hp_str}",
                fontsize=11.5, fontweight="bold", y=0.98,
            )
            pdf.savefig(fig, bbox_inches="tight", dpi=130)
            plt.close(fig)

    print(f"\nSaved multi-page PDF to {OUT_PDF}", flush=True)


if __name__ == "__main__":
    main()
