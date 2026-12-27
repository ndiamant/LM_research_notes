"""Fast, exact distribution-matching & sharpening audit for SMFNet samples.h5 files.

For each named samples.h5 file, computes (in parallel over CPU workers):
  1. Full-window metrics (all 8 kb / 16 kb positions):
       - Profile site-mean Pearson (covered sites >= 10 obs reads)
       - Marginal SD ratio: std(pred_site_mean) / std(obs_site_mean)   [>1 = marginal sharpening]
       - Mean accessibility (fraction of valid calls == 0) pred vs obs
       - Per-region read-mean SD ratio: std(pred_read_mean) / std(obs_read_mean)
       - Full-window run-length Wasserstein W1 & mean run lengths (zeros=accessible, ones=occupied)
  2. Center 2 kb official compute_region_metrics (smf_net.evaluation.metrics):
       - Profile Pearson (all reads, matched, pseudo-replicate)
       - Covariation corr-of-corr Pearson (all reads, matched, pseudo-replicate)
       - Run-length Wasserstein W1 (zeros=accessible, ones=occupied; model vs pseudo-replicate)
       - Pooled covariation_decay (mean pairwise r vs separation 10-50, 50-150, 150-300, 300-500 bp)
         for model vs observed   [model > obs at short range = local single-molecule sharpening!]
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import torch

from smf_net.evaluation.metrics import (
    MetricsConfig,
    align_sample_region,
    compute_region_metrics,
    region_generator,
)
from smf_net.evaluation.run_lengths import RunLengthBins, RunLengthShuffles, donate_missingness, run_length_metrics
from smf_net.evaluation.sample_io import StoredSampleRegion, read_sample_region, read_source_registry


def _crop_region(region: StoredSampleRegion, crop_width: int) -> StoredSampleRegion:
    dna_len = int(region.dna.numel())
    if crop_width <= 0 or dna_len <= crop_width:
        return region
    lo = (dna_len - crop_width) // 2
    hi = lo + crop_width
    pm = (region.predicted_positions >= lo) & (region.predicted_positions < hi)
    om = (
        (region.observed_positions >= lo) & (region.observed_positions < hi)
        if region.observed_positions is not None
        else None
    )
    return StoredSampleRegion(
        region_id=region.region_id,
        dna=region.dna[lo:hi],
        predicted_smf=region.predicted_smf[:, pm],
        predicted_positions=region.predicted_positions[pm] - lo,
        observed_smf=region.observed_smf[:, om] if region.observed_smf is not None else None,
        observed_positions=region.observed_positions[om] - lo if region.observed_positions is not None else None,
        observed_mean=region.observed_mean[om] if region.observed_mean is not None else None,
        window_start=region.window_start + lo,
        source=region.source,
        assay_type=region.assay_type,
    )


def _score_chunk(args: tuple[str, list[str], int, int, int]) -> list[dict]:
    h5_path, keys, start_idx, crop_width, seed = args
    torch.set_num_threads(1)
    cfg = MetricsConfig(
        include_shuffle=False,
        include_positional_baselines=False,
        include_flank_baselines=False,
        progress=False,
        seed=seed,
    )
    rl_bins = RunLengthBins(max_bp=400, bin_width_bp=10)
    out: list[dict] = []
    with h5py.File(h5_path, "r") as handle:
        registry = read_source_registry(handle)
        rg = handle["regions"]
        for offset, k in enumerate(keys):
            ridx = start_idx + offset
            region = read_sample_region(rg[k], registry)
            try:
                aligned = align_sample_region(region)
            except Exception:
                continue

            # 1) Full-window profile, marginal sharpening, read-mean SD, and run-length W1
            obs = aligned.observed_smf
            pred = aligned.predicted_smf
            obs_cov = (obs != -1).sum(dim=0) >= 10
            pred_cnt = (pred != -1).sum(dim=0)
            valid = obs_cov & (pred_cnt > 0) & (aligned.observed_mean != -1)

            obs_m = aligned.observed_mean[valid].numpy().astype(np.float64)
            # Note: observed_mean in smf_net is mean of token values (0=acc, 1=prot);
            # accessibility is 1 - token_mean (or (smf==0).mean()). Both have identical std & Pearson.
            pred_m = ((pred == 1).sum(dim=0)[valid].float() / pred_cnt[valid].float()).numpy().astype(np.float64)
            if valid.sum() >= 10 and obs_m.std() > 1e-9 and pred_m.std() > 1e-9:
                full_prof_r = float(np.corrcoef(pred_m, obs_m)[0, 1])
                full_prof_sd_ratio = float(pred_m.std() / obs_m.std())
                full_prof_slope = float(np.cov(pred_m, obs_m, ddof=0)[0, 1] / np.var(obs_m))
            else:
                full_prof_r = float("nan")
                full_prof_sd_ratio = float("nan")
                full_prof_slope = float("nan")

            full_acc_pred = float((1.0 - pred_m).mean()) if len(pred_m) else float("nan")
            full_acc_obs = float((1.0 - obs_m).mean()) if len(obs_m) else float("nan")

            # Read-mean SD ratio (fraction accessible smf==0 per read)
            oc = (obs != -1).numpy()
            on = oc.sum(axis=1)
            om_r = ((obs.numpy() == 0) & oc).sum(axis=1)[on > 0] / on[on > 0]
            pc = (pred != -1).numpy()
            pn = pc.sum(axis=1)
            pm_r = ((pred.numpy() == 0) & pc).sum(axis=1)[pn > 0] / pn[pn > 0]
            if len(om_r) > 2 and om_r.std() > 1e-9 and len(pm_r) > 2:
                full_read_sd_ratio = float(pm_r.std() / om_r.std())
                full_read_sd_pred = float(pm_r.std())
                full_read_sd_obs = float(om_r.std())
            else:
                full_read_sd_ratio = float("nan")
                full_read_sd_pred = float("nan")
                full_read_sd_obs = float("nan")

            gen_full = region_generator(seed + 100000, ridx)
            n_m = min(int(pred.shape[0]), int(obs.shape[0]) // 2)
            p_ord = torch.randperm(pred.shape[0], generator=gen_full)
            o_ord = torch.randperm(obs.shape[0], generator=gen_full)
            p_m = pred[p_ord[:n_m]]
            o_m = obs[o_ord[:n_m]]
            o_rep = obs[o_ord[n_m : 2 * n_m]]
            don_all = donate_missingness(pred, obs, gen_full)
            don_m = donate_missingness(p_m, obs, gen_full)
            rl_full = run_length_metrics(
                positions=aligned.positions,
                predicted=don_all,
                observed=obs,
                matched_predicted=don_m,
                matched_observed=o_m,
                matched_replicate=o_rep,
                shuffles=RunLengthShuffles(),
                bins=rl_bins,
                min_runs=10,
            )

            # 2) Center 2 kb official compute_region_metrics
            cropped = _crop_region(region, crop_width)
            gen_c = region_generator(seed, ridx)
            try:
                cm = compute_region_metrics(cropped, cfg, gen_c)
            except Exception:
                cm = {}

            rec = {
                "region": aligned.region_id,
                "full_prof_r": full_prof_r,
                "full_prof_sd_ratio": full_prof_sd_ratio,
                "full_prof_slope": full_prof_slope,
                "full_acc_pred": full_acc_pred,
                "full_acc_obs": full_acc_obs,
                "full_read_sd_ratio": full_read_sd_ratio,
                "full_read_sd_pred": full_read_sd_pred,
                "full_read_sd_obs": full_read_sd_obs,
                "full_rl0_w1": float(rl_full["run_length_zeros_wasserstein"]),
                "full_rl0_w1_all": float(rl_full["run_length_zeros_wasserstein_all_reads"]),
                "full_rl0_w1_rep": float(rl_full["run_length_zeros_wasserstein_pseudo_replicate"]),
                "full_rl0_mean_pred": float(rl_full["run_length_zeros_mean_model"]),
                "full_rl0_mean_obs": float(rl_full["run_length_zeros_mean_observed"]),
                "full_rl1_w1": float(rl_full["run_length_ones_wasserstein"]),
                "full_rl1_w1_all": float(rl_full["run_length_ones_wasserstein_all_reads"]),
                "full_rl1_w1_rep": float(rl_full["run_length_ones_wasserstein_pseudo_replicate"]),
                "full_rl1_mean_pred": float(rl_full["run_length_ones_mean_model"]),
                "full_rl1_mean_obs": float(rl_full["run_length_ones_mean_observed"]),
                "c2k_prof_r": float(cm.get("pearson", float("nan"))),
                "c2k_prof_m": float(cm.get("pearson_matched", float("nan"))),
                "c2k_prof_rep": float(cm.get("pearson_pseudo_replicate", float("nan"))),
                "c2k_cov_all": float(cm.get("covariation_corr_of_corr_pearson_all_reads", float("nan"))),
                "c2k_cov_m": float(cm.get("covariation_corr_of_corr_pearson", float("nan"))),
                "c2k_cov_rep": float(cm.get("covariation_corr_of_corr_pearson_pseudo_replicate", float("nan"))),
                "c2k_rl0_w1": float(cm.get("run_length_zeros_wasserstein", float("nan"))),
                "c2k_rl0_w1_rep": float(cm.get("run_length_zeros_wasserstein_pseudo_replicate", float("nan"))),
                "c2k_rl1_w1": float(cm.get("run_length_ones_wasserstein", float("nan"))),
                "c2k_rl1_w1_rep": float(cm.get("run_length_ones_wasserstein_pseudo_replicate", float("nan"))),
            }
            for tag in ("model", "observed"):
                s = cm.get(f"covariation_decay_sum_{tag}")
                c = cm.get(f"covariation_decay_count_{tag}")
                if s is not None and c is not None:
                    rec[f"decay_sum_{tag}"] = np.asarray(s, dtype=np.float64)
                    rec[f"decay_cnt_{tag}"] = np.asarray(c, dtype=np.int64)
            out.append(rec)
    return out


def score_h5(h5_path: str, crop_width: int, workers: int, seed: int) -> tuple[pd.DataFrame, dict[str, np.ndarray]]:
    with h5py.File(h5_path, "r") as handle:
        keys = sorted(handle["regions"].keys())
    chunks = []
    step = max(1, (len(keys) + workers - 1) // workers)
    for i in range(0, len(keys), step):
        chunks.append((h5_path, keys[i : i + step], i, crop_width, seed))
    rows: list[dict] = []
    if workers > 1 and len(chunks) > 1:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            for part in ex.map(_score_chunk, chunks):
                rows.extend(part)
    else:
        for ch in chunks:
            rows.extend(_score_chunk(ch))

    decay: dict[str, np.ndarray] = {}
    for tag in ("model", "observed"):
        sums = [r.pop(f"decay_sum_{tag}") for r in rows if f"decay_sum_{tag}" in r]
        cnts = [r.pop(f"decay_cnt_{tag}") for r in rows if f"decay_cnt_{tag}" in r]
        if sums:
            tot_s = np.sum(sums, axis=0)
            tot_c = np.sum(cnts, axis=0)
            decay[f"sum_{tag}"] = tot_s
            decay[f"cnt_{tag}"] = tot_c
            decay[f"mean_{tag}"] = np.where(tot_c > 0, tot_s / np.maximum(tot_c, 1), np.nan)
    df = pd.DataFrame(rows).set_index("region")
    return df, decay


def bin_decay(decay: dict[str, np.ndarray], tag: str, lo_bp: int, hi_bp: int) -> float:
    # 10 bp bins: [0,10), [10,20), ..., [490,500)
    i0, i1 = lo_bp // 10, hi_bp // 10
    s = decay[f"sum_{tag}"][i0:i1].sum()
    c = decay[f"cnt_{tag}"][i0:i1].sum()
    return float(s / c) if c > 0 else float("nan")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--title", default="Distribution-Matching & Sharpening Audit")
    ap.add_argument("--crop-width", type=int, default=2048)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--ref", default=None, help="Arm name for paired diffs")
    ap.add_argument("--out-dir", default=None, help="Optional dir to save per-region TSVs")
    ap.add_argument("arms", nargs="+", help="name=path/to/samples.h5")
    args = ap.parse_args()

    out_dir = Path(args.out_dir) if args.out_dir else None
    if out_dir:
        out_dir.mkdir(parents=True, exist_ok=True)

    dfs: dict[str, pd.DataFrame] = {}
    decays: dict[str, dict[str, np.ndarray]] = {}
    for spec in args.arms:
        name, path = spec.split("=", 1)
        if not Path(path).exists():
            print(f"  [SKIP missing] {name}: {path}", flush=True)
            continue
        df, dec = score_h5(path, args.crop_width, args.workers, args.seed)
        dfs[name] = df
        decays[name] = dec
        if out_dir:
            df.to_csv(out_dir / f"audit_{name}.tsv", sep="\t")

    if not dfs:
        return

    first_df = next(iter(dfs.values()))
    first_dec = next(iter(decays.values()))
    print(f"\n================ {args.title} (n={len(first_df)} regions, crop={args.crop_width}bp) ================", flush=True)

    # Table 1: Profile & Marginal Sharpening & Run-length Wasserstein (Full window)
    print("\n--- [1] FULL-WINDOW PROFILE, MARGINAL SHARPENING & RUN-LENGTH WASSERSTEIN (medians) ---", flush=True)
    print(
        f"{'Arm':22s} | {'Prof_r':>6s} {'SD_rat':>6s} {'Slope':>6s} | {'Acc_p':>6s} {'RdSD_r':>6s} | "
        f"{'RL0_W1':>6s} {'RL0_bp':>6s} | {'RL1_W1':>6s} {'RL1_bp':>6s}",
        flush=True,
    )
    print(
        f"{'OBS / PSEUDO-REP':22s} | {'---':>6s} {'1.000':>6s} {'1.000':>6s} | "
        f"{first_df['full_acc_obs'].median():6.4f} {'1.000':>6s} | "
        f"{first_df['full_rl0_w1_rep'].median():6.2f} {first_df['full_rl0_mean_obs'].median():6.1f} | "
        f"{first_df['full_rl1_w1_rep'].median():6.2f} {first_df['full_rl1_mean_obs'].median():6.1f}",
        flush=True,
    )
    for name, df in dfs.items():
        print(
            f"{name:22s} | {df['full_prof_r'].median():6.4f} {df['full_prof_sd_ratio'].median():6.3f} "
            f"{df['full_prof_slope'].median():6.3f} | {df['full_acc_pred'].median():6.4f} "
            f"{df['full_read_sd_ratio'].median():6.3f} | {df['full_rl0_w1'].median():6.2f} "
            f"{df['full_rl0_mean_pred'].median():6.1f} | {df['full_rl1_w1'].median():6.2f} "
            f"{df['full_rl1_mean_pred'].median():6.1f}",
            flush=True,
        )

    # Table 2: Center 2 kb official metrics.py covariation & run-length W1 + local decay
    print(f"\n--- [2] CENTER {args.crop_width}bp OFFICIAL METRICS & LOCAL COVARIATION DECAY (model vs obs) ---", flush=True)
    print(
        f"{'Arm':22s} | {'Prof_m':>6s} {'CovAll':>6s} {'Cov_m':>6s} | {'RL0_W1':>6s} {'RL1_W1':>6s} | "
        f"{'r10-50':>6s} {'50-150':>6s} {'150-300':>7s} {'300-500':>7s}",
        flush=True,
    )
    print(
        f"{'OBS / PSEUDO-REP':22s} | {first_df['c2k_prof_rep'].median():6.4f} {'---':>6s} "
        f"{first_df['c2k_cov_rep'].median():6.4f} | {first_df['c2k_rl0_w1_rep'].median():6.2f} "
        f"{first_df['c2k_rl1_w1_rep'].median():6.2f} | "
        f"{bin_decay(first_dec, 'observed', 10, 50):6.4f} {bin_decay(first_dec, 'observed', 50, 150):6.4f} "
        f"{bin_decay(first_dec, 'observed', 150, 300):7.4f} {bin_decay(first_dec, 'observed', 300, 500):7.4f}",
        flush=True,
    )
    for name, df in dfs.items():
        dec = decays[name]
        print(
            f"{name:22s} | {df['c2k_prof_m'].median():6.4f} {df['c2k_cov_all'].median():6.4f} "
            f"{df['c2k_cov_m'].median():6.4f} | {df['c2k_rl0_w1'].median():6.2f} "
            f"{df['c2k_rl1_w1'].median():6.2f} | "
            f"{bin_decay(dec, 'model', 10, 50):6.4f} {bin_decay(dec, 'model', 50, 150):6.4f} "
            f"{bin_decay(dec, 'model', 150, 300):7.4f} {bin_decay(dec, 'model', 300, 500):7.4f}",
            flush=True,
        )

    # Table 3: Paired diffs vs reference arm
    ref_name = args.ref if args.ref in dfs else next(iter(dfs.keys()))
    ref_df = dfs[ref_name]
    print(f"\n--- [3] PAIRED MEAN DIFFS (±SE) vs {ref_name} ---", flush=True)
    cols = [
        ("Prof_r", "full_prof_r"),
        ("CovAll", "c2k_cov_all"),
        ("Cov_m", "c2k_cov_m"),
        ("RL0_W1", "full_rl0_w1"),
        ("RL1_W1", "full_rl1_w1"),
        ("SD_rat", "full_prof_sd_ratio"),
    ]
    for name, df in dfs.items():
        if name == ref_name:
            continue
        idx = df.index.intersection(ref_df.index)
        parts = []
        for lbl, col in cols:
            d = (df.loc[idx, col] - ref_df.loc[idx, col]).dropna()
            parts.append(f"{lbl} {d.mean():+.4f}±{d.std() / np.sqrt(len(d)):.4f}")
        print(f"  {name:20s}: " + " | ".join(parts), flush=True)


if __name__ == "__main__":
    main()
