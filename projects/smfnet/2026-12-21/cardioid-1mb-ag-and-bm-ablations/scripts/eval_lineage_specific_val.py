"""Directly evaluate Exp 0 (2 kb), Exp 1 (1 Mb AG), and Exp 2 (1 Mb AG + b_m) on 1,500
clean lineage-specific held-out val peaks (2 <= n_sets <= 8, non-domain, chr8 + chr20),
where the real 002_1 vs 002_3 lineage composition shift is ~3x wider than in kept_n10!

Samples R=64 reads/region at w=1.0 and CFG w=3.0 (at efficiency=0.0 for Exp 2) for all
3 models, computes per-region accessibility (R^2, Pr, Sp vs real p_b0 and pi_mix_50),
per-region differential correlation, 28-cluster marginal shift (RAW and controlled),
and 9-lineage NNLS weights & shifts!
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from pyfaidx import Fasta
from scipy import optimize, special, stats

from smf_net.cli import load_model_for_inference
from smf_net.data import dna_str_to_tensor
from smf_net.long_range_dna import LongRangeDNAStore

sys.path.insert(0, "/scratch/users/diamant/smfnet_condition/eval_1mb_v1")
from score_cellstate_cpu import (
    ELEMS_PKL,
    LINEAGE_GROUPS,
    LINEAGE_ORDER,
    PEAKS_DIR,
    aggregate_lineages,
    bitmask_to_matrix,
    fit_two_component_pi_const_b,
    load_paired_val_elements,
)

FASTA = "/scratch/groups/btrippe/ndiamant/reference/hg38.fa"
LR_DIR = "/scratch/users/diamant/alphagenome_1mb_hg38_bf16"
OUT_DIR = Path("/scratch/users/diamant/smfnet_condition/eval_1mb_bm_v1")

MODELS = [
    (
        "Exp0_2kb",
        "/scratch/users/diamant/smf_models/"
        "cardioid_002_cond_fiberseq_figwig_alphagenome_unet_attn_muon_ema_k9_dilated_ci_n10_scratch_floor85_100ep/"
        "epoch97-step104370.ckpt",
        False,
        False,
    ),
    (
        "Exp1_1Mb",
        "/scratch/users/diamant/smf_models/"
        "cardioid_002_cond_fiberseq_figwig_alphagenome_1mb_unet_attn_muon_ema_k9_dilated_ci_n10_scratch_floor85_100ep/"
        "epoch99-step106500.ckpt",
        True,
        False,
    ),
    (
        "Exp2_1Mb_bm",
        "/scratch/users/diamant/smf_models/"
        "cardioid_002_cond_fiberseq_figwig_alphagenome_1mb_bm_unet_attn_muon_ema_k9_dilated_ci_n10_scratch_floor85_100ep/"
        "epoch96-step103305.ckpt",
        True,
        True,
    ),
]


@torch.no_grad()
def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    cluster_names = [
        f.name.replace("_peaks_bpnet.narrowPeak", "")
        for f in sorted(PEAKS_DIR.glob("Ci_*_peaks_bpnet.narrowPeak"))
    ]
    el_val = load_paired_val_elements(pd.read_pickle(ELEMS_PKL))
    el_ok = el_val.dropna(subset=["pi_0", "pi_1", "pb0_0", "pb0_1"]).copy()
    # Clean lineage-specific non-dom val peaks (2 <= n_sets <= 8, 100% excluded from b_m fit)
    lin_all = el_ok[(el_ok["n_sets"].between(2, 8)) & (~el_ok["in_dom"])].copy()
    lin_all["base_pi"] = 0.5 * (lin_all["pi_0"] + lin_all["pi_1"])
    lin_all["base_pb0"] = 0.5 * (lin_all["pb0_0"] + lin_all["pb0_1"])
    # Residualize real d_pi and d_pb0 on full lin_all for clean 28-cl target
    X_lin_all = np.column_stack([
        np.ones(len(lin_all)),
        lin_all["base_pi"], lin_all["base_pi"] ** 2, lin_all["base_pi"] ** 3,
        lin_all["base_pb0"], lin_all["base_pb0"] ** 2, lin_all["base_pb0"] ** 3,
        lin_all["n_sets"],
    ])
    for col in ("d_pi", "d_pb0"):
        y = lin_all[col].to_numpy()
        lin_all[f"{col}_ctrl"] = y - X_lin_all @ np.linalg.lstsq(X_lin_all, y, rcond=None)[0]

    # Sample 1,500 stratified across chr8 & chr20 (prefer higher molecule coverage n_mols >= 40)
    cand = lin_all[(lin_all["n_mols_0"] >= 40) & (lin_all["n_mols_1"] >= 40)].copy()
    rng = np.random.default_rng(42)
    n_pick = min(1500, len(cand))
    sub = cand.iloc[np.sort(rng.choice(len(cand), n_pick, replace=False))].reset_index(drop=True)
    print(f"Selected {len(sub)} clean lineage-specific val peaks (2 <= n_sets <= 8, n_mols>=40, non-dom).", flush=True)

    # Preload DNA & 1 Mb LR features
    fasta = Fasta(FASTA, as_raw=True, sequence_always_upper=True)
    lr_store = LongRangeDNAStore(LR_DIR, rc_mode="strand")
    dna_tensors, lr_tensors, at_masks, gcs = [], [], [], []
    for r in sub.itertuples(index=False):
        mid = int(r.centre)
        seq = str(fasta[r.chrom][mid - 1024 : mid + 1024])
        dna_tensors.append(dna_str_to_tensor(seq))
        lr_tensors.append(lr_store.slice_window(r.chrom, mid - 1024, 2048, reverse_complement=False))
        s = np.frombuffer(seq[512:1536].encode(), dtype=np.uint8)
        at = (s == ord("A")) | (s == ord("T"))
        at_masks.append(at)
        gcs.append(float(((s == ord("G")) | (s == ord("C"))).mean()))
    dna_all = torch.stack(dna_tensors, dim=0)
    lr_all = torch.stack(lr_tensors, dim=0)
    at_all = np.stack(at_masks, axis=0)
    sub["gc"] = gcs
    core_mask = np.zeros(1024, dtype=bool)
    core_mask[512 - 150 : 512 + 151] = True

    def cl_vec(df_s: pd.DataFrame, col: str) -> np.ndarray:
        X = bitmask_to_matrix(df_s["bitmask"].to_numpy())
        return np.array([df_s[col].to_numpy()[X[:, k] > 0.5].mean() for k in range(28)])

    real_all_lin_dpi = cl_vec(lin_all, "d_pi_ctrl")
    real_all_lin_dpb = cl_vec(lin_all, "d_pb0_ctrl")
    real_sub_dpi = cl_vec(sub, "d_pi_ctrl")
    real_sub_dpb = cl_vec(sub, "d_pb0_ctrl")

    # Also real NNLS weights on ALL clean val (2..8) and on sub
    X_sub = bitmask_to_matrix(sub["bitmask"].to_numpy())
    X_sub_i = np.column_stack([np.ones(len(sub)), X_sub])
    w_r0, _ = optimize.nnls(X_sub_i, sub["pi_0"].to_numpy())
    w_r1, _ = optimize.nnls(X_sub_i, sub["pi_1"].to_numpy())
    l_r0 = aggregate_lineages(w_r0[1:] / max(w_r0[1:].sum(), 1e-12), cluster_names)
    l_r1 = aggregate_lineages(w_r1[1:] / max(w_r1[1:].sum(), 1e-12), cluster_names)
    dl_real = np.array([l_r1[g] - l_r0[g] for g in LINEAGE_ORDER])

    X_ctrl_sub = np.column_stack([
        np.ones(len(sub)),
        sub["base_pi"], sub["base_pi"] ** 2, sub["base_pi"] ** 3,
        sub["base_pb0"], sub["base_pb0"] ** 2, sub["base_pb0"] ** 3,
        sub["n_sets"], sub["gc"],
    ])

    R = 64
    B = 64
    a_closed_ref = float(special.logit(0.0911))
    for mname, ckpt, use_lr, use_bm in MODELS:
        print(f"\n==================== {mname} ====================", flush=True)
        model = load_model_for_inference(ckpt, "cuda")
        res = {}
        for key, cond, w in [("f_w1", 0, 1.0), ("p_w1", 1, 1.0), ("f_w3", 0, 3.0), ("p_w3", 1, 3.0)]:
            win_means = np.zeros(len(sub), dtype=np.float64)
            core_means = np.zeros(len(sub), dtype=np.float64)
            pi_vals = np.zeros(len(sub), dtype=np.float64)
            for s0 in range(0, len(sub), B):
                s1 = min(s0 + B, len(sub))
                gen = torch.Generator(device="cuda").manual_seed(2000 + s0)
                kwargs = dict(
                    reads_per_region=R,
                    sample_steps=32,
                    generator=gen,
                    compute_dtype=torch.bfloat16,
                    condition=cond,
                    guidance_scale=w,
                )
                if use_lr:
                    kwargs["long_range_dna"] = lr_all[s0:s1]
                if use_bm:
                    kwargs["efficiency"] = 0.0
                out = model.sample(dna_all[s0:s1], **kwargs).cpu().numpy()
                acc = np.where(out == -1, -1, 1 - out)
                at_b = at_all[s0:s1][:, None, :]
                v = (acc != -1) & at_b
                win_means[s0:s1] = ((acc == 1) & v).sum((1, 2)) / np.maximum(v.sum((1, 2)), 1)
                vc = v & core_mask[None, None, :]
                core_means[s0:s1] = ((acc == 1) & vc).sum((1, 2)) / np.maximum(vc.sum((1, 2)), 1)
                # Per-region 2-component pi_e (exact for Exp 2 at eff=0.0!)
                if key in ("f_w1", "p_w1"):
                    for j in range(s1 - s0):
                        k_m = ((acc[j] == 1) & vc[j]).sum(axis=1).astype(np.float64)
                        n_m = vc[j].sum(axis=1).astype(np.float64)
                        pi_vals[s0 + j] = fit_two_component_pi_const_b(k_m, n_m, a_closed_ref, 0.0)
            res[key] = (win_means, core_means, pi_vals)
            print(f"  {key:5s}: mean_win={win_means.mean():.4f}, mean_core={core_means.mean():.4f}", flush=True)

        del model
        torch.cuda.empty_cache()

        for tag, fk, pk in [("w=1.0", "f_w1", "p_w1"), ("CFG w=3.0", "f_w3", "p_w3")]:
            fw, fc, fp = res[fk]
            pw, pc, pp = res[pk]
            sub[f"{mname}_fc_{tag}"] = fc
            sub[f"{mname}_pc_{tag}"] = pc
            sub[f"{mname}_dc_{tag}"] = pc - fc
            sub[f"{mname}_dex_{tag}"] = (pc - pw) - (fc - fw)
            if tag == "w=1.0":
                sub[f"{mname}_fp_{tag}"] = fp
                sub[f"{mname}_pp_{tag}"] = pp
                sub[f"{mname}_dpi_{tag}"] = pp - fp

        # Between-region accuracy on lineage-specific peaks (2 <= n_sets <= 8!)
        avg_fc = 0.5 * (sub[f"{mname}_fc_w=1.0"] + sub[f"{mname}_pc_w=1.0"])
        avg_fp = 0.5 * (sub[f"{mname}_fp_w=1.0"] + sub[f"{mname}_pp_w=1.0"])
        pr_c = stats.pearsonr(avg_fc, sub["base_pb0"]).statistic
        sp_c = stats.spearmanr(avg_fc, sub["base_pb0"]).statistic
        r2_c = 1.0 - np.var(sub["base_pb0"] - avg_fc) / np.var(sub["base_pb0"])
        pr_p = stats.pearsonr(avg_fp, sub["base_pi"]).statistic
        sp_p = stats.spearmanr(avg_fp, sub["base_pi"]).statistic
        r2_p = 1.0 - np.var(sub["base_pi"] - avg_fp) / np.var(sub["base_pi"])
        print(f"  Between-region (2<=n_sets<=8): core vs p_b0 Pr={pr_c:.4f}, Sp={sp_c:.4f}, R2={r2_c:.4f} | pi vs pi_mix Pr={pr_p:.4f}, Sp={sp_p:.4f}, R2={r2_p:.4f}")

        # Marginal & differential NNLS on 9 lineage groups (w=1.0 pi_e)
        w_p0, _ = optimize.nnls(X_sub_i, sub[f"{mname}_fp_w=1.0"].to_numpy())
        w_p1, _ = optimize.nnls(X_sub_i, sub[f"{mname}_pp_w=1.0"].to_numpy())
        l_p0 = aggregate_lineages(w_p0[1:] / max(w_p0[1:].sum(), 1e-12), cluster_names)
        l_p1 = aggregate_lineages(w_p1[1:] / max(w_p1[1:].sum(), 1e-12), cluster_names)
        l_ravg = np.array([0.5 * (l_r0[g] + l_r1[g]) for g in LINEAGE_ORDER])
        l_pavg = np.array([0.5 * (l_p0[g] + l_p1[g]) for g in LINEAGE_ORDER])
        dl_pred = np.array([l_p1[g] - l_p0[g] for g in LINEAGE_ORDER])
        print(
            f"  9-lineage NNLS: avg share Pr={stats.pearsonr(l_pavg, l_ravg).statistic:+.3f} | "
            f"delta share (cond1-cond0) Pr={stats.pearsonr(dl_pred, dl_real).statistic:+.3f} (p={stats.pearsonr(dl_pred, dl_real).pvalue:.2e})"
        )

        # Differential & 28-cluster cell-state shift (RAW and CTRL!)
        for col in [f"{mname}_dc_w=1.0", f"{mname}_dc_CFG w=3.0", f"{mname}_dex_CFG w=3.0"]:
            y_raw = sub[col].to_numpy()
            y_ctrl = y_raw - X_ctrl_sub @ np.linalg.lstsq(X_ctrl_sub, y_raw, rcond=None)[0]
            for tag, yv in [("RAW ", y_raw), ("CTRL", y_ctrl)]:
                sub["_y"] = yv
                r_el_pb, p_el_pb = stats.pearsonr(yv, sub["d_pb0_ctrl"])
                r_el_pi, p_el_pi = stats.pearsonr(yv, sub["d_pi_ctrl"])
                c_p = cl_vec(sub, "_y")
                r_28_sub, p_28_sub = stats.pearsonr(c_p, real_sub_dpi)
                r_28_all, p_28_all = stats.pearsonr(c_p, real_all_lin_dpi)
                r_28_pb, p_28_pb = stats.pearsonr(c_p, real_all_lin_dpb)
                r_open = stats.pearsonr(yv, sub["base_pb0"]).statistic
                print(
                    f"  {col.replace(mname + '_', ''):<12s} [{tag}]: mean={yv.mean():+.4f}, r(open)={r_open:+.3f} | "
                    f"elem d_pb0 r={r_el_pb:+.4f} (p={p_el_pb:.1e}) | "
                    f"28-cl vs sub r={r_28_sub:+.3f} (p={p_28_sub:.1e}), vs ALL 2..8 d_pi r={r_28_all:+.3f} (p={p_28_all:.1e}), d_pb0 r={r_28_pb:+.3f}"
                )

    sub.drop(columns=["_y"], errors="ignore").to_csv(OUT_DIR / "lineage_specific_1500_eval.tsv", sep="\t", index=False)
    print(f"\nSaved {OUT_DIR / 'lineage_specific_1500_eval.tsv'}", flush=True)


if __name__ == "__main__":
    main()
