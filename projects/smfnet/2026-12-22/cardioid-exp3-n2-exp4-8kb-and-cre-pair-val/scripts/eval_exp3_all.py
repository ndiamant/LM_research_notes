"""Comprehensive apples-to-apples evaluation of Controlled Experiment 3
(1 Mb AG + clamped pooled b_m + kept_n2_bg25, epoch99-step145400.ckpt)
compared directly against Exp 0 (2 kb), Exp 1 (+1 Mb AG), and Exp 2 (+1 Mb AG + b_m, kept_n10):

  Part 0: Print Exp 3 training/val summary from csv/metrics.csv
  Part 1: Exact apples-to-apples val loss + CRE/BG condition gain on kept_n10 val loader
          (AND on kept_n2_bg25 val loader)
  Part 2: Exact 2,500-region kept_n10 differential benchmark (eff=0.0, w=1.0 & CFG w=3.0)
          + 28-cluster cell-state shift comparison
  Part 3: Exact 1,500 clean lineage-specific val peaks (2 <= n_sets <= 8) comparison
          (between-region R^2, per-region d_pb0, 28-cluster RAW/CTRL shift, 9-lineage NNLS Δ%)
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F
from pyfaidx import Fasta
from scipy import optimize, special, stats

from smf_net.cli import load_model_for_inference
from smf_net.data import dna_str_to_tensor
from smf_net.figwig_data import FigwigDataModuleConfig, FigwigSMFDataModule
from smf_net.long_range_dna import LongRangeDNAStore
from smf_net.model import MASK_TOKEN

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
    match_regions_to_elements,
)

RUN3_DIR = Path(
    "/scratch/users/diamant/smf_models/"
    "cardioid_002_cond_fiberseq_figwig_alphagenome_1mb_bm_n2_bg25_unet_attn_muon_ema_k9_dilated_scratch_floor85_100ep"
)
CKPT3 = str(RUN3_DIR / "epoch99-step145400.ckpt")
CKPT2 = (
    "/scratch/users/diamant/smf_models/"
    "cardioid_002_cond_fiberseq_figwig_alphagenome_1mb_bm_unet_attn_muon_ema_k9_dilated_ci_n10_scratch_floor85_100ep/"
    "epoch96-step103305.ckpt"
)
LR_DIR = "/scratch/users/diamant/alphagenome_1mb_hg38_bf16"
EFF_DIR = "/scratch/users/diamant/fiberseq/cardioid_pooled_eff"
FASTA = "/scratch/groups/btrippe/ndiamant/reference/hg38.fa"
REG = "/scratch/users/diamant/smfnet_condition/regions_ci_v1"
BENCH_TSV = "/scratch/users/diamant/smfnet_condition/diff_bench/val_diff_benchmark_chr8_chr20.tsv"
LIN_TSV = Path("/scratch/users/diamant/smfnet_condition/eval_1mb_bm_v1/lineage_specific_1500_eval.tsv")
OUT_DIR = Path("/scratch/users/diamant/smfnet_condition/eval_1mb_bm_n2_v1")


def part0_csv_summary() -> None:
    print("\n================ PART 0: EXP 3 CSV METRICS SUMMARY (kept_n2_bg25 val) ================", flush=True)
    df = pd.read_csv(RUN3_DIR / "csv/metrics.csv")
    v = df[df["val/loss"].notna()].copy()
    best = v.loc[v["val/loss"].idxmin()]
    t_row = df[(df["epoch"] == best["epoch"]) & df["train/loss_epoch"].notna()]
    t_loss = float(t_row["train/loss_epoch"].iloc[-1]) if len(t_row) else float("nan")
    print(f"  n_val_epochs={len(v)}, best ep={int(best['epoch'])}, last ep={int(v.iloc[-1]['epoch'])}")
    for c in [
        "val/loss", "val/loss_uncond", "val/loss_cre", "val/loss_bg",
        "val/loss_cond0", "val/loss_cond1", "val_mask/xent_m0.8-1.0", "val/epoch_time",
    ]:
        if c in best and pd.notna(best[c]):
            print(f"  {c:<24s}: {best[c]:.6f}")
    print(f"  uncond - cond (mnats)   : {(best['val/loss_uncond'] - best['val/loss'])*1000:+.4f}")
    print(f"  train/loss_epoch        : {t_loss:.6f}  (val - train = {(best['val/loss'] - t_loss)*1000:+.3f} mnats)")


@torch.no_grad()
def eval_val_loader_decomp(model, label: str, regions_bed: str, cre_bed: str) -> None:
    print(f"\n--- Val loss & CRE/BG decomposition on {label} ---", flush=True)
    dm = FigwigSMFDataModule(
        FigwigDataModuleConfig(
            fasta_path=FASTA,
            figwig_dir="/scratch/users/diamant/fiberseq/002_3/figwig",
            condition_figwig_dirs=["/scratch/users/diamant/fiberseq/002_1/figwig"],
            efficiency_dir=f"{EFF_DIR}/002_3",
            condition_efficiency_dirs=[f"{EFF_DIR}/002_1"],
            long_range_dna_dir=LR_DIR,
            long_range_rc_mode="strand",
            regions_bed=regions_bed,
            cre_bed=cre_bed,
            assay_type="fiberseq_m6a",
            region_length=2114,
            model_input_length=2048,
            min_overlap=500,
            min_spanning_molecules=32,
            min_spanning_per_condition=10,
            train_chrm=["chr21"],
            val_chrm=["chr8", "chr20"],
            test_chrm=["chr1"],
            batch_size=128,
            num_workers=4,
            reads_per_region=32,
        )
    )
    dm.setup("validate")
    loader = dm.val_dataloader()

    edges = np.array([0.0, 0.2, 0.4, 0.6, 0.8, 1.0001])
    sum_cond = np.zeros((2, 5), dtype=np.float64)
    sum_uncond = np.zeros((2, 5), dtype=np.float64)
    sum_valid = np.zeros((2, 5), dtype=np.float64)
    sum_xent_hi = 0.0
    sum_mask_hi = 0.0
    sum_cond_c = np.zeros((2, 2), dtype=np.float64)
    sum_uncond_c = np.zeros((2, 2), dtype=np.float64)
    sum_valid_c = np.zeros((2, 2), dtype=np.float64)

    for batch_idx, batch in enumerate(loader):
        batch = batch.to("cuda", torch.float32)
        dna = batch.dna
        lr = batch.long_range_dna
        eff = batch.efficiency
        bsz, _, dna_len = dna.shape
        x_0 = model._center_crop_smf(batch.smf.long(), dna_len)
        cre = model._center_crop_smf(batch.cre, dna_len).unsqueeze(1)
        valid_mask = x_0 != -1
        R = x_0.shape[1]

        gen = torch.Generator(device="cuda").manual_seed(batch_idx)
        base = torch.linspace(0, 1 - 1 / R, steps=R, device="cuda")
        t = (base + torch.rand(bsz, 1, device="cuda", generator=gen)) % 1
        x_t = model._noise(x_0, t, gen, model.schedule)
        loss_mask = valid_mask & (x_t == MASK_TOKEN)
        x_t_oh = model._encode_smf_tokens(x_t)
        x_0f = x_0.float().unsqueeze(2)
        lw = model.schedule.cross_entropy_loss_weight(t)
        cond = batch.condition.long()

        with torch.autocast("cuda", dtype=torch.bfloat16):
            logits_c = model._predict(x_t_oh, dna, eff, dna=dna, condition=cond, long_range_dna=lr)
            logits_u = model._predict(x_t_oh, dna, eff, dna=dna, condition=torch.full_like(cond, -1), long_range_dna=lr)

        bce_c = F.binary_cross_entropy_with_logits(logits_c.float(), x_0f, reduction="none").squeeze(2)
        w_c = bce_c * lw * loss_mask.float()
        w_u = F.binary_cross_entropy_with_logits(logits_u.float(), x_0f, reduction="none").squeeze(2) * lw * loss_mask.float()

        mask_rate = (1.0 - model.schedule.alpha_t(t)).cpu().numpy()
        bin_id = np.clip(np.searchsorted(edges, mask_rate, side="right") - 1, 0, 4)
        hi = torch.as_tensor(mask_rate >= 0.8, device="cuda")
        sum_xent_hi += float((bce_c * loss_mask.float() * hi.unsqueeze(-1)).sum().item())
        sum_mask_hi += float((loss_mask.float() * hi.unsqueeze(-1)).sum().item())

        for reg_idx, reg_mask in ((0, ~cre), (1, cre)):
            vm = valid_mask & reg_mask
            wc_r = (w_c * vm).sum(-1).cpu().numpy()
            wu_r = (w_u * vm).sum(-1).cpu().numpy()
            nv_r = vm.sum(-1).cpu().numpy()
            for b in range(5):
                sel = bin_id == b
                sum_cond[reg_idx, b] += wc_r[sel].sum()
                sum_uncond[reg_idx, b] += wu_r[sel].sum()
                sum_valid[reg_idx, b] += nv_r[sel].sum()
            cond_np = cond.cpu().numpy()
            for c_lbl in (0, 1):
                sel = cond_np == c_lbl
                sum_cond_c[c_lbl, reg_idx] += wc_r[sel].sum()
                sum_uncond_c[c_lbl, reg_idx] += wu_r[sel].sum()
                sum_valid_c[c_lbl, reg_idx] += nv_r[sel].sum()

    for lbl, idx in [("OVERALL", None), ("BACKGROUND", 0), ("CRE", 1)]:
        lc = (sum_cond.sum() / sum_valid.sum()) if idx is None else (sum_cond[idx].sum() / sum_valid[idx].sum())
        lu = (sum_uncond.sum() / sum_valid.sum()) if idx is None else (sum_uncond[idx].sum() / sum_valid[idx].sum())
        print(f"  {lbl:14s}: cond={lc:.5f}, uncond={lu:.5f}, gain={(lu - lc) * 1000:+.4f} mnats")
    print(f"  xent_m0.8-1.0 : {sum_xent_hi / max(sum_mask_hi, 1.0):.5f}")
    for c_lbl, cname in ((0, "father "), (1, "proband")):
        for r_idx, rname in ((0, "BG "), (1, "CRE")):
            lc = sum_cond_c[c_lbl, r_idx] / sum_valid_c[c_lbl, r_idx]
            lu = sum_uncond_c[c_lbl, r_idx] / sum_valid_c[c_lbl, r_idx]
            print(f"    {cname} {rname}: cond={lc:.5f}, uncond={lu:.5f}, gain={(lu - lc) * 1000:+.4f} mnats")


@torch.no_grad()
def part2_kept_n10_benchmark(model):
    print("\n================ PART 2: 2,500-REGION kept_n10 DIFFERENTIAL BENCHMARK (Exp 3, eff=0.0) ================", flush=True)
    bench = pd.read_csv(BENCH_TSV, sep="\t")
    rng = np.random.default_rng(0)
    any_hit = (bench.q_win_match < 0.10) | (bench.q_core_match < 0.10) | (bench.q_win_ols < 0.10) | (bench.q_core_ols < 0.10)
    hit_idx = np.flatnonzero(any_hit.values)
    rest_idx = np.flatnonzero(~any_hit.values)
    pick = np.sort(np.concatenate([hit_idx, rng.choice(rest_idx, min(2500 - len(hit_idx), len(rest_idx)), replace=False)]))
    sub = bench.iloc[pick].reset_index(drop=True)

    fasta = Fasta(FASTA, as_raw=True, sequence_always_upper=True)
    lr_store = LongRangeDNAStore(LR_DIR, rc_mode="strand")
    dna_tensors, lr_tensors, at_masks = [], [], []
    for _, r in sub.iterrows():
        mid = (int(r["start"]) + int(r["end"])) // 2
        seq = str(fasta[r["chrom"]][mid - 1024 : mid + 1024])
        dna_tensors.append(dna_str_to_tensor(seq))
        lr_tensors.append(lr_store.slice_window(r["chrom"], mid - 1024, 2048, reverse_complement=False))
        s = np.frombuffer(seq[512:1536].encode(), dtype=np.uint8)
        at_masks.append((s == ord("A")) | (s == ord("T")))
    dna_all = torch.stack(dna_tensors, dim=0)
    lr_all = torch.stack(lr_tensors, dim=0)
    at_all = np.stack(at_masks, axis=0)
    core_mask = np.zeros(1024, dtype=bool)
    core_mask[512 - 150 : 512 + 151] = True

    R, B = 64, 64
    res = {}
    for key, cond, w in [("f_w1", 0, 1.0), ("p_w1", 1, 1.0), ("f_w3", 0, 3.0), ("p_w3", 1, 3.0)]:
        win_means = np.zeros(len(sub), dtype=np.float64)
        core_means = np.zeros(len(sub), dtype=np.float64)
        for s0 in range(0, len(sub), B):
            s1 = min(s0 + B, len(sub))
            gen = torch.Generator(device="cuda").manual_seed(1000 + s0)
            out = model.sample(
                dna_all[s0:s1],
                reads_per_region=R,
                sample_steps=32,
                generator=gen,
                compute_dtype=torch.bfloat16,
                condition=cond,
                guidance_scale=w,
                efficiency=0.0,
                long_range_dna=lr_all[s0:s1],
            ).cpu().numpy()
            acc = np.where(out == -1, -1, 1 - out)
            at_b = at_all[s0:s1][:, None, :]
            v = (acc != -1) & at_b
            win_means[s0:s1] = ((acc == 1) & v).sum((1, 2)) / np.maximum(v.sum((1, 2)), 1)
            vc = v & core_mask[None, None, :]
            core_means[s0:s1] = ((acc == 1) & vc).sum((1, 2)) / np.maximum(vc.sum((1, 2)), 1)
        res[key] = (win_means, core_means)
        print(f"  {key:5s} (eff=0.0): global mean_win={win_means.mean():.4f}, mean_core={core_means.mean():.4f}", flush=True)

    for tag, fk, pk in [("w=1.0", "f_w1", "p_w1"), ("CFG w=3.0", "f_w3", "p_w3")]:
        fw, fc = res[fk]
        pw, pc = res[pk]
        sub[f"pred_fw_{tag}"] = fw
        sub[f"pred_fc_{tag}"] = fc
        sub[f"pred_pw_{tag}"] = pw
        sub[f"pred_pc_{tag}"] = pc
        sub[f"pred_dw_{tag}"] = pw - fw
        sub[f"pred_dc_{tag}"] = pc - fc
        sub[f"pred_dex_{tag}"] = (pc - pw) - (fc - fw)

    out_tsv = OUT_DIR / "sampled_diff_benchmark_2500_1mb_bm_n2.tsv"
    sub.to_csv(out_tsv, sep="\t", index=False)

    m1_df = pd.read_csv("/scratch/users/diamant/smfnet_condition/eval_1mb_v1/sampled_diff_benchmark_2500_1mb.tsv", sep="\t")
    m2_df = pd.read_csv("/scratch/users/diamant/smfnet_condition/eval_1mb_bm_v1/sampled_diff_benchmark_2500_1mb_bm.tsv", sep="\t")
    for label, df in [
        ("Exp 1: 1Mb AG (kept_n10)       ", m1_df),
        ("Exp 2: 1Mb + b_m (kept_n10)    ", m2_df),
        ("Exp 3: 1Mb + b_m (kept_n2_bg25)", sub),
    ]:
        print(f"\n=== {label} ===")
        dom = df[df.in_dom]
        nondom = df[~df.in_dom & df.d_core_match.notna() & df.d_win_match.notna()].copy()
        nondom["obs_ex"] = (nondom.mean_core1 - nondom.mean_win1) - (nondom.mean_core0 - nondom.mean_win0)
        nondom["base_core"] = 0.5 * (nondom.mean_core0 + nondom.mean_core1)
        nondom["base_win"] = 0.5 * (nondom.mean_win0 + nondom.mean_win1)
        nondom["base_ex"] = nondom.base_core - nondom.base_win
        X = np.column_stack([
            np.ones(len(nondom)), nondom.base_core, nondom.base_win, nondom.base_ex, nondom.gc,
            nondom.base_core**2, nondom.base_win**2, nondom.base_ex**2,
        ])
        def resid(y):
            beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
            return y - X @ beta
        for tag in ("w=1.0", "CFG w=3.0"):
            rp_ex, pp_ex = stats.pearsonr(resid(nondom[f"pred_dex_{tag}"].values), resid(nondom["obs_ex"].values))
            rp_dc, pp_dc = stats.pearsonr(resid(nondom[f"pred_dc_{tag}"].values), resid(nondom["d_core_match"].values))
            rp_dw, pp_dw = stats.pearsonr(resid(nondom[f"pred_dw_{tag}"].values), resid(nondom["d_win_match"].values))
            r_raw_all, p_raw_all = stats.pearsonr(
                df[f"pred_dex_{tag}"].values,
                ((df.mean_core1 - df.mean_win1) - (df.mean_core0 - df.mean_win0)).values,
            )
            r_raw_dc, _ = stats.pearsonr(nondom[f"pred_dc_{tag}"].values, nondom["d_core_match"].values)
            print(
                f"  {tag:9s} | dom={dom[f'pred_dc_{tag}'].mean():+.4f} vs nd={nondom[f'pred_dc_{tag}'].mean():+.4f} "
                f"(d={(dom[f'pred_dc_{tag}'].mean() - nondom[f'pred_dc_{tag}'].mean()):+.4f}) "
                f"| raw ALL r(ex)={r_raw_all:+.4f}, nd raw r(core)={r_raw_dc:+.4f} "
                f"| partial nd: r(ex)={rp_ex:+.4f} (p={pp_ex:.1e}), r(core)={rp_dc:+.4f} (p={pp_dc:.1e}), r(win)={rp_dw:+.4f} (p={pp_dw:.1e})"
            )


@torch.no_grad()
def part3_lineage_specific_1500(model):
    print("\n================ PART 3: 1,500 LINEAGE-SPECIFIC VAL PEAKS (2 <= n_sets <= 8) ================", flush=True)
    sub = pd.read_csv(LIN_TSV, sep="\t")
    cluster_names = [f.name.replace("_peaks_bpnet.narrowPeak", "") for f in sorted(PEAKS_DIR.glob("Ci_*_peaks_bpnet.narrowPeak"))]

    el_val = load_paired_val_elements(pd.read_pickle(ELEMS_PKL))
    el_ok = el_val.dropna(subset=["pi_0", "pi_1", "pb0_0", "pb0_1"]).copy()
    lin_all = el_ok[(el_ok["n_sets"].between(2, 8)) & (~el_ok["in_dom"])].copy()
    lin_all["base_pi"] = 0.5 * (lin_all["pi_0"] + lin_all["pi_1"])
    lin_all["base_pb0"] = 0.5 * (lin_all["pb0_0"] + lin_all["pb0_1"])
    X_lin_all = np.column_stack([
        np.ones(len(lin_all)),
        lin_all["base_pi"], lin_all["base_pi"] ** 2, lin_all["base_pi"] ** 3,
        lin_all["base_pb0"], lin_all["base_pb0"] ** 2, lin_all["base_pb0"] ** 3,
        lin_all["n_sets"],
    ])
    for col in ("d_pi", "d_pb0"):
        y = lin_all[col].to_numpy()
        lin_all[f"{col}_ctrl"] = y - X_lin_all @ np.linalg.lstsq(X_lin_all, y, rcond=None)[0]

    fasta = Fasta(FASTA, as_raw=True, sequence_always_upper=True)
    lr_store = LongRangeDNAStore(LR_DIR, rc_mode="strand")
    dna_tensors, lr_tensors, at_masks = [], [], []
    for r in sub.itertuples(index=False):
        mid = int(r.centre)
        seq = str(fasta[r.chrom][mid - 1024 : mid + 1024])
        dna_tensors.append(dna_str_to_tensor(seq))
        lr_tensors.append(lr_store.slice_window(r.chrom, mid - 1024, 2048, reverse_complement=False))
        s = np.frombuffer(seq[512:1536].encode(), dtype=np.uint8)
        at_masks.append((s == ord("A")) | (s == ord("T")))
    dna_all = torch.stack(dna_tensors, dim=0)
    lr_all = torch.stack(lr_tensors, dim=0)
    at_all = np.stack(at_masks, axis=0)
    core_mask = np.zeros(1024, dtype=bool)
    core_mask[512 - 150 : 512 + 151] = True

    R, B = 64, 64
    a_closed_ref = float(special.logit(0.0911))
    mname = "Exp3_1Mb_bm_n2"
    res = {}
    for key, cond, w in [("f_w1", 0, 1.0), ("p_w1", 1, 1.0), ("f_w3", 0, 3.0), ("p_w3", 1, 3.0)]:
        win_means = np.zeros(len(sub), dtype=np.float64)
        core_means = np.zeros(len(sub), dtype=np.float64)
        pi_vals = np.zeros(len(sub), dtype=np.float64)
        for s0 in range(0, len(sub), B):
            s1 = min(s0 + B, len(sub))
            gen = torch.Generator(device="cuda").manual_seed(2000 + s0)
            out = model.sample(
                dna_all[s0:s1],
                reads_per_region=R,
                sample_steps=32,
                generator=gen,
                compute_dtype=torch.bfloat16,
                condition=cond,
                guidance_scale=w,
                efficiency=0.0,
                long_range_dna=lr_all[s0:s1],
            ).cpu().numpy()
            acc = np.where(out == -1, -1, 1 - out)
            at_b = at_all[s0:s1][:, None, :]
            v = (acc != -1) & at_b
            win_means[s0:s1] = ((acc == 1) & v).sum((1, 2)) / np.maximum(v.sum((1, 2)), 1)
            vc = v & core_mask[None, None, :]
            core_means[s0:s1] = ((acc == 1) & vc).sum((1, 2)) / np.maximum(vc.sum((1, 2)), 1)
            if key in ("f_w1", "p_w1"):
                for j in range(s1 - s0):
                    k_m = ((acc[j] == 1) & vc[j]).sum(axis=1).astype(np.float64)
                    n_m = vc[j].sum(axis=1).astype(np.float64)
                    pi_vals[s0 + j] = fit_two_component_pi_const_b(k_m, n_m, a_closed_ref, 0.0)
        res[key] = (win_means, core_means, pi_vals)
        print(f"  {key:5s}: mean_win={win_means.mean():.4f}, mean_core={core_means.mean():.4f}", flush=True)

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

    out_lin = OUT_DIR / "lineage_specific_1500_eval_exp0123.tsv"
    sub.to_csv(out_lin, sep="\t", index=False)

    def cl_vec(df_s: pd.DataFrame, col: str) -> np.ndarray:
        X = bitmask_to_matrix(df_s["bitmask"].to_numpy())
        return np.array([df_s[col].to_numpy()[X[:, k] > 0.5].mean() for k in range(28)])

    real_all_lin_dpi = cl_vec(lin_all, "d_pi_ctrl")
    real_all_lin_dpb = cl_vec(lin_all, "d_pb0_ctrl")
    real_sub_dpi = cl_vec(sub, "d_pi_ctrl")

    X_sub = bitmask_to_matrix(sub["bitmask"].to_numpy())
    X_sub_i = np.column_stack([np.ones(len(sub)), X_sub])
    X_ctrl_sub = np.column_stack([
        np.ones(len(sub)),
        sub["base_pi"], sub["base_pi"] ** 2, sub["base_pi"] ** 3,
        sub["base_pb0"], sub["base_pb0"] ** 2, sub["base_pb0"] ** 3,
        sub["n_sets"], sub["gc"],
    ])

    def nnls_shares(y):
        w, _ = optimize.nnls(X_sub_i, y)
        return aggregate_lineages(w[1:] / max(w[1:].sum(), 1e-12), cluster_names)

    r0 = nnls_shares(sub["pi_0"].to_numpy())
    r1 = nnls_shares(sub["pi_1"].to_numpy())
    l_ravg = np.array([0.5 * (r0[g] + r1[g]) for g in LINEAGE_ORDER])
    dl_real = np.array([r1[g] - r0[g] for g in LINEAGE_ORDER])

    dl_by_model = {}
    for mn in ("Exp0_2kb", "Exp1_1Mb", "Exp2_1Mb_bm", "Exp3_1Mb_bm_n2"):
        print(f"\n=== {mn} on 1,500 clean lineage-specific peaks (2<=n_sets<=8) ===")
        avg_fc = 0.5 * (sub[f"{mn}_fc_w=1.0"] + sub[f"{mn}_pc_w=1.0"])
        avg_fp = 0.5 * (sub[f"{mn}_fp_w=1.0"] + sub[f"{mn}_pp_w=1.0"])
        pr_c = stats.pearsonr(avg_fc, sub["base_pb0"]).statistic
        sp_c = stats.spearmanr(avg_fc, sub["base_pb0"]).statistic
        r2_c = 1.0 - np.var(sub["base_pb0"] - avg_fc) / np.var(sub["base_pb0"])
        pr_p = stats.pearsonr(avg_fp, sub["base_pi"]).statistic
        sp_p = stats.spearmanr(avg_fp, sub["base_pi"]).statistic
        r2_p = 1.0 - np.var(sub["base_pi"] - avg_fp) / np.var(sub["base_pi"])
        print(f"  Between-region: core vs p_b0 Pr={pr_c:.4f}, Sp={sp_c:.4f}, R2={r2_c:.4f} | pi vs pi_mix Pr={pr_p:.4f}, Sp={sp_p:.4f}, R2={r2_p:.4f}")

        p0 = nnls_shares(sub[f"{mn}_fp_w=1.0"].to_numpy())
        p1 = nnls_shares(sub[f"{mn}_pp_w=1.0"].to_numpy())
        l_pavg = np.array([0.5 * (p0[g] + p1[g]) for g in LINEAGE_ORDER])
        dl_pred = np.array([p1[g] - p0[g] for g in LINEAGE_ORDER])
        dl_by_model[mn] = dl_pred
        slope_dl = float(np.dot(dl_real, dl_pred) / np.dot(dl_real, dl_real))
        r_dl, p_dl = stats.pearsonr(dl_pred, dl_real)
        print(f"  9-lineage NNLS: avg Pr={stats.pearsonr(l_pavg, l_ravg).statistic:+.3f} | delta Pr={r_dl:+.3f} (p={p_dl:.2e}), amplitude slope={slope_dl:.3f}")

        for col in [f"{mn}_dc_w=1.0", f"{mn}_dc_CFG w=3.0", f"{mn}_dex_CFG w=3.0"]:
            y_raw = sub[col].to_numpy()
            y_ctrl = y_raw - X_ctrl_sub @ np.linalg.lstsq(X_ctrl_sub, y_raw, rcond=None)[0]
            for tag, yv in [("RAW ", y_raw), ("CTRL", y_ctrl)]:
                sub["_y"] = yv
                r_el, p_el = stats.pearsonr(yv, sub["d_pb0_ctrl"])
                c_p = cl_vec(sub, "_y")
                r_sub, p_sub = stats.pearsonr(c_p, real_sub_dpi)
                r_all, p_all = stats.pearsonr(c_p, real_all_lin_dpi)
                r_pb, _ = stats.pearsonr(c_p, real_all_lin_dpb)
                r_open = stats.pearsonr(yv, sub["base_pb0"]).statistic
                print(
                    f"  {col.replace(mn + '_', ''):<13s} [{tag}]: mean={yv.mean():+.4f}, r(open)={r_open:+.3f} | "
                    f"elem d_pb0 r={r_el:+.4f} (p={p_el:.1e}) | "
                    f"28-cl sub={r_sub:+.3f}, ALL d_pi={r_all:+.3f} (p={p_all:.1e}), d_pb0={r_pb:+.3f}"
                )

    print("\n=== 9-lineage NNLS Δ% (proband - father, w=1.0) across all 4 models ===")
    print(f"{'Lineage':<20s} | {'Real avg':>8s} {'Real Δ':>7s} | {'Exp0 Δ':>7s} | {'Exp1 Δ':>7s} | {'Exp2 Δ':>7s} | {'Exp3 Δ':>7s}")
    for i, g in enumerate(LINEAGE_ORDER):
        print(
            f"{g:<20s} | {100*l_ravg[i]:7.1f}% {100*dl_real[i]:+6.2f}% | "
            f"{100*dl_by_model['Exp0_2kb'][i]:+6.2f}% | {100*dl_by_model['Exp1_1Mb'][i]:+6.2f}% | "
            f"{100*dl_by_model['Exp2_1Mb_bm'][i]:+6.2f}% | {100*dl_by_model['Exp3_1Mb_bm_n2'][i]:+6.2f}%"
        )


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    part0_csv_summary()
    model3 = load_model_for_inference(CKPT3, "cuda")
    print("\n================ PART 1: APPLES-TO-APPLES VAL LOSS DECOMPOSITION ================", flush=True)
    eval_val_loader_decomp(model3, "Exp 3 on kept_n10 (apples-to-apples vs Exp 2)", f"{REG}/kept_n10/kept_windows.bed", f"{REG}/ci_n10.bed")
    eval_val_loader_decomp(model3, "Exp 3 on kept_n2_bg25 (its own val set)", f"{REG}/kept_n2_bg25/kept_windows.bed", f"{REG}/ci_n2.bed")
    part2_kept_n10_benchmark(model3)
    part3_lineage_specific_1500(model3)

    # Also check Exp 2 on kept_n2_bg25 val loader for complete 2x2 val-loss matrix!
    del model3
    torch.cuda.empty_cache()
    model2 = load_model_for_inference(CKPT2, "cuda")
    eval_val_loader_decomp(model2, "Exp 2 on kept_n2_bg25 (cross-eval!)", f"{REG}/kept_n2_bg25/kept_windows.bed", f"{REG}/ci_n2.bed")


if __name__ == "__main__":
    main()
