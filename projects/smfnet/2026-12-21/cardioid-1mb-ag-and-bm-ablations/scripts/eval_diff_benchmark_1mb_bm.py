"""Benchmark Controlled Experiment 2 (1 Mb AlphaGenome + clamped pooled b_m, epoch 96)
on held-out chr8 + chr20:
  Part 1: Exact CRE vs BG & father/proband condition gain (with pooled b_m conditioned)
  Part 2: Exact same 2,500-region differential benchmark at fixed efficiency = 0.0
          (w = 1.0 & CFG w = 3.0), side-by-side vs Exp 0 (2 kb) and Exp 1 (1 Mb AG)
  Part 3: Strict zero-overlap & cross-chromosome 28-cluster cell-state shift comparison
          (both RAW without poly3 and full-controlled) across Exp 0, Exp 1, and Exp 2!
"""

from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F
from pyfaidx import Fasta
from scipy.stats import pearsonr, spearmanr

from smf_net.cli import load_model_for_inference
from smf_net.data import dna_str_to_tensor
from smf_net.figwig_data import FigwigDataModuleConfig, FigwigSMFDataModule
from smf_net.long_range_dna import LongRangeDNAStore
from smf_net.model import MASK_TOKEN

CKPT = (
    "/scratch/users/diamant/smf_models/"
    "cardioid_002_cond_fiberseq_figwig_alphagenome_1mb_bm_unet_attn_muon_ema_k9_dilated_ci_n10_scratch_floor85_100ep/"
    "epoch96-step103305.ckpt"
)
LR_DIR = "/scratch/users/diamant/alphagenome_1mb_hg38_bf16"
EFF_DIR = "/scratch/users/diamant/fiberseq/cardioid_pooled_eff"
FASTA = "/scratch/groups/btrippe/ndiamant/reference/hg38.fa"
REG = "/scratch/users/diamant/smfnet_condition/regions_ci_v1"
BENCH_TSV = "/scratch/users/diamant/smfnet_condition/diff_bench/val_diff_benchmark_chr8_chr20.tsv"
ELEMS_PKL = Path("/scratch/users/diamant/smfnet_condition/cardioid_cellstate_eval/elements_19autosomes.pkl")
PEAKS_DIR = Path("/scratch/users/diamant/cardioid_peaks/peaks")
OUT_DIR = Path("/scratch/users/diamant/smfnet_condition/eval_1mb_bm_v1")


@torch.no_grad()
def part1_val_loss_decomp(model):
    print("\n================ PART 1: CRE vs BG & MASK-RATE DECOMPOSITION (1 Mb AG + b_m) ================", flush=True)
    dm = FigwigSMFDataModule(
        FigwigDataModuleConfig(
            fasta_path=FASTA,
            figwig_dir="/scratch/users/diamant/fiberseq/002_3/figwig",
            condition_figwig_dirs=["/scratch/users/diamant/fiberseq/002_1/figwig"],
            efficiency_dir=f"{EFF_DIR}/002_3",
            condition_efficiency_dirs=[f"{EFF_DIR}/002_1"],
            long_range_dna_dir=LR_DIR,
            long_range_rc_mode="strand",
            regions_bed=f"{REG}/kept_n10/kept_windows.bed",
            cre_bed=f"{REG}/ci_n10.bed",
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

        w_c = F.binary_cross_entropy_with_logits(logits_c.float(), x_0f, reduction="none").squeeze(2) * lw * loss_mask.float()
        w_u = F.binary_cross_entropy_with_logits(logits_u.float(), x_0f, reduction="none").squeeze(2) * lw * loss_mask.float()

        mask_rate = (1.0 - model.schedule.alpha_t(t)).cpu().numpy()
        bin_id = np.clip(np.searchsorted(edges, mask_rate, side="right") - 1, 0, 4)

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

    for label, idx in [("OVERALL", None), ("BACKGROUND (outside ci_n10)", 0), ("CRE (inside ci_n10)", 1)]:
        lc = (sum_cond.sum() / sum_valid.sum()) if idx is None else (sum_cond[idx].sum() / sum_valid[idx].sum())
        lu = (sum_uncond.sum() / sum_valid.sum()) if idx is None else (sum_uncond[idx].sum() / sum_valid[idx].sum())
        print(f"  {label:30s}: cond={lc:.5f}, uncond={lu:.5f}, gain={(lu - lc) * 1000:+.4f} mnats")

    print("\n  By condition (0=father, 1=proband) x region:")
    for c_lbl, cname in ((0, "father "), (1, "proband")):
        for r_idx, rname in ((0, "BG "), (1, "CRE")):
            lc = sum_cond_c[c_lbl, r_idx] / sum_valid_c[c_lbl, r_idx]
            lu = sum_uncond_c[c_lbl, r_idx] / sum_valid_c[c_lbl, r_idx]
            print(f"    {cname} {rname}: cond={lc:.5f}, uncond={lu:.5f}, gain={(lu - lc) * 1000:+.4f} mnats")


@torch.no_grad()
def part2_sampled_diff_benchmark(model):
    print("\n================ PART 2: SAMPLED DIFFERENTIAL BENCHMARK (1 Mb AG + b_m, eff=0.0, n=2500) ================", flush=True)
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

    R = 64
    B = 64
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

    out_tsv = OUT_DIR / "sampled_diff_benchmark_2500_1mb_bm.tsv"
    sub.to_csv(out_tsv, sep="\t", index=False)

    # Compare Exp 0 vs Exp 1 vs Exp 2
    base_df = pd.read_csv("/scratch/users/diamant/smfnet_condition/eval_v1/sampled_diff_benchmark_2500.tsv", sep="\t")
    m1_df = pd.read_csv("/scratch/users/diamant/smfnet_condition/eval_1mb_v1/sampled_diff_benchmark_2500_1mb.tsv", sep="\t")
    for label, df in [
        ("Exp 0: 2kb baseline   (ep 97)", base_df),
        ("Exp 1: 1Mb AG         (ep 99)", m1_df),
        ("Exp 2: 1Mb AG + b_m   (ep 96)", sub),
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
            rp_ex, pp_ex = pearsonr(resid(nondom[f"pred_dex_{tag}"].values), resid(nondom["obs_ex"].values))
            rp_dc, pp_dc = pearsonr(resid(nondom[f"pred_dc_{tag}"].values), resid(nondom["d_core_match"].values))
            rp_dw, pp_dw = pearsonr(resid(nondom[f"pred_dw_{tag}"].values), resid(nondom["d_win_match"].values))
            r_raw_all, p_raw_all = pearsonr(
                df[f"pred_dex_{tag}"].values,
                ((df.mean_core1 - df.mean_win1) - (df.mean_core0 - df.mean_win0)).values,
            )
            r_raw_dc, p_raw_dc = pearsonr(
                nondom[f"pred_dc_{tag}"].values,
                nondom["d_core_match"].values,
            )
            print(
                f"  {tag:9s} | dom d_core={dom[f'pred_dc_{tag}'].mean():+.4f} vs nondom={nondom[f'pred_dc_{tag}'].mean():+.4f} "
                f"(dom-nondom={(dom[f'pred_dc_{tag}'].mean() - nondom[f'pred_dc_{tag}'].mean()):+.4f}) "
                f"| raw ALL r(ex)={r_raw_all:+.4f} (p={p_raw_all:.2g}), nondom raw r(core)={r_raw_dc:+.4f} "
                f"| partial nondom: r(ex)={rp_ex:+.4f} (p={pp_ex:.2g}), r(core)={rp_dc:+.4f} (p={pp_dc:.2g}), r(win)={rp_dw:+.4f} (p={pp_dw:.2g})"
            )

    return base_df, m1_df, sub


def part3_cellstate_28clusters(base_df, m1_df, m2_df):
    print("\n================ PART 3: 28-CLUSTER CELL-STATE SHIFT (EXP 0 vs EXP 1 vs EXP 2) ================", flush=True)
    import sys
    sys.path.insert(0, "/scratch/users/diamant/smfnet_condition/eval_1mb_v1")
    from score_cellstate_cpu import (
        LINEAGE_GROUPS,
        bitmask_to_matrix,
        load_paired_val_elements,
        match_regions_to_elements,
    )

    cluster_names = [f.name.replace("_peaks_bpnet.narrowPeak", "") for f in sorted(PEAKS_DIR.glob("Ci_*_peaks_bpnet.narrowPeak"))]
    c2l = {c: g for g, cs in LINEAGE_GROUPS.items() for c in cs}
    el_val = load_paired_val_elements(pd.read_pickle(ELEMS_PKL))
    el_ok = el_val.dropna(subset=["pi_0", "pi_1", "pb0_0", "pb0_1"]).copy()
    el_clean = el_ok[(el_ok["n_sets"] >= 2) & (~el_ok["in_dom"])].copy()
    el_clean["base_pi"] = 0.5 * (el_clean["pi_0"] + el_clean["pi_1"])
    el_clean["base_pb0"] = 0.5 * (el_clean["pb0_0"] + el_clean["pb0_1"])
    X_ctrl = np.column_stack([
        np.ones(len(el_clean)),
        el_clean["base_pi"], el_clean["base_pi"]**2, el_clean["base_pi"]**3,
        el_clean["base_pb0"], el_clean["base_pb0"]**2, el_clean["base_pb0"]**3,
        el_clean["n_sets"],
    ])
    for col in ("d_pi", "d_pb0"):
        y = el_clean[col].to_numpy()
        el_clean[f"{col}_ctrl"] = y - X_ctrl @ np.linalg.lstsq(X_ctrl, y, rcond=None)[0]

    def cl_vec(df_sub, col):
        X = bitmask_to_matrix(df_sub["bitmask"].to_numpy())
        return np.array([df_sub[col].to_numpy()[X[:, k] > 0.5].mean() for k in range(28)])

    real_all_pi = cl_vec(el_clean, "d_pi_ctrl")
    real_all_pb = cl_vec(el_clean, "d_pb0_ctrl")
    real_lin28_pi = cl_vec(el_clean[el_clean["n_sets"].between(2, 8)], "d_pi_ctrl")
    real_chr8_pi = cl_vec(el_clean[el_clean["chrom"] == "chr8"], "d_pi_ctrl")
    real_chr20_pi = cl_vec(el_clean[el_clean["chrom"] == "chr20"], "d_pi_ctrl")

    for name, df in [
        ("Exp 0 (2 kb)", base_df),
        ("Exp 1 (1 Mb AG)", m1_df),
        ("Exp 2 (1 Mb AG + b_m)", m2_df),
    ]:
        act = match_regions_to_elements(df[df["cls"] == "active"].copy(), el_val, max_dist=150)
        nd = act.dropna(subset=["pi_0", "pi_1", "pred_dc_CFG w=3.0"]).copy()
        nd = nd[~nd["in_dom"]].copy()
        nd["base_pi"] = 0.5 * (nd["pi_0"] + nd["pi_1"])
        nd["base_pb0"] = 0.5 * (nd["pb0_0"] + nd["pb0_1"])
        X_m = np.column_stack([
            np.ones(len(nd)),
            nd["base_pi"], nd["base_pi"]**2, nd["base_pi"]**3,
            nd["base_pb0"], nd["base_pb0"]**2, nd["base_pb0"]**3,
            nd["n_sets"], nd["gc"],
        ])
        print(f"\n=== {name} (n={len(nd)} non-dom active) ===")
        for col in ["pred_dc_w=1.0", "pred_dex_w=1.0", "pred_dc_CFG w=3.0", "pred_dex_CFG w=3.0"]:
            y_raw = nd[col].to_numpy()
            y_ctrl = y_raw - X_m @ np.linalg.lstsq(X_m, y_raw, rcond=None)[0]
            for tag, yv in [("RAW (no resid) ", y_raw), ("CTRL(open+ns+gc)", y_ctrl)]:
                nd["_y"] = yv
                p_all = cl_vec(nd, "_y")
                p_c8 = cl_vec(nd[nd["chrom"] == "chr8"], "_y")
                p_c20 = cl_vec(nd[nd["chrom"] == "chr20"], "_y")
                r_all, p_ra = pearsonr(p_all, real_all_pi)
                r_pb, _ = pearsonr(p_all, real_all_pb)
                r_dis, p_dis = pearsonr(p_all, real_lin28_pi)
                r_820, _ = pearsonr(p_c8, real_chr20_pi)
                r_208, _ = pearsonr(p_c20, real_chr8_pi)
                r_open = pearsonr(yv, nd["base_pb0"].to_numpy()).statistic
                print(
                    f"  {col:<18s} [{tag}]: vs ALL r={r_all:+.3f} (p={p_ra:.1e}), pb0={r_pb:+.3f} | "
                    f"DISJOINT 2..8 r={r_dis:+.3f} (p={p_dis:.1e}) | 8->20={r_820:+.3f}, 20->8={r_208:+.3f} | r(y,open)={r_open:+.3f}"
                )
        # Also print top/bottom 5 clusters for Exp 2 RAW w=1.0 & CFG w=3.0
        if "b_m" in name:
            print("  Exp 2 RAW pred_dc_w=1.0 & CFG w=3.0 (NO residualization!) on top/bottom real clusters:")
            p_w1 = cl_vec(nd, "pred_dc_w=1.0")
            p_w3 = cl_vec(nd, "pred_dc_CFG w=3.0")
            order = np.argsort(real_all_pb)[::-1]
            for idx in list(order[:5]) + list(order[-5:]):
                cn = cluster_names[idx]
                print(
                    f"    {cn:<6s} ({c2l[cn]:<18s}): real_dpb0_ctrl={real_all_pb[idx]:+.4f} | "
                    f"Exp2 RAW w=1={p_w1[idx]:+.4f} | Exp2 RAW CFG w=3={p_w3[idx]:+.4f}"
                )


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    model = load_model_for_inference(CKPT, "cuda")
    part1_val_loss_decomp(model)
    base_df, m1_df, m2_df = part2_sampled_diff_benchmark(model)
    part3_cellstate_28clusters(base_df, m1_df, m2_df)


if __name__ == "__main__":
    main()
