"""Option A diagnostics for Controlled Experiment 4 (8 kb SMF, epoch 24):
  Test 1: Does increasing sample_steps (32 -> 128) lift the 2-7 kb Same (J>=0.5) - Disjoint (J=0)
          c_cell gap in generated 8 kb reads (b_m = 0.0)?
  Test 2: Exp 4 (ep 24) on all 1,500 clean lineage-specific val peaks (2 <= n_sets <= 8, b_m = 0.0,
          w = 1.0 & CFG w = 3.0), scored on the central 300 bp core & 1 kb window directly against
          Exp 0, Exp 1, Exp 2, and Exp 3!
  Test 3: Exp 4 (ep 24) on a stratified 800-region kept_n10 differential subset (ALL 20q/8q domain
          regions + ALL q < 0.10 hits + random non-domain active regions) at b_m = 0.0 (w=1 & CFG w=3),
          comparing directly against Exp 2 and Exp 3 on the exact same 800 regions!
"""

from __future__ import annotations

import math
import sys
import time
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
    LINEAGE_ORDER,
    PEAKS_DIR,
    aggregate_lineages,
    bitmask_to_matrix,
    fit_two_component_pi_const_b,
    load_paired_val_elements,
)

CKPT_EP24 = (
    "/scratch/users/diamant/smf_models/"
    "cardioid_002_cond_fiberseq_figwig_8kb_alphagenome_1mb_bm_n2_bg25_jitter_unet_attn_muon_ema_k9_dilated_scratch_floor85_40ep/"
    "periodic/epoch24.ckpt"
)
FASTA_PATH = "/scratch/groups/btrippe/ndiamant/reference/hg38.fa"
LR_DIR = "/scratch/users/diamant/alphagenome_1mb_hg38_bf16"
SAMP24_TSV = Path("/scratch/users/diamant/smfnet_condition/cre_pairs_val_8kb/scores_exp4_ep24_sampled.tsv")
LIN_TSV = Path("/scratch/users/diamant/smfnet_condition/eval_1mb_bm_n2_v1/lineage_specific_1500_eval_exp0123.tsv")
BENCH2_TSV = Path("/scratch/users/diamant/smfnet_condition/eval_1mb_bm_v1/sampled_diff_benchmark_2500_1mb_bm.tsv")
BENCH3_TSV = Path("/scratch/users/diamant/smfnet_condition/eval_1mb_bm_n2_v1/sampled_diff_benchmark_2500_1mb_bm_n2.tsv")
OUT_DIR = Path("/scratch/users/diamant/smfnet_condition/eval_exp4_8kb_v1")

SMF_WIDTH = 8192
DNA_FLANK = 512
MODEL_INPUT_LEN = SMF_WIDTH + 2 * DNA_FLANK  # 9216
CORE_HW = 150
OPEN_THR_B0 = 0.35


@torch.no_grad()
def test1_sample_steps_128(model, fasta: Fasta, lr_store: LongRangeDNAStore) -> None:
    print("\n================ TEST 1: SAMPLE STEPS 32 vs 128 ON 2-7 kb SAME vs DISJOINT PAIRS ================", flush=True)
    t0 = time.time()
    df = pd.read_csv(SAMP24_TSV, sep="\t")
    ll27 = df[(df["ptype"] == "lin_lin") & (df["distance"].between(2000, 7000)) & df["samp_r_uncond"].notna()].copy()
    same = ll27[ll27["jaccard"] >= 0.50].copy()
    rng = np.random.default_rng(7)
    disj_all = ll27[ll27["jaccard"] == 0].copy()
    disj = disj_all.iloc[np.sort(rng.choice(len(disj_all), min(len(same), len(disj_all)), replace=False))].copy()
    sub = pd.concat([same, disj], ignore_index=True)
    print(f"Selected {len(same)} Same (J>=0.5) + {len(disj)} Disjoint (J=0) pairs at 2-7 kb (total={len(sub)})", flush=True)

    R = 64
    B = 16
    r128 = np.full(len(sub), np.nan, dtype=np.float64)
    n11 = np.zeros(len(sub), dtype=np.int64)
    n10 = np.zeros(len(sub), dtype=np.int64)
    n01 = np.zeros(len(sub), dtype=np.int64)
    n00 = np.zeros(len(sub), dtype=np.int64)

    for s0 in range(0, len(sub), B):
        s1 = min(s0 + B, len(sub))
        chunk = sub.iloc[s0:s1]
        dna_list, lr_list, at_list, p_sl, q_sl = [], [], [], [], []
        for row in chunk.itertuples(index=False):
            ws, we = int(row.win_start), int(row.win_end)
            smf_lo = ws + DNA_FLANK
            seq = str(fasta[row.chrom][ws:we])
            dna_list.append(dna_str_to_tensor(seq))
            lr_list.append(lr_store.slice_window(row.chrom, ws, MODEL_INPUT_LEN, reverse_complement=False))
            sb = np.frombuffer(seq[DNA_FLANK : DNA_FLANK + SMF_WIDTH].encode(), dtype=np.uint8)
            at_list.append((sb == ord("A")) | (sb == ord("T")))
            p_sl.append((int(row.p) - CORE_HW - smf_lo, int(row.p) + CORE_HW - smf_lo))
            q_sl.append((int(row.q) - CORE_HW - smf_lo, int(row.q) + CORE_HW - smf_lo))
        gen = torch.Generator(device="cuda").manual_seed(90000 + s0)
        out = model.sample(
            torch.stack(dna_list, dim=0),
            reads_per_region=R,
            sample_steps=128,
            generator=gen,
            compute_dtype=torch.bfloat16,
            condition=None,
            efficiency=0.0,
            long_range_dna=torch.stack(lr_list, dim=0),
        ).cpu().numpy()
        for j in range(s1 - s0):
            acc = np.where(out[j] == -1, -1, 1 - out[j])
            at = at_list[j]
            p0, p1 = p_sl[j]
            q0, q1 = q_sl[j]
            vp = (acc[:, p0:p1] != -1) & at[None, p0:p1]
            vq = (acc[:, q0:q1] != -1) & at[None, q0:q1]
            npc, nqc = vp.sum(1), vq.sum(1)
            ok = (npc >= 10) & (nqc >= 10)
            if ok.sum() < 20:
                continue
            yp = ((acc[:, p0:p1] == 1) & vp).sum(1)[ok] / npc[ok]
            yq = ((acc[:, q0:q1] == 1) & vq).sum(1)[ok] / nqc[ok]
            if yp.std() > 1e-9 and yq.std() > 1e-9:
                r128[s0 + j] = float(np.corrcoef(yp, yq)[0, 1])
            op, oq = yp > OPEN_THR_B0, yq > OPEN_THR_B0
            n11[s0 + j] = int((op & oq).sum())
            n10[s0 + j] = int((op & (~oq)).sum())
            n01[s0 + j] = int(((~op) & oq).sum())
            n00[s0 + j] = int(((~op) & (~oq)).sum())

    sub["samp_r_128steps"] = r128
    sub["n11_128"], sub["n10_128"], sub["n01_128"], sub["n00_128"] = n11, n10, n01, n00
    sub.to_csv(OUT_DIR / "test1_steps128_2to7kb.tsv", sep="\t", index=False)

    s_same = sub[sub["jaccard"] >= 0.50]
    s_disj = sub[sub["jaccard"] == 0]
    s_j70 = sub[sub["jaccard"] >= 0.70]
    def or_of(g, a, b, c, d):
        return (g[a].sum() * g[d].sum()) / max(g[b].sum() * g[c].sum(), 1)

    for lbl, col, or_cols in [
        ("REAL (r_b3_pool)", "r_b3_pool", ("n11", "n10", "n01", "n00")),
        ("32 steps  (R=128)", "samp_r_uncond", ("samp_n11_uncond", "samp_n10_uncond", "samp_n01_uncond", "samp_n00_uncond")),
        ("128 steps (R=64) ", "samp_r_128steps", ("n11_128", "n10_128", "n01_128", "n00_128")),
    ]:
        vs = s_same[col].dropna()
        vd = s_disj[col].dropna()
        vj = s_j70[col].dropna()
        gap = vs.mean() - vd.mean()
        pv = stats.ttest_ind(vs, vd, equal_var=False).pvalue
        sp_all = stats.spearmanr(sub[col], sub["r_b3_pool"], nan_policy="omit").statistic
        print(
            f"  {lbl}: Same(J>=.5)={vs.mean():+.4f} (OR={or_of(s_same, *or_cols):.2f}) | "
            f"Disj(J=0)={vd.mean():+.4f} (OR={or_of(s_disj, *or_cols):.2f}) | "
            f"Gap={gap:+.4f} (p={pv:.2e}) | J>=.70={vj.mean():+.4f} | Sp(real)={sp_all:+.4f}"
        )
    print(f"  [Test 1 done in {time.time()-t0:.1f}s]", flush=True)


@torch.no_grad()
def test2_lineage_1500(model, fasta: Fasta, lr_store: LongRangeDNAStore) -> None:
    print("\n================ TEST 2: EXP 4 (8 kb, ep 24) ON 1,500 LINEAGE-SPECIFIC VAL PEAKS ================", flush=True)
    t0 = time.time()
    sub = pd.read_csv(LIN_TSV, sep="\t")
    cluster_names = [f.name.replace("_peaks_bpnet.narrowPeak", "") for f in sorted(PEAKS_DIR.glob("Ci_*_peaks_bpnet.narrowPeak"))]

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
    for col in ("d_pi", "d_pb0"):
        y = lin_all[col].to_numpy()
        lin_all[f"{col}_ctrl"] = y - X_la @ np.linalg.lstsq(X_la, y, rcond=None)[0]

    # Sample 9,216 bp centered on each peak; score central 1,024 bp window & 300 bp core!
    c_mid = SMF_WIDTH // 2  # 4096
    win_lo, win_hi = c_mid - 512, c_mid + 512
    core_lo, core_hi = c_mid - 150, c_mid + 151

    B = 32
    a_closed_ref = float(special.logit(0.0911))
    mname = "Exp4_8kb_ep24"
    res = {}
    for key, cond, w, R in [("f_w1", 0, 1.0, 64), ("p_w1", 1, 1.0, 64), ("f_w3", 0, 3.0, 32), ("p_w3", 1, 3.0, 32)]:
        t_k = time.time()
        win_means = np.zeros(len(sub), dtype=np.float64)
        core_means = np.zeros(len(sub), dtype=np.float64)
        pi_vals = np.zeros(len(sub), dtype=np.float64)
        for s0 in range(0, len(sub), B):
            s1 = min(s0 + B, len(sub))
            chunk = sub.iloc[s0:s1]
            dna_list, lr_list, at_list = [], [], []
            for r in chunk.itertuples(index=False):
                mid = int(r.centre)
                ws = mid - MODEL_INPUT_LEN // 2
                seq = str(fasta[r.chrom][ws : ws + MODEL_INPUT_LEN])
                dna_list.append(dna_str_to_tensor(seq))
                lr_list.append(lr_store.slice_window(r.chrom, ws, MODEL_INPUT_LEN, reverse_complement=False))
                sb = np.frombuffer(seq[DNA_FLANK : DNA_FLANK + SMF_WIDTH].encode(), dtype=np.uint8)
                at_list.append((sb == ord("A")) | (sb == ord("T")))
            gen = torch.Generator(device="cuda").manual_seed(2000 + s0)
            out = model.sample(
                torch.stack(dna_list, dim=0),
                reads_per_region=R,
                sample_steps=32,
                generator=gen,
                compute_dtype=torch.bfloat16,
                condition=cond,
                guidance_scale=w,
                efficiency=0.0,
                long_range_dna=torch.stack(lr_list, dim=0),
            ).cpu().numpy()
            acc = np.where(out == -1, -1, 1 - out)
            at_b = np.stack(at_list, axis=0)[:, None, :]
            vw = (acc[:, :, win_lo:win_hi] != -1) & at_b[:, :, win_lo:win_hi]
            vc = (acc[:, :, core_lo:core_hi] != -1) & at_b[:, :, core_lo:core_hi]
            win_means[s0:s1] = ((acc[:, :, win_lo:win_hi] == 1) & vw).sum((1, 2)) / np.maximum(vw.sum((1, 2)), 1)
            core_means[s0:s1] = ((acc[:, :, core_lo:core_hi] == 1) & vc).sum((1, 2)) / np.maximum(vc.sum((1, 2)), 1)
            if key in ("f_w1", "p_w1"):
                for j in range(s1 - s0):
                    k_m = ((acc[j, :, core_lo:core_hi] == 1) & vc[j]).sum(axis=1).astype(np.float64)
                    n_m = vc[j].sum(axis=1).astype(np.float64)
                    pi_vals[s0 + j] = fit_two_component_pi_const_b(k_m, n_m, a_closed_ref, 0.0)
        res[key] = (win_means, core_means, pi_vals)
        print(f"  {key:5s} (R={R:2d}): mean_win={win_means.mean():.4f}, mean_core={core_means.mean():.4f} ({time.time()-t_k:.1f}s)", flush=True)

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

    sub.to_csv(OUT_DIR / "lineage_specific_1500_eval_exp01234.tsv", sep="\t", index=False)

    def cl_vec(df_s: pd.DataFrame, col: str) -> np.ndarray:
        X = bitmask_to_matrix(df_s["bitmask"].to_numpy())
        return np.array([df_s[col].to_numpy()[X[:, k] > 0.5].mean() for k in range(28)])

    real_all_dpi = cl_vec(lin_all, "d_pi_ctrl")
    real_all_dpb = cl_vec(lin_all, "d_pb0_ctrl")
    real_sub_dpi = cl_vec(sub, "d_pi_ctrl")

    X_sub = bitmask_to_matrix(sub["bitmask"].to_numpy())
    X_sub_i = np.column_stack([np.ones(len(sub)), X_sub])
    def nnls_shares(y):
        w, _ = optimize.nnls(X_sub_i, y)
        return aggregate_lineages(w[1:] / max(w[1:].sum(), 1e-12), cluster_names)

    r0_c, r1_c = nnls_shares(sub["pb0_0"].to_numpy()), nnls_shares(sub["pb0_1"].to_numpy())
    dl_real_c = np.array([r1_c[g] - r0_c[g] for g in LINEAGE_ORDER])
    l_ravg = np.array([0.5 * (r0_c[g] + r1_c[g]) for g in LINEAGE_ORDER])

    for mn in ("Exp2_1Mb_bm", "Exp3_1Mb_bm_n2", "Exp4_8kb_ep24"):
        avg_fc = 0.5 * (sub[f"{mn}_fc_w=1.0"] + sub[f"{mn}_pc_w=1.0"])
        avg_fp = 0.5 * (sub[f"{mn}_fp_w=1.0"] + sub[f"{mn}_pp_w=1.0"])
        pr_c = stats.pearsonr(avg_fc, sub["base_pb0"]).statistic
        r2_c = 1.0 - np.var(sub["base_pb0"] - avg_fc) / np.var(sub["base_pb0"])
        pr_p = stats.pearsonr(avg_fp, sub["base_pi"]).statistic
        r2_p = 1.0 - np.var(sub["base_pi"] - avg_fp) / np.var(sub["base_pi"])
        print(f"\n=== {mn} (1,500 lineage peaks) ===")
        print(f"  Between-region: core vs p_b0 Pr={pr_c:.4f}, R2={r2_c:.4f} | pi vs pi_mix Pr={pr_p:.4f}, R2={r2_p:.4f}")
        for tag in ("w=1.0", "CFG w=3.0"):
            p0, p1 = nnls_shares(sub[f"{mn}_fc_{tag}"].to_numpy()), nnls_shares(sub[f"{mn}_pc_{tag}"].to_numpy())
            dl = np.array([p1[g] - p0[g] for g in LINEAGE_ORDER])
            l_pavg = np.array([0.5 * (p0[g] + p1[g]) for g in LINEAGE_ORDER])
            r_dl, p_dl = stats.pearsonr(dl, dl_real_c)
            sl = float(np.dot(dl_real_c, dl) / np.dot(dl_real_c, dl_real_c))
            dc = sub[f"{mn}_dc_{tag}"].to_numpy()
            dex = sub[f"{mn}_dex_{tag}"].to_numpy()
            r_el, p_el = stats.pearsonr(dc, sub["d_pb0_ctrl"])
            r_open = stats.pearsonr(dc, sub["base_pb0"]).statistic
            c_dc = cl_vec(sub, f"{mn}_dc_{tag}")
            c_dex = cl_vec(sub, f"{mn}_dex_{tag}")
            print(
                f"  {tag:9s} [RAW]: mean={dc.mean():+.4f}, r(open)={r_open:+.3f} | elem d_pb0 r={r_el:+.4f} (p={p_el:.1e}) "
                f"| 28-cl dc sub={stats.pearsonr(c_dc, real_sub_dpi).statistic:+.3f}, ALL d_pi={stats.pearsonr(c_dc, real_all_dpi).statistic:+.3f}, "
                f"dex ALL d_pi={stats.pearsonr(c_dex, real_all_dpi).statistic:+.3f} | 9-lin NNLS avg={stats.pearsonr(l_pavg, l_ravg).statistic:+.3f}, "
                f"delta r={r_dl:+.3f} (p={p_dl:.1e}, slope={sl:.3f})"
            )
    print(f"  [Test 2 done in {time.time()-t0:.1f}s]", flush=True)


@torch.no_grad()
def test3_kept_n10_800(model, fasta: Fasta, lr_store: LongRangeDNAStore) -> None:
    print("\n================ TEST 3: EXP 4 (8 kb, ep 24) ON STRATIFIED 800 kept_n10 REGIONS ================", flush=True)
    t0 = time.time()
    b2 = pd.read_csv(BENCH2_TSV, sep="\t")
    b3 = pd.read_csv(BENCH3_TSV, sep="\t")
    rng = np.random.default_rng(123)
    must = b2["in_dom"] | (b2["q_win_match"] < 0.10) | (b2["q_core_match"] < 0.10) | (b2["q_win_ols"] < 0.10) | (b2["q_core_ols"] < 0.10)
    must_idx = np.flatnonzero(must.to_numpy())
    rest_idx = np.flatnonzero(~must.to_numpy())
    pick = np.sort(np.concatenate([must_idx, rng.choice(rest_idx, max(0, 800 - len(must_idx)), replace=False)]))
    sub = b2.iloc[pick].reset_index(drop=True)
    sub2 = b2.iloc[pick].reset_index(drop=True)
    sub3 = b3.iloc[pick].reset_index(drop=True)
    print(f"Selected {len(sub)} kept_n10 regions (in_dom={sub['in_dom'].sum()}, non-dom={(~sub['in_dom']).sum()})", flush=True)

    c_mid = SMF_WIDTH // 2
    win_lo, win_hi = c_mid - 512, c_mid + 512
    core_lo, core_hi = c_mid - 150, c_mid + 151
    B = 32
    R = 32
    res = {}
    for key, cond, w in [("f_w1", 0, 1.0), ("p_w1", 1, 1.0), ("f_w3", 0, 3.0), ("p_w3", 1, 3.0)]:
        win_means = np.zeros(len(sub), dtype=np.float64)
        core_means = np.zeros(len(sub), dtype=np.float64)
        for s0 in range(0, len(sub), B):
            s1 = min(s0 + B, len(sub))
            chunk = sub.iloc[s0:s1]
            dna_list, lr_list, at_list = [], [], []
            for r in chunk.itertuples(index=False):
                mid = (int(r.start) + int(r.end)) // 2
                ws = mid - MODEL_INPUT_LEN // 2
                seq = str(fasta[r.chrom][ws : ws + MODEL_INPUT_LEN])
                dna_list.append(dna_str_to_tensor(seq))
                lr_list.append(lr_store.slice_window(r.chrom, ws, MODEL_INPUT_LEN, reverse_complement=False))
                sb = np.frombuffer(seq[DNA_FLANK : DNA_FLANK + SMF_WIDTH].encode(), dtype=np.uint8)
                at_list.append((sb == ord("A")) | (sb == ord("T")))
            gen = torch.Generator(device="cuda").manual_seed(3000 + s0)
            out = model.sample(
                torch.stack(dna_list, dim=0),
                reads_per_region=R,
                sample_steps=32,
                generator=gen,
                compute_dtype=torch.bfloat16,
                condition=cond,
                guidance_scale=w,
                efficiency=0.0,
                long_range_dna=torch.stack(lr_list, dim=0),
            ).cpu().numpy()
            acc = np.where(out == -1, -1, 1 - out)
            at_b = np.stack(at_list, axis=0)[:, None, :]
            vw = (acc[:, :, win_lo:win_hi] != -1) & at_b[:, :, win_lo:win_hi]
            vc = (acc[:, :, core_lo:core_hi] != -1) & at_b[:, :, core_lo:core_hi]
            win_means[s0:s1] = ((acc[:, :, win_lo:win_hi] == 1) & vw).sum((1, 2)) / np.maximum(vw.sum((1, 2)), 1)
            core_means[s0:s1] = ((acc[:, :, core_lo:core_hi] == 1) & vc).sum((1, 2)) / np.maximum(vc.sum((1, 2)), 1)
        res[key] = (win_means, core_means)

    sub4 = sub.copy()
    for tag, fk, pk in [("w=1.0", "f_w1", "p_w1"), ("CFG w=3.0", "f_w3", "p_w3")]:
        fw, fc = res[fk]
        pw, pc = res[pk]
        sub4[f"pred_dw_{tag}"] = pw - fw
        sub4[f"pred_dc_{tag}"] = pc - fc
        sub4[f"pred_dex_{tag}"] = (pc - pw) - (fc - fw)
    sub4.to_csv(OUT_DIR / "kept_n10_800_exp4_ep24.tsv", sep="\t", index=False)

    for lbl, df in [("Exp 2 (1kb, n10)    ", sub2), ("Exp 3 (1kb, n2_bg25)", sub3), ("Exp 4 (8kb, ep 24)  ", sub4)]:
        print(f"\n=== {lbl} (same 800 kept_n10 regions) ===")
        dom = df[df.in_dom]
        nd = df[~df.in_dom & df.d_core_match.notna() & df.d_win_match.notna()].copy()
        nd["obs_ex"] = (nd.mean_core1 - nd.mean_win1) - (nd.mean_core0 - nd.mean_win0)
        nd["bc"] = 0.5 * (nd.mean_core0 + nd.mean_core1)
        nd["bw"] = 0.5 * (nd.mean_win0 + nd.mean_win1)
        nd["be"] = nd.bc - nd.bw
        X = np.column_stack([np.ones(len(nd)), nd.bc, nd.bw, nd.be, nd.gc, nd.bc**2, nd.bw**2, nd.be**2])
        def resid(y):
            return y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
        for tag in ("w=1.0", "CFG w=3.0"):
            rp_c, pp_c = stats.pearsonr(resid(nd[f"pred_dc_{tag}"].values), resid(nd["d_core_match"].values))
            rp_w, pp_w = stats.pearsonr(resid(nd[f"pred_dw_{tag}"].values), resid(nd["d_win_match"].values))
            rp_e, pp_e = stats.pearsonr(resid(nd[f"pred_dex_{tag}"].values), resid(nd["obs_ex"].values))
            r_raw_c = stats.pearsonr(nd[f"pred_dc_{tag}"].values, nd["d_core_match"].values).statistic
            print(
                f"  {tag:9s} | dom={dom[f'pred_dc_{tag}'].mean():+.4f} vs nd={nd[f'pred_dc_{tag}'].mean():+.4f} "
                f"(d={(dom[f'pred_dc_{tag}'].mean()-nd[f'pred_dc_{tag}'].mean()):+.4f}) "
                f"| nd raw r(core)={r_raw_c:+.4f} | partial nd: r(core)={rp_c:+.4f} (p={pp_c:.1e}), r(win)={rp_w:+.4f}, r(ex)={rp_e:+.4f}"
            )
    print(f"  [Test 3 done in {time.time()-t0:.1f}s]", flush=True)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    model = load_model_for_inference(CKPT_EP24, "cuda")
    fasta = Fasta(FASTA_PATH, as_raw=True, sequence_always_upper=True)
    lr_store = LongRangeDNAStore(LR_DIR, rc_mode="strand")
    test1_sample_steps_128(model, fasta, lr_store)
    test2_lineage_1500(model, fasta, lr_store)
    test3_kept_n10_800(model, fasta, lr_store)


if __name__ == "__main__":
    main()
