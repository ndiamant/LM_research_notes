"""Evaluate Exp 8c (WSD LR annealing + 50% span masking + self-conditioning off Exp 7 ep24):
  1. Print CSV training/validation curve (including val/loss vs val/loss_self_cond & val/loss_cre_self_cond!).
  2. R=512 on 338 2-7 kb val pairs using native model.sample (which propagates self_cond cleanly):
       - par 32 (r=0.0)
       - ReMDM-48 (r=0.4)
       - ReMDM-64 (r=0.6)
       - par 32 with self_cond disabled (inference ablation!)
  3. 1,500 clean lineage-specific val peaks (w=1.0 R=64 & CFG w=3.0 R=32).
  4. Full Val (chr8+chr20) & Train (chr12+chr18) comparison vs Exp 7, Exp 8a, Exp 8b!
"""

from __future__ import annotations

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

sys.path.insert(0, "/scratch/users/diamant/smfnet_condition/exp5_pairs_ft")
from summarize_exp5 import matched_ols_beta_j, paired_boot_diff

sys.path.insert(0, "/scratch/users/diamant/smfnet_condition/exp7_8kb_pairs50_scratch")
from eval_decoding_ablation import report_arm

OUT_DIR = Path("/scratch/users/diamant/smfnet_condition/exp8_anneal_span")
EXP6_OUT = Path("/scratch/users/diamant/smfnet_condition/exp6_8kb_pairs_scratch")
EXP7_OUT = Path("/scratch/users/diamant/smfnet_condition/exp7_8kb_pairs50_scratch")
RUN_DIR = Path("/scratch/users/diamant/smf_models/cardioid_002_cond_8kb_exp8c_anneal_spanmask_selfcond")
CKPT = str(RUN_DIR / "periodic/epoch3.ckpt")
R512_BASE = OUT_DIR / "r512_val338_exp8b.tsv"
LIN_BASE = EXP6_OUT / "lineage_specific_1500_eval_exp0123456b.tsv"

FASTA_PATH = "/scratch/groups/btrippe/ndiamant/reference/hg38.fa"
LR_DIR = "/scratch/users/diamant/alphagenome_1mb_hg38_bf16"
SMF_WIDTH = 8192
DNA_FLANK = 512
MODEL_INPUT_LEN = SMF_WIDTH + 2 * DNA_FLANK
CORE_HW = 150
OPEN_THR_B0 = 0.35


@torch.no_grad()
def sample_native_r512(model, sub: pd.DataFrame, fasta: Fasta, lr_store: LongRangeDNAStore, steps: int, remask: float, R: int = 512):
    t0 = time.time()
    B = 4  # L40S 48 GB friendly (4 x 128 = 512 reads per forward pass)
    n = len(sub)
    r_arr = np.full(n, np.nan, dtype=np.float64)
    n11 = np.zeros(n, dtype=np.int64)
    n10 = np.zeros(n, dtype=np.int64)
    n01 = np.zeros(n, dtype=np.int64)
    n00 = np.zeros(n, dtype=np.int64)
    mp_arr = np.full(n, np.nan, dtype=np.float64)
    mq_arr = np.full(n, np.nan, dtype=np.float64)

    for s0 in range(0, n, B):
        s1 = min(s0 + B, n)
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

        dna_b = torch.stack(dna_list, dim=0)
        lr_b = torch.stack(lr_list, dim=0)
        parts = []
        for c in range(R // 128):
            gen = torch.Generator(device="cuda").manual_seed(77000 + s0 * 10 + c)
            out_c = model.sample(
                dna_b,
                reads_per_region=128,
                sample_steps=steps,
                remask=remask,
                generator=gen,
                compute_dtype=torch.bfloat16,
                condition=None,
                efficiency=0.0,
                long_range_dna=lr_b,
            ).cpu().numpy()
            parts.append(out_c)
        out = np.concatenate(parts, axis=1)

        for j in range(s1 - s0):
            acc = np.where(out[j] == -1, -1, 1 - out[j])
            at = at_list[j]
            p0, p1 = p_sl[j]
            q0, q1 = q_sl[j]
            vp = (acc[:, p0:p1] != -1) & at[None, p0:p1]
            vq = (acc[:, q0:q1] != -1) & at[None, q0:q1]
            npc, nqc = vp.sum(1), vq.sum(1)
            ok = (npc >= 10) & (nqc >= 10)
            if ok.sum() < 40:
                continue
            yp = ((acc[:, p0:p1] == 1) & vp).sum(1)[ok] / npc[ok]
            yq = ((acc[:, q0:q1] == 1) & vq).sum(1)[ok] / nqc[ok]
            mp_arr[s0 + j] = float(yp.mean())
            mq_arr[s0 + j] = float(yq.mean())
            if yp.std() > 1e-9 and yq.std() > 1e-9:
                r_arr[s0 + j] = float(np.corrcoef(yp, yq)[0, 1])
            op, oq = yp > OPEN_THR_B0, yq > OPEN_THR_B0
            n11[s0 + j] = int((op & oq).sum())
            n10[s0 + j] = int((op & (~oq)).sum())
            n01[s0 + j] = int(((~op) & oq).sum())
            n00[s0 + j] = int(((~op) & (~oq)).sum())

    return r_arr, n11, n10, n01, n00, mp_arr, mq_arr, time.time() - t0


def print_curve() -> None:
    print("\n================ Exp8c_selfcond TRAINING CURVE ================", flush=True)
    df = pd.read_csv(RUN_DIR / "csv/metrics.csv")
    cols = [c for c in ("epoch", "step", "val/loss", "val/loss_self_cond", "val/loss_cre", "val/loss_cre_self_cond", "val/loss_uncond") if c in df.columns]
    val = df[df["val/loss"].notna()][cols].copy()
    tr = df[df["train/loss_epoch"].notna()][["epoch", "train/loss_epoch"]].drop_duplicates("epoch")
    m = val.merge(tr, on="epoch", how="left")
    if "val/loss_self_cond" in m.columns:
        m["sc_gain_mn"] = (m["val/loss"] - m["val/loss_self_cond"]) * 1e3
    if "val/loss_cre_self_cond" in m.columns:
        m["cre_sc_gain_mn"] = (m["val/loss_cre"] - m["val/loss_cre_self_cond"]) * 1e3
    print(m.to_string(index=False), flush=True)
    print("  (Exp 8b baseline: val/loss=0.148596, val/loss_cre=0.189990)", flush=True)


@torch.no_grad()
def main() -> None:
    print_curve()
    model = load_model_for_inference(CKPT, "cuda")
    fasta = Fasta(FASTA_PATH, as_raw=True, sequence_always_upper=True)
    lr_store = LongRangeDNAStore(LR_DIR, rc_mode="strand")

    print("\n================ Exp8c_selfcond: R=512 ON 338 2-7 kb VAL PAIRS ================", flush=True)
    sub = pd.read_csv(R512_BASE, sep="\t").copy()
    report_arm(sub, "REAL (r_b3_pool)", "r_b3_pool", ("n11", "n10", "n01", "n00"))
    report_arm(sub, "Exp8b par 32", "exp8b_par32_r512", ("exp8b_par32_n11", "exp8b_par32_n10", "exp8b_par32_n01", "exp8b_par32_n00"))
    report_arm(sub, "Exp8b ReMDM-48 r=0.4", "exp8b_remask48_r512", ("exp8b_remask48_n11", "exp8b_remask48_n10", "exp8b_remask48_n01", "exp8b_remask48_n00"))
    report_arm(sub, "Exp8b ReMDM-64 r=0.6", "exp8b_remask64_r512", ("exp8b_remask64_n11", "exp8b_remask64_n10", "exp8b_remask64_n01", "exp8b_remask64_n00"))

    for key, lbl, steps, remask, ref in [
        ("par32", "Exp8c par 32", 32, 0.0, "exp8b_par32_r512"),
        ("remask48", "Exp8c ReMDM-48 r=0.4", 48, 0.4, "exp8b_remask48_r512"),
        ("remask64", "Exp8c ReMDM-64 r=0.6", 64, 0.6, "exp8b_remask64_r512"),
    ]:
        r, n11, n10, n01, n00, mp, mq, dt = sample_native_r512(model, sub, fasta, lr_store, steps=steps, remask=remask, R=512)
        add = {
            f"exp8c_{key}_r512": r,
            f"exp8c_{key}_n11": n11,
            f"exp8c_{key}_n10": n10,
            f"exp8c_{key}_n01": n01,
            f"exp8c_{key}_n00": n00,
            f"exp8c_{key}_mp": mp,
            f"exp8c_{key}_mq": mq,
        }
        sub = pd.concat([sub, pd.DataFrame(add)], axis=1)
        sub.to_csv(OUT_DIR / "r512_val338_exp8c.tsv", sep="\t", index=False)
        print(f"  [{lbl} done in {dt:.1f}s]", flush=True)
        report_arm(sub, lbl, f"exp8c_{key}_r512", (f"exp8c_{key}_n11", f"exp8c_{key}_n10", f"exp8c_{key}_n01", f"exp8c_{key}_n00"), ref_col=ref, mp=mp, mq=mq)

    # 1,500 lineage-specific val peaks
    print("\n================ Exp8c_selfcond ON 1,500 LINEAGE-SPECIFIC VAL PEAKS ================", flush=True)
    t1 = time.time()
    lin = pd.read_csv(LIN_BASE, sep="\t").copy()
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

    c_mid = SMF_WIDTH // 2
    win_lo, win_hi = c_mid - 512, c_mid + 512
    core_lo, core_hi = c_mid - 150, c_mid + 151
    B = 16
    a_closed_ref = float(special.logit(0.0911))
    res = {}
    for key, cond, w, R in [("f_w1", 0, 1.0, 64), ("p_w1", 1, 1.0, 64), ("f_w3", 0, 3.0, 32), ("p_w3", 1, 3.0, 32)]:
        tk = time.time()
        win_means = np.zeros(len(lin), dtype=np.float64)
        core_means = np.zeros(len(lin), dtype=np.float64)
        pi_vals = np.zeros(len(lin), dtype=np.float64)
        for s0 in range(0, len(lin), B):
            s1 = min(s0 + B, len(lin))
            chunk = lin.iloc[s0:s1]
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
        print(f"  {key:5s} (R={R:2d}): mean_win={win_means.mean():.4f}, mean_core={core_means.mean():.4f} ({time.time()-tk:.1f}s)", flush=True)

    def cl_vec(df_s: pd.DataFrame, col: str) -> np.ndarray:
        X = bitmask_to_matrix(df_s["bitmask"].to_numpy())
        return np.array([df_s[col].to_numpy()[X[:, k] > 0.5].mean() for k in range(28)])

    real_all_dpi = cl_vec(lin_all, "d_pi_ctrl")
    real_sub_dpi = cl_vec(lin, "d_pi_ctrl")
    X_sub = bitmask_to_matrix(lin["bitmask"].to_numpy())
    X_sub_i = np.column_stack([np.ones(len(lin)), X_sub])

    def nnls_shares(y: np.ndarray) -> dict[str, float]:
        w, _ = optimize.nnls(X_sub_i, y)
        return aggregate_lineages(w[1:] / max(w[1:].sum(), 1e-12), cluster_names)

    r0_c, r1_c = nnls_shares(lin["pb0_0"].to_numpy()), nnls_shares(lin["pb0_1"].to_numpy())
    dl_real_c = np.array([r1_c[g] - r0_c[g] for g in LINEAGE_ORDER])
    l_ravg = np.array([0.5 * (r0_c[g] + r1_c[g]) for g in LINEAGE_ORDER])

    _, fc1, fp1 = res["f_w1"]
    _, pc1, pp1 = res["p_w1"]
    avg_fc = 0.5 * (fc1 + pc1)
    avg_fp = 0.5 * (fp1 + pp1)
    pr_c = stats.pearsonr(avg_fc, lin["base_pb0"]).statistic
    r2_c = 1.0 - np.var(lin["base_pb0"] - avg_fc) / np.var(lin["base_pb0"])
    pr_p = stats.pearsonr(avg_fp, lin["base_pi"]).statistic
    r2_p = 1.0 - np.var(lin["base_pi"] - avg_fp) / np.var(lin["base_pi"])
    print(f"=== Exp8c_selfcond (1,500 lineage peaks) ===", flush=True)
    print(f"  Between-region: core vs p_b0 Pr={pr_c:.4f}, R2={r2_c:.4f} | pi vs pi_mix Pr={pr_p:.4f}, R2={r2_p:.4f}", flush=True)
    for wtag, fk, pk in [("w=1.0", "f_w1", "p_w1"), ("CFG w=3.0", "f_w3", "p_w3")]:
        fw, fc, _ = res[fk]
        pw, pc, _ = res[pk]
        dc = pc - fc
        dex = (pc - pw) - (fc - fw)
        p0, p1 = nnls_shares(fc), nnls_shares(pc)
        dl = np.array([p1[g] - p0[g] for g in LINEAGE_ORDER])
        l_pavg = np.array([0.5 * (p0[g] + p1[g]) for g in LINEAGE_ORDER])
        r_dl, p_dl = stats.pearsonr(dl, dl_real_c)
        sl = float(np.dot(dl_real_c, dl) / np.dot(dl_real_c, dl_real_c))
        r_el, p_el = stats.pearsonr(dc, lin["d_pb0_ctrl"])
        c_dc = np.array([dc[X_sub[:, k] > 0.5].mean() for k in range(28)])
        c_dex = np.array([dex[X_sub[:, k] > 0.5].mean() for k in range(28)])
        print(
            f"  {wtag:9s} [RAW]: mean={dc.mean():+.4f} | elem d_pb0 r={r_el:+.4f} (p={p_el:.1e}) | "
            f"28-cl dc sub={stats.pearsonr(c_dc, real_sub_dpi).statistic:+.3f}, "
            f"ALL={stats.pearsonr(c_dc, real_all_dpi).statistic:+.3f}, "
            f"dex ALL={stats.pearsonr(c_dex, real_all_dpi).statistic:+.3f} | "
            f"9-lin NNLS avg={stats.pearsonr(l_pavg, l_ravg).statistic:+.3f}, "
            f"delta r={r_dl:+.3f} (p={p_dl:.1e}, slope={sl:.3f})",
            flush=True,
        )
    print(f"  [1,500 lineage peaks done in {time.time()-t1:.1f}s]", flush=True)


if __name__ == "__main__":
    main()
