"""Evaluate Cardioid Exp 9 (from-scratch self-conditioning Stage 1 ep24 & Stage 2 ep3)
on the 338 2-7 kb val pairs (R=512) and 1,500 lineage-specific val peaks."""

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

sys.path.insert(0, "/scratch/users/diamant/smfnet_condition/exp8_anneal_span")
from eval_exp8c_selfcond import DNA_FLANK, FASTA_PATH, LIN_BASE, LR_DIR, MODEL_INPUT_LEN, SMF_WIDTH, sample_native_r512

sys.path.insert(0, "/scratch/users/diamant/smfnet_condition/exp7_8kb_pairs50_scratch")
from eval_decoding_ablation import report_arm

WORK = Path("/scratch/users/diamant/smfnet_condition/exp9_8kb_selfcond_scratch")
M = Path("/scratch/users/diamant/smf_models")
R1 = M / "cardioid_002_cond_8kb_exp9_selfcond_scratch_floor85_25ep"
R2 = M / "cardioid_002_cond_8kb_exp9_selfcond_scratch_wsd_spanmask"
R512_BASE = Path("/scratch/users/diamant/smfnet_condition/exp8_anneal_span/r512_val338_exp8c.tsv")
R512_OUT = WORK / "r512_val338_exp9.tsv"


def print_curves() -> None:
    for lbl, rdir in [("Exp9 Stage 1 (25 ep floor85 + SC)", R1), ("Exp9 Stage 2 (WSD + spanmask + SC)", R2)]:
        p = rdir / "csv/metrics.csv"
        if not p.exists():
            continue
        df = pd.read_csv(p)
        cols = [c for c in ("epoch", "step", "val/loss", "val/loss_self_cond", "val/loss_cre", "val/loss_cre_self_cond", "val/loss_uncond") if c in df.columns]
        v = df[df["val/loss"].notna()][cols].copy()
        if "val/loss_self_cond" in v.columns:
            v["sc_gain_mn"] = (v["val/loss"] - v["val/loss_self_cond"]) * 1e3
        if "val/loss_cre_self_cond" in v.columns:
            v["cre_sc_mn"] = (v["val/loss_cre"] - v["val/loss_cre_self_cond"]) * 1e3
        print(f"\n=== {lbl} ===", flush=True)
        print(v.to_string(index=False), flush=True)


@torch.no_grad()
def eval_1500_peaks(model, label: str, fasta: Fasta, lr_store: LongRangeDNAStore) -> None:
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
    B = 32
    a_closed_ref = float(special.logit(0.0911))
    res = {}
    for key, cond, w, R in [("f_w1", 0, 1.0, 64), ("p_w1", 1, 1.0, 64), ("f_w3", 0, 3.0, 32), ("p_w3", 1, 3.0, 32)]:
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
    avg_fc, avg_fp = 0.5 * (fc1 + pc1), 0.5 * (fp1 + pp1)
    pr_c = stats.pearsonr(avg_fc, lin["base_pb0"]).statistic
    r2_c = 1.0 - np.var(lin["base_pb0"] - avg_fc) / np.var(lin["base_pb0"])
    pr_p = stats.pearsonr(avg_fp, lin["base_pi"]).statistic
    r2_p = 1.0 - np.var(lin["base_pi"] - avg_fp) / np.var(lin["base_pi"])
    print(f"\n=== {label} (1,500 lineage peaks, {time.time()-t1:.1f}s) ===", flush=True)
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


@torch.no_grad()
def main() -> None:
    print_curves()
    fasta = Fasta(FASTA_PATH, as_raw=True, sequence_always_upper=True)
    lr_store = LongRangeDNAStore(LR_DIR, rc_mode="strand")
    sub = pd.read_csv(R512_OUT if R512_OUT.exists() else R512_BASE, sep="\t").copy()

    print("\n================ Exp9 (From-Scratch Self-Cond): R=512 ON 338 2-7 kb VAL PAIRS ================", flush=True)
    report_arm(sub, "REAL (r_b3_pool)", "r_b3_pool", ("n11", "n10", "n01", "n00"))
    report_arm(sub, "Exp8c ReMDM-64 r=0.6", "exp8c_remask64_r512", ("exp8c_remask64_n11", "exp8c_remask64_n10", "exp8c_remask64_n01", "exp8c_remask64_n00"))

    for stage_tag, ckpt_path, arms in [
        ("s1", R1 / "periodic/epoch24.ckpt", [
            ("par32", "Exp9 S1 par 32", 32, 0.0, "exp8c_par32_r512"),
            ("r025_128", "Exp9 S1 ReMDM-128 r=0.25", 128, 0.25, "exp8c_r025_128_r512"),
            ("remask64", "Exp9 S1 ReMDM-64 r=0.6", 64, 0.6, "exp8c_remask64_r512"),
        ]),
        ("s2", R2 / "periodic/epoch3.ckpt", [
            ("par32", "Exp9 S2 par 32", 32, 0.0, "exp8c_par32_r512"),
            ("remask48", "Exp9 S2 ReMDM-48 r=0.4", 48, 0.4, "exp8c_remask48_r512"),
            ("remask64", "Exp9 S2 ReMDM-64 r=0.6", 64, 0.6, "exp8c_remask64_r512"),
            ("r015_128", "Exp9 S2 ReMDM-128 r=0.15", 128, 0.15, "exp8c_r015_128_r512"),
            ("r025_128", "Exp9 S2 ReMDM-128 r=0.25", 128, 0.25, "exp8c_r025_128_r512"),
        ]),
    ]:
        if not ckpt_path.exists():
            continue
        model = load_model_for_inference(str(ckpt_path), "cuda")
        for key, lbl, steps, remask, ref in arms:
            col = f"exp9_{stage_tag}_{key}_r512"
            if col not in sub.columns:
                r, n11, n10, n01, n00, mp, mq, dt = sample_native_r512(model, sub, fasta, lr_store, steps=steps, remask=remask, R=512)
                add = {
                    f"exp9_{stage_tag}_{key}_r512": r,
                    f"exp9_{stage_tag}_{key}_n11": n11,
                    f"exp9_{stage_tag}_{key}_n10": n10,
                    f"exp9_{stage_tag}_{key}_n01": n01,
                    f"exp9_{stage_tag}_{key}_n00": n00,
                    f"exp9_{stage_tag}_{key}_mp": mp,
                    f"exp9_{stage_tag}_{key}_mq": mq,
                }
                sub = pd.concat([sub, pd.DataFrame(add)], axis=1)
                sub.to_csv(R512_OUT, sep="\t", index=False)
                print(f"  [{lbl} done in {dt:.1f}s]", flush=True)
            report_arm(
                sub, lbl, col,
                (f"exp9_{stage_tag}_{key}_n11", f"exp9_{stage_tag}_{key}_n10", f"exp9_{stage_tag}_{key}_n01", f"exp9_{stage_tag}_{key}_n00"),
                ref_col=ref if ref in sub.columns else None,
                mp=sub[f"exp9_{stage_tag}_{key}_mp"].to_numpy(),
                mq=sub[f"exp9_{stage_tag}_{key}_mq"].to_numpy(),
            )
        eval_1500_peaks(model, f"Exp9_{stage_tag}", fasta, lr_store)
        del model
        torch.cuda.empty_cache()


if __name__ == "__main__":
    main()
