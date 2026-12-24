"""Step 1 confirmation for Exp 5 (ep 3):
  Check A: R=512 sampled reads (32 steps, b_m=0, shared seed) for Exp5_pairs_ep3 vs Exp5_ctrl_ep3
           on the 338 2-7 kb held-out val lin_lin pairs (169 Same J>=0.5 + 169 Disj J=0).
           Cuts per-pair sampling SD in half (0.089 -> 0.044) to resolve the val gap cleanly.
  Check B: Exp5_pairs_ep3 on all 1,500 clean lineage-specific val peaks (2 <= n_sets <= 8, b_m=0,
           w=1.0 & CFG w=3.0, R=32) vs Exp 4 ep24 to confirm marginal R^2 and 9-lin NNLS shifts.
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

M = Path("/scratch/users/diamant/smf_models")
CKPT_PAIRS = str(M / "cardioid_002_cond_8kb_exp5_ft_pairs/periodic/epoch3.ckpt")
CKPT_CTRL = str(M / "cardioid_002_cond_8kb_exp5_ft_control/periodic/epoch3.ckpt")
FASTA_PATH = "/scratch/groups/btrippe/ndiamant/reference/hg38.fa"
LR_DIR = "/scratch/users/diamant/alphagenome_1mb_hg38_bf16"
TEST1_TSV = Path("/scratch/users/diamant/smfnet_condition/eval_exp4_8kb_v1/test1_steps128_2to7kb.tsv")
LIN_TSV = Path("/scratch/users/diamant/smfnet_condition/eval_exp4_8kb_v1/lineage_specific_1500_eval_exp01234.tsv")
OUT_DIR = Path("/scratch/users/diamant/smfnet_condition/exp5_pairs_ft")

SMF_WIDTH = 8192
DNA_FLANK = 512
MODEL_INPUT_LEN = SMF_WIDTH + 2 * DNA_FLANK
CORE_HW = 150
OPEN_THR_B0 = 0.35


@torch.no_grad()
def sample_pairs_r512(model, sub: pd.DataFrame, fasta: Fasta, lr_store: LongRangeDNAStore, R: int = 512) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    B = 8
    n = len(sub)
    r_arr = np.full(n, np.nan, dtype=np.float64)
    n11 = np.zeros(n, dtype=np.int64)
    n10 = np.zeros(n, dtype=np.int64)
    n01 = np.zeros(n, dtype=np.int64)
    n00 = np.zeros(n, dtype=np.int64)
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
        # Generate 512 reads in 2 chunks of 256 (or 4 chunks of 128) with deterministic shared seed!
        dna_b = torch.stack(dna_list, dim=0)
        lr_b = torch.stack(lr_list, dim=0)
        parts = []
        for c in range(R // 128):
            gen = torch.Generator(device="cuda").manual_seed(77000 + s0 * 10 + c)
            out_c = model.sample(
                dna_b,
                reads_per_region=128,
                sample_steps=32,
                generator=gen,
                compute_dtype=torch.bfloat16,
                condition=None,
                efficiency=0.0,
                long_range_dna=lr_b,
            ).cpu().numpy()
            parts.append(out_c)
        out = np.concatenate(parts, axis=1)  # (B, R, 8192)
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
            if yp.std() > 1e-9 and yq.std() > 1e-9:
                r_arr[s0 + j] = float(np.corrcoef(yp, yq)[0, 1])
            op, oq = yp > OPEN_THR_B0, yq > OPEN_THR_B0
            n11[s0 + j] = int((op & oq).sum())
            n10[s0 + j] = int((op & (~oq)).sum())
            n01[s0 + j] = int(((~op) & oq).sum())
            n00[s0 + j] = int(((~op) & (~oq)).sum())
    return r_arr, n11, n10, n01, n00


@torch.no_grad()
def check_a_r512(fasta: Fasta, lr_store: LongRangeDNAStore) -> None:
    print("================ CHECK A: R=512 ON 338 2-7 kb SAME vs DISJOINT VAL PAIRS ================", flush=True)
    sub = pd.read_csv(TEST1_TSV, sep="\t")
    t0 = time.time()
    m_ctrl = load_model_for_inference(CKPT_CTRL, "cuda")
    rc, c11, c10, c01, c00 = sample_pairs_r512(m_ctrl, sub, fasta, lr_store, R=512)
    del m_ctrl
    torch.cuda.empty_cache()
    print(f"  Control R=512 done ({time.time()-t0:.1f}s)", flush=True)

    t1 = time.time()
    m_pairs = load_model_for_inference(CKPT_PAIRS, "cuda")
    rp, p11, p10, p01, p00 = sample_pairs_r512(m_pairs, sub, fasta, lr_store, R=512)
    print(f"  Pairs R=512 done ({time.time()-t1:.1f}s)", flush=True)

    sub["ctrl_r512"] = rc
    sub["ctrl_n11_512"], sub["ctrl_n10_512"], sub["ctrl_n01_512"], sub["ctrl_n00_512"] = c11, c10, c01, c00
    sub["pairs_r512"] = rp
    sub["pairs_n11_512"], sub["pairs_n10_512"], sub["pairs_n01_512"], sub["pairs_n00_512"] = p11, p10, p01, p00
    sub.to_csv(OUT_DIR / "confirm_r512_val_338.tsv", sep="\t", index=False)

    s_same = sub[sub["jaccard"] >= 0.50]
    s_disj = sub[sub["jaccard"] == 0]
    def or_of(g, a, b, c, d):
        return (g[a].sum() * g[d].sum()) / max(g[b].sum() * g[c].sum(), 1)

    for lbl, col, or_cols in [
        ("REAL (r_b3_pool)   ", "r_b3_pool", ("n11", "n10", "n01", "n00")),
        ("Exp5_ctrl_ep3 R=512", "ctrl_r512", ("ctrl_n11_512", "ctrl_n10_512", "ctrl_n01_512", "ctrl_n00_512")),
        ("Exp5_pairs_ep3 R=512", "pairs_r512", ("pairs_n11_512", "pairs_n10_512", "pairs_n01_512", "pairs_n00_512")),
    ]:
        vs = s_same[col].dropna()
        vd = s_disj[col].dropna()
        gap = vs.mean() - vd.mean()
        pv = stats.ttest_ind(vs, vd, equal_var=False).pvalue
        sp = stats.spearmanr(sub[col], sub["r_b3_pool"], nan_policy="omit").statistic
        print(
            f"  {lbl}: Same={vs.mean():+.4f} (OR={or_of(s_same, *or_cols):.2f}) | "
            f"Disj={vd.mean():+.4f} (OR={or_of(s_disj, *or_cols):.2f}) | "
            f"Gap={gap:+.4f} (p={pv:.2e}) | Sp(real)={sp:+.4f}"
        )

    # Paired bootstrap pairs - ctrl at R=512
    ok = sub.dropna(subset=["ctrl_r512", "pairs_r512", "r_b3_pool"])
    is_s = (ok["jaccard"] >= 0.50).to_numpy()
    ap, ac, y = ok["pairs_r512"].to_numpy(), ok["ctrl_r512"].to_numpy(), ok["r_b3_pool"].to_numpy()
    rng = np.random.default_rng(0)
    dg = np.empty(1000)
    ds = np.empty(1000)
    for k in range(1000):
        ix = rng.integers(0, len(ok), len(ok))
        dg[k] = (ap[ix][is_s[ix]].mean() - ap[ix][~is_s[ix]].mean()) - (ac[ix][is_s[ix]].mean() - ac[ix][~is_s[ix]].mean())
        ds[k] = stats.spearmanr(ap[ix], y[ix]).statistic - stats.spearmanr(ac[ix], y[ix]).statistic
    obs_g = (ap[is_s].mean() - ap[~is_s].mean()) - (ac[is_s].mean() - ac[~is_s].mean())
    obs_s = stats.spearmanr(ap, y).statistic - stats.spearmanr(ac, y).statistic
    print(f"  Paired boot (pairs - ctrl, R=512): Gap diff={obs_g:+.4f} [95% {np.quantile(dg, 0.025):+.4f}, {np.quantile(dg, 0.975):+.4f}] | Sp diff={obs_s:+.4f} [95% {np.quantile(ds, 0.025):+.4f}, {np.quantile(ds, 0.975):+.4f}]", flush=True)

    # Now run Check B using m_pairs already on GPU!
    check_b_lineage_1500(m_pairs, fasta, lr_store)


@torch.no_grad()
def check_b_lineage_1500(model, fasta: Fasta, lr_store: LongRangeDNAStore) -> None:
    print("\n================ CHECK B: EXP 5 PAIRS (ep 3) ON 1,500 LINEAGE-SPECIFIC VAL PEAKS ================", flush=True)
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

    c_mid = SMF_WIDTH // 2
    win_lo, win_hi = c_mid - 512, c_mid + 512
    core_lo, core_hi = c_mid - 150, c_mid + 151
    B = 32
    a_closed_ref = float(special.logit(0.0911))
    mname = "Exp5_pairs_ep3"
    res = {}
    for key, cond, w, R in [("f_w1", 0, 1.0, 32), ("p_w1", 1, 1.0, 32), ("f_w3", 0, 3.0, 32), ("p_w3", 1, 3.0, 32)]:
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

    sub.to_csv(OUT_DIR / "lineage_specific_1500_eval_exp012345.tsv", sep="\t", index=False)

    def cl_vec(df_s: pd.DataFrame, col: str) -> np.ndarray:
        X = bitmask_to_matrix(df_s["bitmask"].to_numpy())
        return np.array([df_s[col].to_numpy()[X[:, k] > 0.5].mean() for k in range(28)])

    real_all_dpi = cl_vec(lin_all, "d_pi_ctrl")
    real_sub_dpi = cl_vec(sub, "d_pi_ctrl")
    X_sub = bitmask_to_matrix(sub["bitmask"].to_numpy())
    X_sub_i = np.column_stack([np.ones(len(sub)), X_sub])
    def nnls_shares(y):
        w, _ = optimize.nnls(X_sub_i, y)
        return aggregate_lineages(w[1:] / max(w[1:].sum(), 1e-12), cluster_names)

    r0_c, r1_c = nnls_shares(sub["pb0_0"].to_numpy()), nnls_shares(sub["pb0_1"].to_numpy())
    dl_real_c = np.array([r1_c[g] - r0_c[g] for g in LINEAGE_ORDER])
    l_ravg = np.array([0.5 * (r0_c[g] + r1_c[g]) for g in LINEAGE_ORDER])

    for mn in ("Exp4_8kb_ep24", "Exp5_pairs_ep3"):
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
            c_dc = cl_vec(sub, f"{mn}_dc_{tag}")
            c_dex = cl_vec(sub, f"{mn}_dex_{tag}")
            print(
                f"  {tag:9s} [RAW]: mean={dc.mean():+.4f} | elem d_pb0 r={r_el:+.4f} (p={p_el:.1e}) "
                f"| 28-cl dc sub={stats.pearsonr(c_dc, real_sub_dpi).statistic:+.3f}, ALL d_pi={stats.pearsonr(c_dc, real_all_dpi).statistic:+.3f}, "
                f"dex ALL={stats.pearsonr(c_dex, real_all_dpi).statistic:+.3f} | 9-lin NNLS avg={stats.pearsonr(l_pavg, l_ravg).statistic:+.3f}, "
                f"delta r={r_dl:+.3f} (p={p_dl:.1e}, slope={sl:.3f})"
            )
    print(f"  [Check B done in {time.time()-t0:.1f}s]", flush=True)


def main() -> None:
    fasta = Fasta(FASTA_PATH, as_raw=True, sequence_always_upper=True)
    lr_store = LongRangeDNAStore(LR_DIR, rc_mode="strand")
    check_a_r512(fasta, lr_store)


if __name__ == "__main__":
    main()
