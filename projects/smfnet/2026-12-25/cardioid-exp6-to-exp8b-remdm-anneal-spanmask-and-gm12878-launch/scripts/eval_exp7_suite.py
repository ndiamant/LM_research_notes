"""Evaluate Exp 7 (from-scratch 8 kb, 25 ep, 50% multi-CRE pair_active, min_molecule_rate=0.02):
  1. Print Exp 7 25-epoch CSV training/validation curve.
  2. R=512 sampled reads (shared seed) on 338 2-7 kb Same vs Disjoint val pairs.
  3. 1,500 clean lineage-specific val peaks (w=1.0 R=64 & CFG w=3.0 R=32).
  4. Full 6-model Train (chr12+18) & Val (chr8+20) comparison:
     Exp 4 ep24 | Exp 5 ctrl | Exp 5 pairs | Exp 6 ep24 | Exp 6b pairs50 | Exp 7 ep14 & ep24!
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
from eval_exp5_confirm import sample_pairs_r512
from summarize_exp5 import matched_ols_beta_j, paired_boot_diff

EXP7_DIR = Path("/scratch/users/diamant/smf_models/cardioid_002_cond_fiberseq_figwig_8kb_alphagenome_1mb_bm_minrate02_pairs50_j1536_unet_attn_muon_ema_k9_dilated_scratch_floor85_25ep")
CKPT_EXP7 = str(EXP7_DIR / "periodic/epoch24.ckpt")
OUT = Path("/scratch/users/diamant/smfnet_condition/exp7_8kb_pairs50_scratch")
EXP6_OUT = Path("/scratch/users/diamant/smfnet_condition/exp6_8kb_pairs_scratch")
EXP5_OUT = Path("/scratch/users/diamant/smfnet_condition/exp5_pairs_ft")
VAL_BASE_LL = Path("/scratch/users/diamant/smfnet_condition/cre_pairs_val_8kb/scores_exp4_ep24_likelihood.tsv")
VAL_BASE_SP = Path("/scratch/users/diamant/smfnet_condition/cre_pairs_val_8kb/scores_exp4_ep24_sampled.tsv")
R512_IN = EXP6_OUT / "confirm_r512_val_338_with_exp6b.tsv"
LIN_IN = EXP6_OUT / "lineage_specific_1500_eval_exp0123456b.tsv"

FASTA_PATH = "/scratch/groups/btrippe/ndiamant/reference/hg38.fa"
LR_DIR = "/scratch/users/diamant/alphagenome_1mb_hg38_bf16"
SMF_WIDTH = 8192
DNA_FLANK = 512
MODEL_INPUT_LEN = SMF_WIDTH + 2 * DNA_FLANK


def print_exp7_curve() -> None:
    print("================ EXP 7 (pairs50 from scratch, 25 ep) CURVE ================", flush=True)
    df = pd.read_csv(EXP7_DIR / "csv/metrics.csv")
    val = df[df["val/loss"].notna()][["epoch", "step", "val/loss", "val/loss_cre", "val/loss_bg", "val/loss_uncond"]].copy()
    tr = df[df["train/loss_epoch"].notna()][["epoch", "train/loss_epoch"]].drop_duplicates("epoch")
    m = val.merge(tr, on="epoch", how="left")
    m["cond_gain_mn"] = (m["val/loss_uncond"] - m["val/loss"]) * 1e3
    sel = m[m["epoch"].isin([0, 4, 9, 14, 19, 24])]
    print(sel.to_string(index=False), flush=True)
    best = m.loc[m["val/loss"].idxmin()]
    print(f"Best val/loss: epoch {int(best['epoch'])} = {best['val/loss']:.6f} (cre={best['val/loss_cre']:.6f})", flush=True)


@torch.no_grad()
def run_gpu_checks() -> None:
    model = load_model_for_inference(CKPT_EXP7, "cuda")
    fasta = Fasta(FASTA_PATH, as_raw=True, sequence_always_upper=True)
    lr_store = LongRangeDNAStore(LR_DIR, rc_mode="strand")

    print("\n================ R=512 ON 338 2-7 kb SAME vs DISJOINT VAL PAIRS ================", flush=True)
    t0 = time.time()
    r512_src = R512_IN if R512_IN.exists() else (EXP6_OUT / "confirm_r512_val_338_with_exp6.tsv")
    sub = pd.read_csv(r512_src, sep="\t")
    r7, n11, n10, n01, n00 = sample_pairs_r512(model, sub, fasta, lr_store, R=512)
    sub["exp7_r512"] = r7
    sub["exp7_n11_512"], sub["exp7_n10_512"], sub["exp7_n01_512"], sub["exp7_n00_512"] = n11, n10, n01, n00
    sub.to_csv(OUT / "confirm_r512_val_338_with_exp7.tsv", sep="\t", index=False)
    print(f"  Exp 7 R=512 done ({time.time()-t0:.1f}s)", flush=True)

    s_same = sub[sub["jaccard"] >= 0.50]
    s_disj = sub[sub["jaccard"] == 0]
    def or_of(g, a, b, c, d):
        return (g[a].sum() * g[d].sum()) / max(g[b].sum() * g[c].sum(), 1)

    rows_check = [
        ("REAL (r_b3_pool)     ", "r_b3_pool", ("n11", "n10", "n01", "n00")),
        ("Exp5_ctrl_ep3  R=512 ", "ctrl_r512", ("ctrl_n11_512", "ctrl_n10_512", "ctrl_n01_512", "ctrl_n00_512")),
        ("Exp5_pairs_ep3 R=512 ", "pairs_r512", ("pairs_n11_512", "pairs_n10_512", "pairs_n01_512", "pairs_n00_512")),
        ("Exp6_ep24      R=512 ", "exp6_r512", ("exp6_n11_512", "exp6_n10_512", "exp6_n01_512", "exp6_n00_512")),
    ]
    if "exp6b_r512" in sub.columns:
        rows_check.append(("Exp6b_pairs50  R=512 ", "exp6b_r512", ("exp6b_n11_512", "exp6b_n10_512", "exp6b_n01_512", "exp6b_n00_512")))
    rows_check.append(("Exp7_pairs50   R=512 ", "exp7_r512", ("exp7_n11_512", "exp7_n10_512", "exp7_n01_512", "exp7_n00_512")))

    for lbl, col, or_cols in rows_check:
        vs = s_same[col].dropna()
        vd = s_disj[col].dropna()
        gap = vs.mean() - vd.mean()
        pv = stats.ttest_ind(vs, vd, equal_var=False).pvalue
        sp = stats.spearmanr(sub[col], sub["r_b3_pool"], nan_policy="omit").statistic
        print(
            f"  {lbl}: Same={vs.mean():+.4f} (OR={or_of(s_same, *or_cols):.2f}) | "
            f"Disj={vd.mean():+.4f} (OR={or_of(s_disj, *or_cols):.2f}) | "
            f"Gap={gap:+.4f} (p={pv:.2e}) | Sp(real)={sp:+.4f}",
            flush=True,
        )

    is_s = (sub["jaccard"] >= 0.50).to_numpy()
    for ref_lbl, ref_col in [("Exp5_ctrl", "ctrl_r512"), ("Exp5_pairs", "pairs_r512"), ("Exp6_ep24", "exp6_r512")]:
        ok = sub.dropna(subset=[ref_col, "exp7_r512"])
        obs, lo, hi = paired_boot_diff(
            ok["exp7_r512"].to_numpy(), ok[ref_col].to_numpy(), (ok["jaccard"] >= 0.50).to_numpy(),
            lambda x, s: x[s].mean() - x[~s].mean(),
        )
        print(f"  Paired boot R=512 Gap (Exp7 - {ref_lbl:10s}): {obs:+.4f} [95% {lo:+.4f}, {hi:+.4f}]", flush=True)

    print("\n================ EXP 7 ON 1,500 LINEAGE-SPECIFIC VAL PEAKS ================", flush=True)
    t1 = time.time()
    lin_src = LIN_IN if LIN_IN.exists() else (EXP6_OUT / "lineage_specific_1500_eval_exp0123456.tsv")
    lin = pd.read_csv(lin_src, sep="\t").copy()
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
    mname = "Exp7_pairs50_ep24"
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

    new_cols = {}
    for tag, fk, pk in [("w=1.0", "f_w1", "p_w1"), ("CFG w=3.0", "f_w3", "p_w3")]:
        fw, fc, fp = res[fk]
        pw, pc, pp = res[pk]
        new_cols[f"{mname}_fc_{tag}"] = fc
        new_cols[f"{mname}_pc_{tag}"] = pc
        new_cols[f"{mname}_dc_{tag}"] = pc - fc
        new_cols[f"{mname}_dex_{tag}"] = (pc - pw) - (fc - fw)
        if tag == "w=1.0":
            new_cols[f"{mname}_fp_{tag}"] = fp
            new_cols[f"{mname}_pp_{tag}"] = pp
            new_cols[f"{mname}_dpi_{tag}"] = pp - fp
    lin = pd.concat([lin, pd.DataFrame(new_cols, index=lin.index)], axis=1)
    lin.to_csv(OUT / "lineage_specific_1500_eval_exp01234567.tsv", sep="\t", index=False)

    def cl_vec(df_s: pd.DataFrame, col: str) -> np.ndarray:
        X = bitmask_to_matrix(df_s["bitmask"].to_numpy())
        return np.array([df_s[col].to_numpy()[X[:, k] > 0.5].mean() for k in range(28)])

    real_all_dpi = cl_vec(lin_all, "d_pi_ctrl")
    real_sub_dpi = cl_vec(lin, "d_pi_ctrl")
    X_sub = bitmask_to_matrix(lin["bitmask"].to_numpy())
    X_sub_i = np.column_stack([np.ones(len(lin)), X_sub])
    def nnls_shares(y):
        w, _ = optimize.nnls(X_sub_i, y)
        return aggregate_lineages(w[1:] / max(w[1:].sum(), 1e-12), cluster_names)

    r0_c, r1_c = nnls_shares(lin["pb0_0"].to_numpy()), nnls_shares(lin["pb0_1"].to_numpy())
    dl_real_c = np.array([r1_c[g] - r0_c[g] for g in LINEAGE_ORDER])
    l_ravg = np.array([0.5 * (r0_c[g] + r1_c[g]) for g in LINEAGE_ORDER])

    mnames = [m for m in ("Exp4_8kb_ep24", "Exp5_pairs_ep3", "Exp6_8kb_ep24", "Exp6b_pairs50_ep3", "Exp7_pairs50_ep24") if f"{m}_fc_w=1.0" in lin.columns]
    for mn in mnames:
        avg_fc = 0.5 * (lin[f"{mn}_fc_w=1.0"] + lin[f"{mn}_pc_w=1.0"])
        avg_fp = 0.5 * (lin[f"{mn}_fp_w=1.0"] + lin[f"{mn}_pp_w=1.0"])
        pr_c = stats.pearsonr(avg_fc, lin["base_pb0"]).statistic
        r2_c = 1.0 - np.var(lin["base_pb0"] - avg_fc) / np.var(lin["base_pb0"])
        pr_p = stats.pearsonr(avg_fp, lin["base_pi"]).statistic
        r2_p = 1.0 - np.var(lin["base_pi"] - avg_fp) / np.var(lin["base_pi"])
        print(f"\n=== {mn} (1,500 lineage peaks) ===")
        print(f"  Between-region: core vs p_b0 Pr={pr_c:.4f}, R2={r2_c:.4f} | pi vs pi_mix Pr={pr_p:.4f}, R2={r2_p:.4f}")
        for tag in ("w=1.0", "CFG w=3.0"):
            p0, p1 = nnls_shares(lin[f"{mn}_fc_{tag}"].to_numpy()), nnls_shares(lin[f"{mn}_pc_{tag}"].to_numpy())
            dl = np.array([p1[g] - p0[g] for g in LINEAGE_ORDER])
            l_pavg = np.array([0.5 * (p0[g] + p1[g]) for g in LINEAGE_ORDER])
            r_dl, p_dl = stats.pearsonr(dl, dl_real_c)
            sl = float(np.dot(dl_real_c, dl) / np.dot(dl_real_c, dl_real_c))
            dc = lin[f"{mn}_dc_{tag}"].to_numpy()
            dex = lin[f"{mn}_dex_{tag}"].to_numpy()
            r_el, p_el = stats.pearsonr(dc, lin["d_pb0_ctrl"])
            c_dc = cl_vec(lin, f"{mn}_dc_{tag}")
            c_dex = cl_vec(lin, f"{mn}_dex_{tag}")
            print(
                f"  {tag:9s} [RAW]: mean={dc.mean():+.4f} | elem d_pb0 r={r_el:+.4f} (p={p_el:.1e}) "
                f"| 28-cl dc sub={stats.pearsonr(c_dc, real_sub_dpi).statistic:+.3f}, ALL={stats.pearsonr(c_dc, real_all_dpi).statistic:+.3f}, "
                f"dex ALL={stats.pearsonr(c_dex, real_all_dpi).statistic:+.3f} | 9-lin NNLS avg={stats.pearsonr(l_pavg, l_ravg).statistic:+.3f}, "
                f"delta r={r_dl:+.3f} (p={p_dl:.1e}, slope={sl:.3f})"
            )
    print(f"  [1,500 lineage peaks done in {time.time()-t1:.1f}s]", flush=True)


def print_pair_comparisons() -> None:
    for split_lbl, models in [
        (
            "HELD-OUT VAL (chr8 + chr20, 1-7 kb)",
            [
                ("Exp4_ep24", VAL_BASE_LL, VAL_BASE_SP),
                ("Exp5_ctrl_ep3", EXP5_OUT / "scores_val_exp5_ctrl_ep3_likelihood.tsv", EXP5_OUT / "scores_val_exp5_ctrl_ep3_sampled.tsv"),
                ("Exp5_pairs_ep3", EXP5_OUT / "scores_val_exp5_pairs_ep3_likelihood.tsv", EXP5_OUT / "scores_val_exp5_pairs_ep3_sampled.tsv"),
                ("Exp6_ep24", EXP6_OUT / "scores_val_exp6_ep24_likelihood.tsv", EXP6_OUT / "scores_val_exp6_ep24_sampled.tsv"),
                ("Exp6b_pairs50", EXP6_OUT / "scores_val_exp6b_pairs50_ep3_likelihood.tsv", EXP6_OUT / "scores_val_exp6b_pairs50_ep3_sampled.tsv"),
                ("Exp7_ep14", None, OUT / "scores_val_exp7_ep14_sampled.tsv"),
                ("Exp7_ep24", OUT / "scores_val_exp7_ep24_likelihood.tsv", OUT / "scores_val_exp7_ep24_sampled.tsv"),
            ],
        ),
        (
            "TRAINING CHROMS (chr12 + chr18, 1-7 kb)",
            [
                ("Exp4_ep24", EXP5_OUT / "scores_tr1218_exp4_ep24_likelihood.tsv", EXP5_OUT / "scores_tr1218_exp4_ep24_sampled.tsv"),
                ("Exp5_ctrl_ep3", EXP5_OUT / "scores_tr1218_exp5_ctrl_ep3_likelihood.tsv", EXP5_OUT / "scores_tr1218_exp5_ctrl_ep3_sampled.tsv"),
                ("Exp5_pairs_ep3", EXP5_OUT / "scores_tr1218_exp5_pairs_ep3_likelihood.tsv", EXP5_OUT / "scores_tr1218_exp5_pairs_ep3_sampled.tsv"),
                ("Exp6_ep24", EXP6_OUT / "scores_tr1218_exp6_ep24_likelihood.tsv", EXP6_OUT / "scores_tr1218_exp6_ep24_sampled.tsv"),
                ("Exp6b_pairs50", EXP6_OUT / "scores_tr1218_exp6b_pairs50_ep3_likelihood.tsv", EXP6_OUT / "scores_tr1218_exp6b_pairs50_ep3_sampled.tsv"),
                ("Exp7_ep24", OUT / "scores_tr1218_exp7_ep24_likelihood.tsv", OUT / "scores_tr1218_exp7_ep24_sampled.tsv"),
            ],
        ),
    ]:
        print(f"\n==================== {split_lbl} ====================", flush=True)
        loaded = {}
        for name, ll_p, sp_p in models:
            if not sp_p.exists():
                continue
            sp = pd.read_csv(sp_p, sep="\t")
            ll = pd.read_csv(ll_p, sep="\t") if (ll_p is not None and ll_p.exists()) else None
            loaded[name] = (ll, sp)
            ok = sp.dropna(subset=["samp_r_uncond", "r_b3_pool"])
            ok27 = ok[ok["distance"].between(2000, 7000)]
            sp_lin27 = ok27[ok27["ptype"] == "lin_lin"]
            s27 = sp_lin27[sp_lin27["jaccard"] >= 0.5]
            d27 = sp_lin27[sp_lin27["jaccard"] == 0]
            bj_s, _, pv_s = matched_ols_beta_j(sp_lin27, "samp_r_uncond")
            ll_str = ""
            if ll is not None:
                lok = ll.dropna(subset=["ll_delta_nats", "r_b3_pool"])
                lok27 = lok[lok["distance"].between(2000, 7000)]
                ll_lin27 = lok27[lok27["ptype"] == "lin_lin"]
                bj_l, _, pv_l = matched_ols_beta_j(ll_lin27, "ll_delta_nats", scale=1e3)
                ll_str = (
                    f" | LL all={stats.spearmanr(lok.ll_delta_nats, lok.r_b3_pool).statistic:+.4f}, "
                    f"2-7kb={stats.spearmanr(lok27.ll_delta_nats, lok27.r_b3_pool).statistic:+.4f}, "
                    f"lin27={stats.spearmanr(ll_lin27.ll_delta_nats, ll_lin27.r_b3_pool).statistic:+.4f}, "
                    f"LL_beta_J={bj_l:+.4f}(p={pv_l:.1e})"
                )
            print(
                f"  {name:14s}: All Sp={stats.spearmanr(ok.samp_r_uncond, ok.r_b3_pool).statistic:+.4f} "
                f"(cal={ok.samp_r_uncond.mean()/ok.r_b3_pool.mean():.3f}x){ll_str} | "
                f"2-7kb lin Same={s27.samp_r_uncond.mean():+.4f} Disj={d27.samp_r_uncond.mean():+.4f} "
                f"Gap={(s27.samp_r_uncond.mean()-d27.samp_r_uncond.mean()):+.4f} beta_J={bj_s:+.4f}(p={pv_s:.1e})",
                flush=True,
            )

        if "Exp7_ep24" in loaded and loaded["Exp7_ep24"][0] is not None:
            ll7 = loaded["Exp7_ep24"][0]
            for ref_name in ("Exp6_ep24", "Exp5_pairs_ep3", "Exp4_ep24"):
                if ref_name not in loaded or loaded[ref_name][0] is None:
                    continue
                ll_r = loaded[ref_name][0]
                ml = ll7[["pair_id", "ptype", "distance", "r_b3_pool", "ll_delta_nats"]].merge(
                    ll_r[["pair_id", "ll_delta_nats"]], on="pair_id", suffixes=("_7", "_r")
                ).dropna()
                sub = ml[(ml["ptype"] == "lin_lin") & (ml["distance"].between(2000, 7000))]
                d, lo, hi = paired_boot_diff(sub["ll_delta_nats_7"].to_numpy(), sub["ll_delta_nats_r"].to_numpy(), sub["r_b3_pool"].to_numpy(), lambda x, y: stats.spearmanr(x, y).statistic)
                sub_all = ml[ml["distance"].between(2000, 7000)]
                da, loa, hia = paired_boot_diff(sub_all["ll_delta_nats_7"].to_numpy(), sub_all["ll_delta_nats_r"].to_numpy(), sub_all["r_b3_pool"].to_numpy(), lambda x, y: stats.spearmanr(x, y).statistic)
                print(f"  Boot Exp7 - {ref_name:14s}: LL 2-7kb all={da:+.4f}[{loa:+.4f},{hia:+.4f}] | LL lin27={d:+.4f}[{lo:+.4f},{hi:+.4f}]", flush=True)


def main() -> None:
    print_exp7_curve()
    run_gpu_checks()
    print_pair_comparisons()


if __name__ == "__main__":
    main()
