"""Shared complete evaluator for Exp 8a (LR-annealing cooldown) and Exp 8b (LR-annealing + span masking):
  1. Print CSV training/validation curve vs Exp 7 ep24 baseline (0.149015 / 0.190579).
  2. R=512 on 338 2-7 kb val pairs: par 32 (r=0), ReMDM-48 (r=0.4), and optionally All\\B->B (32+16).
  3. 1,500 clean lineage-specific val peaks (w=1.0 R=64 & CFG w=3.0 R=32).
  4. Full Val (chr8+chr20) & Train (chr12+chr18) comparison vs Exp 6b & Exp 7!
"""

from __future__ import annotations

import argparse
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

sys.path.insert(0, "/scratch/users/diamant/smfnet_condition/exp7_8kb_pairs50_scratch")
from eval_decoding_ablation import eval_mode_r512, report_arm

sys.path.insert(0, "/scratch/users/diamant/smfnet_condition/exp8_anneal_span")
from eval_remdm_sweep_exp7 import eval_remdm_config

OUT_DIR = Path("/scratch/users/diamant/smfnet_condition/exp8_anneal_span")
EXP6_OUT = Path("/scratch/users/diamant/smfnet_condition/exp6_8kb_pairs_scratch")
EXP7_OUT = Path("/scratch/users/diamant/smfnet_condition/exp7_8kb_pairs50_scratch")
R512_BASE = EXP7_OUT / "decoding_ablation_r512_val338.tsv"
LIN_BASE = EXP6_OUT / "lineage_specific_1500_eval_exp0123456b.tsv"

FASTA_PATH = "/scratch/groups/btrippe/ndiamant/reference/hg38.fa"
LR_DIR = "/scratch/users/diamant/alphagenome_1mb_hg38_bf16"
SMF_WIDTH = 8192
DNA_FLANK = 512
MODEL_INPUT_LEN = SMF_WIDTH + 2 * DNA_FLANK


def print_curve(run_dir: Path, tag: str) -> None:
    print(f"\n================ {tag} TRAINING CURVE ================", flush=True)
    df = pd.read_csv(run_dir / "csv/metrics.csv")
    val = df[df["val/loss"].notna()][["epoch", "step", "val/loss", "val/loss_cre", "val/loss_bg", "val/loss_uncond"]].copy()
    tr = df[df["train/loss_epoch"].notna()][["epoch", "train/loss_epoch"]].drop_duplicates("epoch")
    m = val.merge(tr, on="epoch", how="left")
    m["cond_gain_mn"] = (m["val/loss_uncond"] - m["val/loss"]) * 1e3
    print(m.to_string(index=False), flush=True)
    print("  (Exp 7 ep24 baseline: val/loss=0.149015, val/loss_cre=0.190579, cond_gain=+0.036 mnats)", flush=True)
    print("  (Exp 6b ep3 baseline: val/loss=0.148937, val/loss_cre=0.190494, cond_gain=+0.041 mnats)", flush=True)


@torch.no_grad()
def eval_r512_and_peaks(ckpt: str, tag: str, prefix: str, include_all_minus_b: bool) -> None:
    model = load_model_for_inference(ckpt, "cuda")
    fasta = Fasta(FASTA_PATH, as_raw=True, sequence_always_upper=True)
    lr_store = LongRangeDNAStore(LR_DIR, rc_mode="strand")

    print(f"\n================ {tag}: R=512 ON 338 2-7 kb VAL PAIRS ================", flush=True)
    sub = pd.read_csv(R512_BASE, sep="\t").copy()
    report_arm(sub, "REAL (r_b3_pool)", "r_b3_pool", ("n11", "n10", "n01", "n00"))
    report_arm(sub, "Exp6b par 32", "exp6b_r512", ("exp6b_n11_512", "exp6b_n10_512", "exp6b_n01_512", "exp6b_n00_512"))
    report_arm(sub, "Exp7  par 32", "exp7_r512", ("exp7_n11_512", "exp7_n10_512", "exp7_n01_512", "exp7_n00_512"))
    report_arm(sub, "Exp7  ReMDM-48 r=0.4", "exp7_remask48_r512", ("exp7_remask48_n11", "exp7_remask48_n10", "exp7_remask48_n01", "exp7_remask48_n00"))

    r512_out = OUT_DIR / f"r512_val338_{prefix}.tsv"
    if r512_out.exists():
        sub = pd.read_csv(r512_out, sep="\t").copy()
        print(f"  [Loaded existing {r512_out.name}]", flush=True)
        report_arm(sub, f"{tag} par 32", f"{prefix}_par32_r512", (f"{prefix}_par32_n11", f"{prefix}_par32_n10", f"{prefix}_par32_n01", f"{prefix}_par32_n00"), ref_col="exp7_r512")
        report_arm(sub, f"{tag} ReMDM-48 r=0.4", f"{prefix}_remask48_r512", (f"{prefix}_remask48_n11", f"{prefix}_remask48_n10", f"{prefix}_remask48_n01", f"{prefix}_remask48_n00"), ref_col="exp7_remask48_r512", mp=sub[f"{prefix}_remask48_mp"].to_numpy(), mq=sub[f"{prefix}_remask48_mq"].to_numpy())
    else:
        # Standard par 32
        t0 = time.time()
        r_p, p11, p10, p01, p00 = sample_pairs_r512(model, sub, fasta, lr_store, R=512)
        add = {
            f"{prefix}_par32_r512": r_p,
            f"{prefix}_par32_n11": p11,
            f"{prefix}_par32_n10": p10,
            f"{prefix}_par32_n01": p01,
            f"{prefix}_par32_n00": p00,
        }
        sub = pd.concat([sub, pd.DataFrame(add)], axis=1)
        print(f"  [{tag} par 32 done in {time.time()-t0:.1f}s]", flush=True)
        report_arm(sub, f"{tag} par 32", f"{prefix}_par32_r512", (f"{prefix}_par32_n11", f"{prefix}_par32_n10", f"{prefix}_par32_n01", f"{prefix}_par32_n00"), ref_col="exp7_r512")

        # ReMDM-48 r=0.4
        r_m, m11, m10, m01, m00, mp, mq, dt = eval_mode_r512(model, sub, fasta, lr_store, mode="remask48", R=512)
        add = {
            f"{prefix}_remask48_r512": r_m,
            f"{prefix}_remask48_n11": m11,
            f"{prefix}_remask48_n10": m10,
            f"{prefix}_remask48_n01": m01,
            f"{prefix}_remask48_n00": m00,
            f"{prefix}_remask48_mp": mp,
            f"{prefix}_remask48_mq": mq,
        }
        sub = pd.concat([sub, pd.DataFrame(add)], axis=1)
        print(f"  [{tag} ReMDM-48 done in {dt:.1f}s]", flush=True)
        report_arm(sub, f"{tag} ReMDM-48 r=0.4", f"{prefix}_remask48_r512", (f"{prefix}_remask48_n11", f"{prefix}_remask48_n10", f"{prefix}_remask48_n01", f"{prefix}_remask48_n00"), ref_col="exp7_remask48_r512", mp=mp, mq=mq)

        if include_all_minus_b:
            r_a, a11, a10, a01, a00, ap, aq, dt = eval_mode_r512(model, sub, fasta, lr_store, mode="all_minus_b", R=512)
            add = {
                f"{prefix}_all_minus_b_r512": r_a,
                f"{prefix}_all_minus_b_n11": a11,
                f"{prefix}_all_minus_b_n10": a10,
                f"{prefix}_all_minus_b_n01": a01,
                f"{prefix}_all_minus_b_n00": a00,
                f"{prefix}_all_minus_b_mp": ap,
                f"{prefix}_all_minus_b_mq": aq,
            }
            sub = pd.concat([sub, pd.DataFrame(add)], axis=1)
            print(f"  [{tag} All\\B->B done in {dt:.1f}s]", flush=True)
            report_arm(sub, f"{tag} All\\B->B 32+16", f"{prefix}_all_minus_b_r512", (f"{prefix}_all_minus_b_n11", f"{prefix}_all_minus_b_n10", f"{prefix}_all_minus_b_n01", f"{prefix}_all_minus_b_n00"), ref_col=f"{prefix}_par32_r512", mp=ap, mq=aq)

        sub.to_csv(r512_out, sep="\t", index=False)

    # Also score ReMDM-64 (r=0.6) if not yet present
    if f"{prefix}_remask64_r512" not in sub.columns:
        r64, k11, k10, k01, k00, p64, q64, dt = eval_remdm_config(model, sub, fasta, lr_store, steps=64, remask=0.6, R=512)
        add = {
            f"{prefix}_remask64_r512": r64,
            f"{prefix}_remask64_n11": k11,
            f"{prefix}_remask64_n10": k10,
            f"{prefix}_remask64_n01": k01,
            f"{prefix}_remask64_n00": k00,
            f"{prefix}_remask64_mp": p64,
            f"{prefix}_remask64_mq": q64,
        }
        sub = pd.concat([sub, pd.DataFrame(add)], axis=1)
        sub.to_csv(r512_out, sep="\t", index=False)
        print(f"  [{tag} ReMDM-64 r=0.6 done in {dt:.1f}s]", flush=True)
    report_arm(
        sub,
        f"{tag} ReMDM-64 r=0.6",
        f"{prefix}_remask64_r512",
        (f"{prefix}_remask64_n11", f"{prefix}_remask64_n10", f"{prefix}_remask64_n01", f"{prefix}_remask64_n00"),
        ref_col="exp7_r512",
        mp=sub[f"{prefix}_remask64_mp"].to_numpy(),
        mq=sub[f"{prefix}_remask64_mq"].to_numpy(),
    )

    # 1,500 lineage-specific val peaks
    print(f"\n================ {tag} ON 1,500 LINEAGE-SPECIFIC VAL PEAKS ================", flush=True)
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
    print(f"=== {tag} (1,500 lineage peaks) ===", flush=True)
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


def print_pair_summary(tag: str, val_prefix: Path, tr_prefix: Path) -> None:
    for split_lbl, rows in [
        (
            "HELD-OUT VAL (chr8 + chr20, 1-7 kb)",
            [
                ("Exp6b_pairs50", EXP6_OUT / "scores_val_exp6b_pairs50_ep3_likelihood.tsv", EXP6_OUT / "scores_val_exp6b_pairs50_ep3_sampled.tsv"),
                ("Exp7_ep24", EXP7_OUT / "scores_val_exp7_ep24_likelihood.tsv", EXP7_OUT / "scores_val_exp7_ep24_sampled.tsv"),
                (tag, Path(f"{val_prefix}_likelihood.tsv"), Path(f"{val_prefix}_sampled.tsv")),
            ],
        ),
        (
            "TRAINING CHROMS (chr12 + chr18, 1-7 kb)",
            [
                ("Exp6b_pairs50", EXP6_OUT / "scores_tr1218_exp6b_pairs50_ep3_likelihood.tsv", EXP6_OUT / "scores_tr1218_exp6b_pairs50_ep3_sampled.tsv"),
                ("Exp7_ep24", EXP7_OUT / "scores_tr1218_exp7_ep24_likelihood.tsv", EXP7_OUT / "scores_tr1218_exp7_ep24_sampled.tsv"),
                (tag, Path(f"{tr_prefix}_likelihood.tsv"), Path(f"{tr_prefix}_sampled.tsv")),
            ],
        ),
    ]:
        print(f"\n==================== {split_lbl} ====================", flush=True)
        loaded = {}
        for name, ll_p, sp_p in rows:
            sp = pd.read_csv(sp_p, sep="\t")
            ll = pd.read_csv(ll_p, sep="\t")
            loaded[name] = (ll, sp)
            ok = sp.dropna(subset=["samp_r_uncond", "r_b3_pool"])
            ok27 = ok[ok["distance"].between(2000, 7000)]
            sp_lin27 = ok27[ok27["ptype"] == "lin_lin"]
            s27 = sp_lin27[sp_lin27["jaccard"] >= 0.5]
            d27 = sp_lin27[sp_lin27["jaccard"] == 0]
            bj_s, _, pv_s = matched_ols_beta_j(sp_lin27, "samp_r_uncond")

            lok = ll.dropna(subset=["ll_delta_nats", "r_b3_pool"])
            lok27 = lok[lok["distance"].between(2000, 7000)]
            ll_lin27 = lok27[lok27["ptype"] == "lin_lin"]
            bj_l, _, pv_l = matched_ols_beta_j(ll_lin27, "ll_delta_nats", scale=1e3)
            print(
                f"  {name:14s}: All Sp={stats.spearmanr(ok.samp_r_uncond, ok.r_b3_pool).statistic:+.4f} "
                f"(cal={ok.samp_r_uncond.mean()/ok.r_b3_pool.mean():.3f}x) | "
                f"LL all={stats.spearmanr(lok.ll_delta_nats, lok.r_b3_pool).statistic:+.4f}, "
                f"2-7kb={stats.spearmanr(lok27.ll_delta_nats, lok27.r_b3_pool).statistic:+.4f}, "
                f"lin27={stats.spearmanr(ll_lin27.ll_delta_nats, ll_lin27.r_b3_pool).statistic:+.4f}, "
                f"LL_beta_J={bj_l:+.4f}(p={pv_l:.1e}) | "
                f"2-7kb lin Same={s27.samp_r_uncond.mean():+.4f} Disj={d27.samp_r_uncond.mean():+.4f} "
                f"Gap={(s27.samp_r_uncond.mean()-d27.samp_r_uncond.mean()):+.4f} beta_J={bj_s:+.4f}(p={pv_s:.1e})",
                flush=True,
            )

        ll_new = loaded[tag][0]
        for ref in ("Exp7_ep24", "Exp6b_pairs50"):
            ll_r = loaded[ref][0]
            ml = ll_new[["pair_id", "ptype", "distance", "r_b3_pool", "ll_delta_nats"]].merge(
                ll_r[["pair_id", "ll_delta_nats"]], on="pair_id", suffixes=("_n", "_r")
            ).dropna()
            sub = ml[(ml["ptype"] == "lin_lin") & (ml["distance"].between(2000, 7000))]
            d, lo, hi = paired_boot_diff(sub["ll_delta_nats_n"].to_numpy(), sub["ll_delta_nats_r"].to_numpy(), sub["r_b3_pool"].to_numpy(), lambda x, y: stats.spearmanr(x, y).statistic)
            sub_all = ml[ml["distance"].between(2000, 7000)]
            da, loa, hia = paired_boot_diff(sub_all["ll_delta_nats_n"].to_numpy(), sub_all["ll_delta_nats_r"].to_numpy(), sub_all["r_b3_pool"].to_numpy(), lambda x, y: stats.spearmanr(x, y).statistic)
            print(f"  Boot {tag} - {ref:13s}: LL 2-7kb all={da:+.4f}[{loa:+.4f},{hia:+.4f}] | LL lin27={d:+.4f}[{lo:+.4f},{hi:+.4f}]", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--ckpt", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--prefix", required=True)
    ap.add_argument("--val-prefix", required=True)
    ap.add_argument("--tr-prefix", required=True)
    ap.add_argument("--all-minus-b", action="store_true")
    args = ap.parse_args()

    print_curve(Path(args.run_dir), args.tag)
    eval_r512_and_peaks(args.ckpt, args.tag, args.prefix, args.all_minus_b)
    print_pair_summary(args.tag, Path(args.val_prefix), Path(args.tr_prefix))


if __name__ == "__main__":
    main()
