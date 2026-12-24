"""Score an 8 kb conditional SMFNet checkpoint (e.g. Exp 4 epoch 24 vs epoch 39) on the
held-out chr8 + chr20 1-7 kb Cardioid CRE-pair validation benchmark (pairs_val_1to7kb.tsv).

Runs two complementary evaluations:
  Part 1 (Noise-masked likelihood partner-hiding on observed molecules):
    For each pair (p, q), computes mean loss increase on element q (±150 bp) when partner p's
    calls are fully masked vs kept at the training noise rate (symmetrized p<->q, K=4 noise
    draws per molecule, passing exact pooled b_m and condition=0/1). Evaluates:
      - Spearman & partial Spearman (given dist + openness) vs observed r_b3_pool
      - AUROC / AUPRC on positive pairs (r_b3_pool > 0, p_b3_pool < 0.01)
      - Ci_* Jaccard staircase (J=0 -> 0<J<0.35 -> 0.35<=J<0.70 -> J>=0.50 -> J>=0.70)

  Part 2 (Sampled-read c_cell co-accessibility at fixed b_m = 0.0):
    On the balanced `in_sample_panel` (~1,200 pairs), samples R=128 or 256 8 kb reads/pair at
    fixed efficiency=0.0 (uncond, plus optional cond=0/1) and measures sampled Pearson r(p, q),
    binary open r_open(p, q), lift, and OR across the Ci_* Jaccard staircase and matched OLS!

Usage:
  python score_cardioid_cre_pairs_8kb.py --checkpoint <ckpt> --out-prefix <dir/tag> [--reads 128]
"""

from __future__ import annotations

import argparse
import math
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F
from pyfaidx import Fasta
from scipy import special, stats
from sklearn.metrics import average_precision_score, roc_auc_score

from smf_net.cli import load_model_for_inference
from smf_net.data import dna_str_to_tensor, dna_tensor_to_one_hot
from smf_net.figwig_data import MoleculeLanes
from smf_net.long_range_dna import LongRangeDNAStore
from smf_net.model import MASK_TOKEN

PAIRS_TSV = Path("/scratch/users/diamant/smfnet_condition/cre_pairs_val_8kb/pairs_val_1to7kb.tsv")
FASTA_PATH = "/scratch/groups/btrippe/ndiamant/reference/hg38.fa"
LR_DIR = "/scratch/users/diamant/alphagenome_1mb_hg38_bf16"
FIGWIG_ROOT = Path("/scratch/users/diamant/fiberseq")
EFF_ROOT = Path("/scratch/users/diamant/fiberseq/cardioid_pooled_eff")

CORE_HW = 150
SMF_WIDTH = 8192
DNA_FLANK = 512
MODEL_INPUT_LEN = SMF_WIDTH + 2 * DNA_FLANK  # 9216
OPEN_THR_B0 = 0.35


def matched_ols_jaccard(df_ll: pd.DataFrame, col: str) -> tuple[float, float, float]:
    ok = df_ll.dropna(subset=[col, "distance", "p_b0_p", "p_b0_q", "pi_p", "pi_q"]).copy()
    X = np.column_stack([
        np.ones(len(ok)),
        np.log(ok["distance"]),
        ok["p_b0_p"], ok["p_b0_q"], ok["p_b0_p"] * ok["p_b0_q"],
        ok["pi_p"], ok["pi_q"], ok["pi_p"] * ok["pi_q"],
        ok["n_sets_p"], ok["n_sets_q"],
    ])
    y = ok[col].to_numpy(dtype=np.float64)
    j = ok["jaccard"].to_numpy(dtype=np.float64)
    yr = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
    jr = j - X @ np.linalg.lstsq(X, j, rcond=None)[0]
    slope = float(np.dot(jr, yr) / max(np.dot(jr, jr), 1e-12))
    pr, pv = stats.pearsonr(jr, yr)
    return slope, float(pr), float(pv)


@torch.no_grad()
def part1_likelihood_partner_hiding(
    model,
    df: pd.DataFrame,
    fasta: Fasta,
    lr_store: LongRangeDNAStore,
    n_draws: int = 4,
    max_mols_per_pair: int = 64,
) -> pd.DataFrame:
    """Noise-masked partner-hiding score on observed molecules (pooled 002_3 + 002_1)."""
    t0 = time.time()
    lanes = {
        (c, s): MoleculeLanes(FIGWIG_ROOT / s / "figwig" / f"{c}.fw")
        for c in ("chr8", "chr20")
        for s in ("002_3", "002_1")
    }
    effs = {
        (c, s): np.load(EFF_ROOT / s / f"{c}.efficiency.npz")["efficiency"].astype(np.float32)
        for c in ("chr8", "chr20")
        for s in ("002_3", "002_1")
    }

    deltas = np.full(len(df), np.nan, dtype=np.float64)
    n_used = np.zeros(len(df), dtype=np.int32)
    rng = np.random.default_rng(0)

    for idx, row in enumerate(df.itertuples(index=False)):
        chrom = row.chrom
        ws, we = int(row.win_start), int(row.win_end)
        smf_lo = ws + DNA_FLANK
        p_lo, p_hi = int(row.p) - CORE_HW - smf_lo, int(row.p) + CORE_HW - smf_lo
        q_lo, q_hi = int(row.q) - CORE_HW - smf_lo, int(row.q) + CORE_HW - smf_lo

        # Collect spanning molecules covering both p and q cores from 002_3 and 002_1
        call_list, b_list, c_list = [], [], []
        for c_id, s in ((0, "002_3"), (1, "002_1")):
            ln = lanes[(chrom, s)]
            ef = effs[(chrom, s)]
            # Molecules spanning [p - CORE_HW, q + CORE_HW)
            lo_span, hi_span = int(row.p) - CORE_HW, int(row.q) + CORE_HW
            mols = ln.overlapping(lo_span, hi_span, hi_span - lo_span)
            if len(mols) == 0:
                continue
            b = ef[mols]
            ok = np.isfinite(b)
            mols, b = mols[ok], b[ok]
            if len(mols) == 0:
                continue
            if len(mols) > max_mols_per_pair // 2:
                pick = rng.choice(len(mols), max_mols_per_pair // 2, replace=False)
                mols, b = mols[pick], b[pick]
            calls = ln.calls(mols, smf_lo, SMF_WIDTH).numpy()  # (R_s, 8192) int8: 0=acc, 1=prot, -1=missing
            call_list.append(calls)
            b_list.append(b)
            c_list.append(np.full(len(mols), c_id, dtype=np.int64))

        if not call_list:
            continue
        x0_np = np.concatenate(call_list, axis=0)
        b_np = np.concatenate(b_list, axis=0)
        c_np = np.concatenate(c_list, axis=0)
        R = len(x0_np)
        n_used[idx] = R

        seq = str(fasta[chrom][ws:we])
        dna_tok = dna_str_to_tensor(seq).unsqueeze(0)
        dna_oh = dna_tensor_to_one_hot(dna_tok).to(device="cuda", dtype=torch.bfloat16)
        lr = lr_store.slice_window(chrom, ws, MODEL_INPUT_LEN, reverse_complement=False).unsqueeze(0).to(device="cuda", dtype=torch.bfloat16)

        with torch.autocast("cuda", dtype=torch.bfloat16):
            dna_embed = model.model.dna_encoder(dna_oh, long_range_dna=lr)

        x_0 = torch.from_numpy(x0_np).to(device="cuda", dtype=torch.long).unsqueeze(0)  # (1, R, L)
        valid = x_0 != -1
        eff_t = torch.from_numpy(b_np).to(device="cuda", dtype=torch.float32).unsqueeze(0)  # (1, R)
        cond_t = torch.from_numpy(c_np).to(device="cuda", dtype=torch.long).unsqueeze(0)  # (1, R)

        mask_p = torch.zeros(SMF_WIDTH, dtype=torch.bool, device="cuda")
        mask_p[p_lo:p_hi] = True
        mask_q = torch.zeros(SMF_WIDTH, dtype=torch.bool, device="cuda")
        mask_q[q_lo:q_hi] = True

        gen = torch.Generator(device="cuda").manual_seed(10000 + idx)
        tot_delta = 0.0
        tot_sites = 0.0
        for _ in range(n_draws):
            t = torch.rand(1, R, device="cuda", generator=gen) * 0.8 + 0.1  # uniform [0.1, 0.9]
            x_t = model._noise(x_0, t, gen, model.schedule)
            # Base prediction (partner visible at noise rate t)
            with torch.autocast("cuda", dtype=torch.bfloat16):
                logits_vis = model._predict(
                    model._encode_smf_tokens(x_t), dna_oh, eff_t, dna_embed=dna_embed, condition=cond_t
                ).float().squeeze(2)
                # Hide p -> score q
                x_t_hp = x_t.masked_fill(mask_p[None, None, :], MASK_TOKEN)
                logits_hp = model._predict(
                    model._encode_smf_tokens(x_t_hp), dna_oh, eff_t, dna_embed=dna_embed, condition=cond_t
                ).float().squeeze(2)
                # Hide q -> score p
                x_t_hq = x_t.masked_fill(mask_q[None, None, :], MASK_TOKEN)
                logits_hq = model._predict(
                    model._encode_smf_tokens(x_t_hq), dna_oh, eff_t, dna_embed=dna_embed, condition=cond_t
                ).float().squeeze(2)

            x0_f = x_0.float()
            bce_vis = F.binary_cross_entropy_with_logits(logits_vis, x0_f, reduction="none")
            bce_hp = F.binary_cross_entropy_with_logits(logits_hp, x0_f, reduction="none")
            bce_hq = F.binary_cross_entropy_with_logits(logits_hq, x0_f, reduction="none")

            # Score masked valid sites in q (when p hidden) and in p (when q hidden)
            mq = valid & (x_t == MASK_TOKEN) & mask_q[None, None, :]
            mp = valid & (x_t == MASK_TOKEN) & mask_p[None, None, :]
            tot_delta += float(((bce_hp - bce_vis) * mq).sum().item() + ((bce_hq - bce_vis) * mp).sum().item())
            tot_sites += float(mq.sum().item() + mp.sum().item())

        if tot_sites > 0:
            deltas[idx] = tot_delta / tot_sites

        if (idx + 1) % 250 == 0 or (idx + 1) == len(df):
            print(f"  [Part 1 likelihood] {idx+1}/{len(df)} pairs ({time.time()-t0:.1f}s)", flush=True)

    out = df.copy()
    out["ll_delta_nats"] = deltas
    out["ll_n_mols"] = n_used
    return out


@torch.no_grad()
def part2_sampled_coaccessibility(
    model,
    panel: pd.DataFrame,
    fasta: Fasta,
    lr_store: LongRangeDNAStore,
    reads_per_pair: int = 128,
    condition: int | None = None,
    batch_size: int = 16,
) -> pd.DataFrame:
    """Sample 8 kb reads at fixed b_m = 0.0 and measure sampled r(p, q), r_open, lift, OR."""
    t0 = time.time()
    n = len(panel)
    r_samp = np.full(n, np.nan, dtype=np.float64)
    r_open = np.full(n, np.nan, dtype=np.float64)
    s_n11 = np.zeros(n, dtype=np.int64)
    s_n10 = np.zeros(n, dtype=np.int64)
    s_n01 = np.zeros(n, dtype=np.int64)
    s_n00 = np.zeros(n, dtype=np.int64)
    mean_p = np.full(n, np.nan, dtype=np.float64)
    mean_q = np.full(n, np.nan, dtype=np.float64)

    for s0 in range(0, n, batch_size):
        s1 = min(s0 + batch_size, n)
        sub = panel.iloc[s0:s1]
        dna_list, lr_list, at_list, p_slices, q_slices = [], [], [], [], []
        for row in sub.itertuples(index=False):
            ws, we = int(row.win_start), int(row.win_end)
            smf_lo = ws + DNA_FLANK
            seq = str(fasta[row.chrom][ws:we])
            dna_list.append(dna_str_to_tensor(seq))
            lr_list.append(lr_store.slice_window(row.chrom, ws, MODEL_INPUT_LEN, reverse_complement=False))
            s_bytes = np.frombuffer(seq[DNA_FLANK : DNA_FLANK + SMF_WIDTH].encode(), dtype=np.uint8)
            at_list.append((s_bytes == ord("A")) | (s_bytes == ord("T")))
            p_slices.append((int(row.p) - CORE_HW - smf_lo, int(row.p) + CORE_HW - smf_lo))
            q_slices.append((int(row.q) - CORE_HW - smf_lo, int(row.q) + CORE_HW - smf_lo))

        dna_b = torch.stack(dna_list, dim=0)
        lr_b = torch.stack(lr_list, dim=0)
        gen = torch.Generator(device="cuda").manual_seed(50000 + s0)
        out = model.sample(
            dna_b,
            reads_per_region=reads_per_pair,
            sample_steps=32,
            generator=gen,
            compute_dtype=torch.bfloat16,
            condition=condition,
            efficiency=0.0,
            long_range_dna=lr_b,
        ).cpu().numpy()  # (B, R, 8192): 0=acc, 1=prot, -1=non-AT

        for j in range(s1 - s0):
            acc = np.where(out[j] == -1, -1, 1 - out[j])
            at = at_list[j]
            p0, p1 = p_slices[j]
            q0, q1 = q_slices[j]
            vp = (acc[:, p0:p1] != -1) & at[None, p0:p1]
            vq = (acc[:, q0:q1] != -1) & at[None, q0:q1]
            np_c = vp.sum(axis=1)
            nq_c = vq.sum(axis=1)
            ok = (np_c >= 10) & (nq_c >= 10)
            if ok.sum() < 20:
                continue
            yp = ((acc[:, p0:p1] == 1) & vp).sum(axis=1)[ok] / np_c[ok]
            yq = ((acc[:, q0:q1] == 1) & vq).sum(axis=1)[ok] / nq_c[ok]
            mean_p[s0 + j] = float(yp.mean())
            mean_q[s0 + j] = float(yq.mean())
            if yp.std() > 1e-9 and yq.std() > 1e-9:
                r_samp[s0 + j] = float(np.corrcoef(yp, yq)[0, 1])
            op = yp > OPEN_THR_B0
            oq = yq > OPEN_THR_B0
            s_n11[s0 + j] = int((op & oq).sum())
            s_n10[s0 + j] = int((op & (~oq)).sum())
            s_n01[s0 + j] = int(((~op) & oq).sum())
            s_n00[s0 + j] = int(((~op) & (~oq)).sum())
            if op.std() > 1e-9 and oq.std() > 1e-9:
                r_open[s0 + j] = float(np.corrcoef(op.astype(float), oq.astype(float))[0, 1])

        if s1 % 160 == 0 or s1 == n:
            print(f"  [Part 2 sample cond={condition}] {s1}/{n} pairs ({time.time()-t0:.1f}s)", flush=True)

    res = panel.copy()
    sfx = "uncond" if condition is None else f"cond{condition}"
    res[f"samp_r_{sfx}"] = r_samp
    res[f"samp_r_open_{sfx}"] = r_open
    res[f"samp_mean_p_{sfx}"] = mean_p
    res[f"samp_mean_q_{sfx}"] = mean_q
    res[f"samp_n11_{sfx}"] = s_n11
    res[f"samp_n10_{sfx}"] = s_n10
    res[f"samp_n01_{sfx}"] = s_n01
    res[f"samp_n00_{sfx}"] = s_n00
    return res


def summarize_results(ll_df: pd.DataFrame, samp_df: pd.DataFrame) -> None:
    print("\n================ PART 1: LIKELIHOOD PARTNER-HIDING SUMMARY ================")
    ok = ll_df.dropna(subset=["ll_delta_nats", "r_b3_pool"]).copy()
    sp_all, p_all = stats.spearmanr(ok["ll_delta_nats"], ok["r_b3_pool"])
    sp_raw, _ = stats.spearmanr(ok["ll_delta_nats"], ok["r_raw_pool"])
    pos = ((ok["r_b3_pool"] > 0) & (ok["p_b3_pool"] < 0.01)).to_numpy(dtype=int)
    auroc = roc_auc_score(pos, ok["ll_delta_nats"]) if pos.sum() > 0 else math.nan
    auprc = average_precision_score(pos, ok["ll_delta_nats"]) if pos.sum() > 0 else math.nan
    print(f"  Scored pairs: n={len(ok):,} | frac delta>0 = {100*(ok['ll_delta_nats']>0).mean():.1f}% | mean delta = {ok['ll_delta_nats'].mean()*1000:+.4f} mnats")
    print(f"  Spearman(delta, r_b3_pool) = {sp_all:+.4f} (p={p_all:.2e}) | Spearman(delta, r_raw) = {sp_raw:+.4f}")
    print(f"  Positive pairs (p<0.01, n={pos.sum()}): AUROC={auroc:.4f}, AUPRC={auprc:.4f} (base={pos.mean():.4f})")

    ll = ok[ok["ptype"] == "lin_lin"]
    slope, pr, pv = matched_ols_jaccard(ll, "ll_delta_nats")
    print(f"  Matched OLS (ll_delta ~ Jaccard | dist+open): delta/1.0 J = {slope*1000:+.4f} mnats (partial r={pr:+.4f}, p={pv:.2e})")
    for lbl, sub in [
        ("J = 0", ll[ll["jaccard"] == 0]),
        ("0 < J < 0.35", ll[(ll["jaccard"] > 0) & (ll["jaccard"] < 0.35)]),
        ("0.35 <= J < 0.70", ll[(ll["jaccard"] >= 0.35) & (ll["jaccard"] < 0.70)]),
        ("J >= 0.50", ll[ll["jaccard"] >= 0.50]),
        ("J >= 0.70", ll[ll["jaccard"] >= 0.70]),
        ("Lin-Const", ok[ok["ptype"] == "lin_const"]),
        ("Const-Const", ok[ok["ptype"] == "const_const"]),
    ]:
        if len(sub) >= 5:
            v = sub["ll_delta_nats"].to_numpy() * 1000
            print(f"    {lbl:<18s} n={len(sub):4d} | mean delta={v.mean():+.4f} ± {1.96*v.std()/math.sqrt(len(v)):.4f} mnats")

    print("\n================ PART 2: SAMPLED-READ c_cell STAIRCASE (b_m = 0.0, uncond) ================")
    ok2 = samp_df.dropna(subset=["samp_r_uncond", "r_b3_pool"]).copy()
    sp2, p2 = stats.spearmanr(ok2["samp_r_uncond"], ok2["r_b3_pool"])
    pr2, _ = stats.pearsonr(ok2["samp_r_uncond"], ok2["r_b3_pool"])
    print(f"  Panel pairs: n={len(ok2):,} | Spearman(samp_r, real r_b3_pool) = {sp2:+.4f} (p={p2:.2e}), Pearson = {pr2:+.4f}")

    ll2 = ok2[ok2["ptype"] == "lin_lin"]
    sl_r, pr_r, pv_r = matched_ols_jaccard(ll2, "r_b3_pool")
    sl_s, pr_s, pv_s = matched_ols_jaccard(ll2, "samp_r_uncond")
    print(f"  Matched OLS (r ~ Jaccard | dist+open): REAL Δr/J={sl_r:+.4f} (p={pv_r:.2e}) | SAMPLED Δr/J={sl_s:+.4f} (partial r={pr_s:+.4f}, p={pv_s:.2e})")
    for lbl, sub in [
        ("J = 0 (disjoint)", ll2[ll2["jaccard"] == 0]),
        ("0 < J < 0.35", ll2[(ll2["jaccard"] > 0) & (ll2["jaccard"] < 0.35)]),
        ("0.35 <= J < 0.70", ll2[(ll2["jaccard"] >= 0.35) & (ll2["jaccard"] < 0.70)]),
        ("J >= 0.50 (same)", ll2[ll2["jaccard"] >= 0.50]),
        ("J >= 0.70 (high)", ll2[ll2["jaccard"] >= 0.70]),
        ("Lin-Const", ok2[ok2["ptype"] == "lin_const"]),
        ("Const-Const", ok2[ok2["ptype"] == "const_const"]),
    ]:
        if len(sub) < 5:
            continue
        rr = sub["r_b3_pool"].to_numpy()
        rs = sub["samp_r_uncond"].to_numpy()
        se_s = float(rs.std() / math.sqrt(len(rs)))
        n11, n10, n01, n00 = sub["samp_n11_uncond"].sum(), sub["samp_n10_uncond"].sum(), sub["samp_n01_uncond"].sum(), sub["samp_n00_uncond"].sum()
        or_s = (n11 * n00) / max(n10 * n01, 1)
        rn11, rn10, rn01, rn00 = sub["n11"].sum(), sub["n10"].sum(), sub["n01"].sum(), sub["n00"].sum()
        or_r = (rn11 * rn00) / max(rn10 * rn01, 1)
        print(
            f"    {lbl:<18s} n={len(sub):4d} | REAL r_b3={rr.mean():+.4f} (OR={or_r:.2f}) | "
            f"SAMPLED r={rs.mean():+.4f}±{1.96*se_s:.4f} (OR={or_s:.2f})"
        )

    print("\n================ PART 3: DISTANCE-BAND BREAKDOWN (1-2 / 2-4 / 4-7 / 2-7 kb) ================")
    for d0, d1, b_lbl in [(1000, 2000, "1-2 kb"), (2000, 4000, "2-4 kb"), (4000, 7001, "4-7 kb"), (2000, 7001, "2-7 kb (all >2kb)")]:
        # Likelihood band
        gb_ll = ok[(ok["distance"] >= d0) & (ok["distance"] < d1)]
        sp_b, p_sp_b = stats.spearmanr(gb_ll["ll_delta_nats"], gb_ll["r_b3_pool"])
        pos_b = ((gb_ll["r_b3_pool"] > 0) & (gb_ll["p_b3_pool"] < 0.01)).to_numpy(dtype=int)
        auc_b = roc_auc_score(pos_b, gb_ll["ll_delta_nats"]) if 0 < pos_b.sum() < len(pos_b) else math.nan
        ll_b = gb_ll[gb_ll["ptype"] == "lin_lin"]
        d_same = ll_b[ll_b["jaccard"] >= 0.50]["ll_delta_nats"] * 1000
        d_disj = ll_b[ll_b["jaccard"] == 0]["ll_delta_nats"] * 1000
        p_ld = stats.ttest_ind(d_same, d_disj, equal_var=False).pvalue if len(d_same) >= 5 and len(d_disj) >= 5 else math.nan

        # Sampled band
        gb_s = ok2[(ok2["distance"] >= d0) & (ok2["distance"] < d1)]
        sp_sb, p_sp_sb = stats.spearmanr(gb_s["samp_r_uncond"], gb_s["r_b3_pool"])
        ll_s = gb_s[gb_s["ptype"] == "lin_lin"]
        r_same_real = ll_s[ll_s["jaccard"] >= 0.50]["r_b3_pool"]
        r_disj_real = ll_s[ll_s["jaccard"] == 0]["r_b3_pool"]
        r_same_s = ll_s[ll_s["jaccard"] >= 0.50]["samp_r_uncond"]
        r_disj_s = ll_s[ll_s["jaccard"] == 0]["samp_r_uncond"]
        p_sd = stats.ttest_ind(r_same_s, r_disj_s, equal_var=False).pvalue if len(r_same_s) >= 5 and len(r_disj_s) >= 5 else math.nan
        print(f"  [{b_lbl:<18s}] LL (n={len(gb_ll):4d}): Sp={sp_b:+.4f} (p={p_sp_b:.1e}), AUROC={auc_b:.3f} | LL Same-Disj={(d_same.mean()-d_disj.mean()):+.4f} mnats (p={p_ld:.1e})")
        print(f"  {'':20s} SAMP (n={len(gb_s):4d}): Sp={sp_sb:+.4f} (p={p_sp_sb:.1e}) | REAL Same={r_same_real.mean():+.4f} vs Disj={r_disj_real.mean():+.4f} (gap={(r_same_real.mean()-r_disj_real.mean()):+.4f}) | SAMP Same={r_same_s.mean():+.4f} vs Disj={r_disj_s.mean():+.4f} (gap={(r_same_s.mean()-r_disj_s.mean()):+.4f}, p={p_sd:.1e})")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--checkpoint", required=True)
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--reads", type=int, default=128)
    ap.add_argument("--n-draws", type=int, default=4)
    ap.add_argument("--panel-only-ll", action="store_true", help="Run Part 1 on in_sample_panel only (fast, ~2 min)")
    args = ap.parse_args()

    out_prefix = Path(args.out_prefix)
    out_prefix.parent.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(PAIRS_TSV, sep="\t")
    panel = df[df["in_sample_panel"]].reset_index(drop=True)
    ll_target = panel if args.panel_only_ll else df

    model = load_model_for_inference(args.checkpoint, "cuda")
    fasta = Fasta(FASTA_PATH, as_raw=True, sequence_always_upper=True)
    lr_store = LongRangeDNAStore(LR_DIR, rc_mode="strand")

    ll_df = part1_likelihood_partner_hiding(model, ll_target, fasta, lr_store, n_draws=args.n_draws)
    ll_df.to_csv(f"{out_prefix}_likelihood.tsv", sep="\t", index=False)

    samp_df = part2_sampled_coaccessibility(model, panel, fasta, lr_store, reads_per_pair=args.reads, condition=None)
    samp_df.to_csv(f"{out_prefix}_sampled.tsv", sep="\t", index=False)

    summarize_results(ll_df, samp_df)


if __name__ == "__main__":
    main()
