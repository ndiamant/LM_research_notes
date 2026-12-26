"""Analyze distance dependence of real vs predicted CRE-pair coupling across 1-7 kb
on held-out val (chr8+chr20, n=1,561) and train (chr12+chr18) for Exp 4, 5_pairs, 6, 6b, 7,
plus R=512 (338 2-7 kb Same/Disj val pairs, including ReMDM-48 if available).
"""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

EXP5 = Path("/scratch/users/diamant/smfnet_condition/exp5_pairs_ft")
EXP6 = Path("/scratch/users/diamant/smfnet_condition/exp6_8kb_pairs_scratch")
EXP7 = Path("/scratch/users/diamant/smfnet_condition/exp7_8kb_pairs50_scratch")
VAL_BASE_LL = Path("/scratch/users/diamant/smfnet_condition/cre_pairs_val_8kb/scores_exp4_ep24_likelihood.tsv")
VAL_BASE_SP = Path("/scratch/users/diamant/smfnet_condition/cre_pairs_val_8kb/scores_exp4_ep24_sampled.tsv")

BINS = [(1000, 2000), (2000, 3500), (3500, 5000), (5000, 7000)]


def summarize_by_dist(name: str, ll_p: Path, sp_p: Path) -> None:
    sp = pd.read_csv(sp_p, sep="\t")
    ll = pd.read_csv(ll_p, sep="\t")
    print(f"\n--- {name} ---")
    hdr = f"  {'Bin':9s} | {'n_all':>5s} {'n_S/D':>7s} | {'real_all':>8s} {'pred_all':>8s} {'cal':>6s} {'Sp_all':>7s} | {'real_Gap':>8s} {'pred_Gap':>8s} {'gap_cal':>7s} | {'LL_Sp':>7s} {'LL_S-D(mn)':>10s}"
    print(hdr)
    for lo, hi in BINS:
        m = sp["distance"].between(lo, hi, inclusive="left" if hi < 7000 else "both")
        s = sp[m].dropna(subset=["samp_r_uncond", "r_b3_pool"])
        ml = ll["distance"].between(lo, hi, inclusive="left" if hi < 7000 else "both")
        l = ll[ml].dropna(subset=["ll_delta_nats", "r_b3_pool"])

        slin = s[s["ptype"] == "lin_lin"]
        ss, sd = slin[slin["jaccard"] >= 0.5], slin[slin["jaccard"] == 0]
        llin = l[l["ptype"] == "lin_lin"]
        ls, ld = llin[llin["jaccard"] >= 0.5], llin[llin["jaccard"] == 0]

        r_all = s["r_b3_pool"].mean()
        p_all = s["samp_r_uncond"].mean()
        cal = p_all / r_all if abs(r_all) > 1e-6 else np.nan
        sp_all = stats.spearmanr(s["samp_r_uncond"], s["r_b3_pool"]).statistic

        r_gap = ss["r_b3_pool"].mean() - sd["r_b3_pool"].mean()
        p_gap = ss["samp_r_uncond"].mean() - sd["samp_r_uncond"].mean()
        g_cal = p_gap / r_gap if abs(r_gap) > 1e-6 else np.nan

        ll_sp = stats.spearmanr(l["ll_delta_nats"], l["r_b3_pool"]).statistic
        ll_gap = (ls["ll_delta_nats"].mean() - ld["ll_delta_nats"].mean()) * 1e3

        print(
            f"  {lo/1000:.1f}-{hi/1000:.1f}kb | {len(s):5d} {len(ss):3d}/{len(sd):<3d} | "
            f"{r_all:+8.4f} {p_all:+8.4f} {cal:5.2f}x {sp_all:+7.4f} | "
            f"{r_gap:+8.4f} {p_gap:+8.4f} {g_cal:6.2f}x | {ll_sp:+7.4f} {ll_gap:+10.4f}"
        )


def main() -> None:
    print("================ DISTANCE FALLOFF: HELD-OUT VAL (chr8 + chr20) ================")
    for name, ll_p, sp_p in [
        ("Val Exp4_ep24", VAL_BASE_LL, VAL_BASE_SP),
        ("Val Exp6_ep24", EXP6 / "scores_val_exp6_ep24_likelihood.tsv", EXP6 / "scores_val_exp6_ep24_sampled.tsv"),
        ("Val Exp6b_pairs50", EXP6 / "scores_val_exp6b_pairs50_ep3_likelihood.tsv", EXP6 / "scores_val_exp6b_pairs50_ep3_sampled.tsv"),
        ("Val Exp7_ep24", EXP7 / "scores_val_exp7_ep24_likelihood.tsv", EXP7 / "scores_val_exp7_ep24_sampled.tsv"),
    ]:
        summarize_by_dist(name, ll_p, sp_p)

    print("\n================ DISTANCE FALLOFF: TRAIN (chr12 + chr18) ================")
    for name, ll_p, sp_p in [
        ("Train Exp6b_pairs50", EXP6 / "scores_tr1218_exp6b_pairs50_ep3_likelihood.tsv", EXP6 / "scores_tr1218_exp6b_pairs50_ep3_sampled.tsv"),
        ("Train Exp7_ep24", EXP7 / "scores_tr1218_exp7_ep24_likelihood.tsv", EXP7 / "scores_tr1218_exp7_ep24_sampled.tsv"),
    ]:
        summarize_by_dist(name, ll_p, sp_p)

    # Also check R=512 (338 2-7 kb Same/Disj val pairs) by distance bin!
    r512_p = EXP7 / "decoding_ablation_r512_val338.tsv"
    if not r512_p.exists():
        r512_p = EXP7 / "confirm_r512_val_338_with_exp7.tsv"
    sub = pd.read_csv(r512_p, sep="\t")
    print("\n================ DISTANCE FALLOFF ON R=512 (338 2-7 kb SAME vs DISJ VAL PAIRS) ================")
    cols = [("REAL", "r_b3_pool"), ("Exp5_ctrl", "ctrl_r512"), ("Exp6_ep24", "exp6_r512"), ("Exp6b_base", "exp6b_r512"), ("Exp7_base", "exp7_r512")]
    if "exp6b_remask48_r512" in sub.columns:
        cols.insert(4, ("Exp6b_ReMDM48", "exp6b_remask48_r512"))
    for lo, hi in [(2000, 3500), (3500, 5000), (5000, 7000)]:
        b = sub[sub["distance"].between(lo, hi, inclusive="left" if hi < 7000 else "both")]
        bs, bd = b[b["jaccard"] >= 0.5], b[b["jaccard"] == 0]
        print(f"\n  Bin {lo/1000:.1f}-{hi/1000:.1f} kb (n_Same={len(bs)}, n_Disj={len(bd)}, median_mols={b['n_mols'].median() if 'n_mols' in b.columns else -1:.0f}):")
        real_gap = bs["r_b3_pool"].mean() - bd["r_b3_pool"].mean()
        for lbl, col in cols:
            vs, vd = bs[col].dropna(), bd[col].dropna()
            gap = vs.mean() - vd.mean()
            pv = stats.ttest_ind(vs, vd, equal_var=False).pvalue
            sp_r = stats.spearmanr(b[col], b["r_b3_pool"], nan_policy="omit").statistic
            print(f"    {lbl:14s}: Same={vs.mean():+.4f} Disj={vd.mean():+.4f} Gap={gap:+.4f} ({gap/real_gap:4.2f}x real, p={pv:.2e}) Sp={sp_r:+.4f}")


if __name__ == "__main__":
    main()
