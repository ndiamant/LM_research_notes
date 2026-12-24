"""Summarize Exp 5 (co-lineage pair-window upsampling fine-tune) vs matched control & Exp 4 ep24
on BOTH training chromosomes (chr12 + chr18) and held-out val chromosomes (chr8 + chr20).
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

OUT_DIR = Path("/scratch/users/diamant/smfnet_condition/exp5_pairs_ft")
VAL_BASE_LL = Path("/scratch/users/diamant/smfnet_condition/cre_pairs_val_8kb/scores_exp4_ep24_likelihood.tsv")
VAL_BASE_SP = Path("/scratch/users/diamant/smfnet_condition/cre_pairs_val_8kb/scores_exp4_ep24_sampled.tsv")


def print_training_curves() -> None:
    print("================ EXP 5 TRAINING & VALIDATION CURVES ================")
    for mode in ("pairs", "control"):
        p = Path(f"/scratch/users/diamant/smf_models/cardioid_002_cond_8kb_exp5_ft_{mode}/csv/metrics.csv")
        df = pd.read_csv(p)
        val = df[df["val/loss"].notna()][["epoch", "step", "val/loss", "val/loss_cre", "val/loss_bg", "val/loss_uncond"]].copy()
        tr = df[df["train/loss_epoch"].notna()][["epoch", "train/loss_epoch"]].drop_duplicates("epoch")
        m = val.merge(tr, on="epoch", how="left")
        m["cond_gain_mn"] = (m["val/loss_uncond"] - m["val/loss"]) * 1e3
        print(f"\n--- exp5_ft_{mode} ---")
        print(m.to_string(index=False))


def matched_ols_beta_j(df: pd.DataFrame, col: str, scale: float = 1.0) -> tuple[float, float, float]:
    ok = df.dropna(subset=[col, "jaccard", "distance", "p_b0_p", "p_b0_q", "n_sets_p", "n_sets_q"])
    X = np.column_stack([
        np.ones(len(ok)),
        ok["jaccard"].to_numpy(),
        np.log(ok["distance"].to_numpy()),
        ok["distance"].to_numpy() / 1000.0,
        ok["p_b0_p"].to_numpy() + ok["p_b0_q"].to_numpy(),
        ok["p_b0_p"].to_numpy() * ok["p_b0_q"].to_numpy(),
        ok["n_sets_p"].to_numpy() + ok["n_sets_q"].to_numpy(),
    ])
    y = ok[col].to_numpy() * scale
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    dof = len(ok) - X.shape[1]
    se = math.sqrt(float((resid @ resid / dof) * np.linalg.inv(X.T @ X)[1, 1]))
    tval = float(beta[1] / se)
    pval = float(2 * stats.t.sf(abs(tval), dof))
    return float(beta[1]), se, pval


def paired_boot_diff(a: np.ndarray, b: np.ndarray, y: np.ndarray, fn, n_boot: int = 1000) -> tuple[float, float, float]:
    rng = np.random.default_rng(0)
    n = len(y)
    obs = float(fn(a, y) - fn(b, y))
    diffs = np.empty(n_boot, dtype=np.float64)
    for k in range(n_boot):
        ix = rng.integers(0, n, n)
        diffs[k] = fn(a[ix], y[ix]) - fn(b[ix], y[ix])
    lo, hi = np.quantile(diffs, [0.025, 0.975])
    return obs, float(lo), float(hi)


def summarize_split(split_name: str, models: list[tuple[str, Path | None, Path]]) -> None:
    print(f"\n==================== {split_name} ====================")
    loaded = {}
    for name, ll_p, sp_p in models:
        sp = pd.read_csv(sp_p, sep="\t")
        ll = pd.read_csv(ll_p, sep="\t") if (ll_p is not None and ll_p.exists()) else None
        loaded[name] = (ll, sp)

    # Split-half ceiling on this panel
    sp0 = loaded[models[0][0]][1]
    ok0 = sp0.dropna(subset=["r1_b3_pool", "r2_b3_pool", "r_b3_pool"])
    sh_all = stats.spearmanr(ok0["r1_b3_pool"], ok0["r2_b3_pool"]).statistic
    ok27 = ok0[ok0["distance"].between(2000, 7000)]
    sh_27 = stats.spearmanr(ok27["r1_b3_pool"], ok27["r2_b3_pool"]).statistic
    print(f"Panel n={len(sp0):,} (2-7kb n={len(ok27):,}) | SH Sp all={sh_all:.4f} (ceil {math.sqrt(max(2*sh_all/(1+sh_all),0)):.3f}), 2-7kb={sh_27:.4f}")

    # 1. Overall & by ptype (2-7 kb)
    print("\n--- Overall & 2-7 kb by pair class (Sampled R=128 at b_m=0) ---")
    for name, _, _ in models:
        ll, sp = loaded[name]
        ok = sp.dropna(subset=["samp_r_uncond", "r_b3_pool"])
        ok27 = ok[ok["distance"].between(2000, 7000)]
        sp_all = stats.spearmanr(ok["samp_r_uncond"], ok["r_b3_pool"]).statistic
        sp_27 = stats.spearmanr(ok27["samp_r_uncond"], ok27["r_b3_pool"]).statistic
        mp_real = 0.5 * (ok["p_b0_p"] + ok["p_b0_q"])
        mp_samp = 0.5 * (ok["samp_mean_p_uncond"] + ok["samp_mean_q_uncond"])
        pr_marg = stats.pearsonr(mp_real, mp_samp).statistic
        ll_str = ""
        if ll is not None:
            lok = ll.dropna(subset=["ll_delta_nats", "r_b3_pool"])
            lok27 = lok[lok["distance"].between(2000, 7000)]
            ll_str = f" | LL Sp all={stats.spearmanr(lok['ll_delta_nats'], lok['r_b3_pool']).statistic:+.4f}, 2-7kb={stats.spearmanr(lok27['ll_delta_nats'], lok27['r_b3_pool']).statistic:+.4f}"
        print(
            f"  {name:18s}: All Sp={sp_all:+.4f} (mean={ok.samp_r_uncond.mean():+.4f} / real {ok.r_b3_pool.mean():+.4f}, {ok.samp_r_uncond.mean()/ok.r_b3_pool.mean():.3f}x) "
            f"| 2-7kb Sp={sp_27:+.4f} | marg Pr={pr_marg:.4f}{ll_str}"
        )
        for pt in ("lin_lin", "lin_const", "const_const"):
            g = ok27[ok27["ptype"] == pt]
            s = stats.spearmanr(g["samp_r_uncond"], g["r_b3_pool"]).statistic
            print(f"      2-7kb {pt:11s} (n={len(g):3d}): real={g.r_b3_pool.mean():+.4f} samp={g.samp_r_uncond.mean():+.4f} ({g.samp_r_uncond.mean()/g.r_b3_pool.mean():.2f}x) Sp={s:+.4f}")

    # 2. lin_lin Same(J>=0.5) vs Disj(J=0) & matched OLS beta_J across distance bands
    print("\n--- lin_lin Same(J>=0.5) - Disj(J=0) & Matched OLS beta_J ---")
    for band, dlo, dhi in [("1-2 kb", 1000, 2000), ("2-4 kb", 2000, 4000), ("4-7 kb", 4000, 7000), ("2-7 kb", 2000, 7000), ("1-7 kb", 1000, 7000)]:
        print(f"  [{band}]")
        g0 = sp0[(sp0["ptype"] == "lin_lin") & (sp0["distance"].between(dlo, dhi))]
        rs = g0[g0["jaccard"] >= 0.5]["r_b3_pool"].dropna()
        rd = g0[g0["jaccard"] == 0]["r_b3_pool"].dropna()
        bj_r, _, pv_r = matched_ols_beta_j(g0, "r_b3_pool")
        print(f"    REAL (r_b3_pool)  : Same(n={len(rs):3d})={rs.mean():+.4f} Disj(n={len(rd):3d})={rd.mean():+.4f} Gap={(rs.mean()-rd.mean()):+.4f} | OLS beta_J={bj_r:+.4f} (p={pv_r:.1e})")
        for name, _, _ in models:
            ll, sp = loaded[name]
            g = sp[(sp["ptype"] == "lin_lin") & (sp["distance"].between(dlo, dhi))].dropna(subset=["samp_r_uncond"])
            s = g[g["jaccard"] >= 0.5]
            d = g[g["jaccard"] == 0]
            gap = s["samp_r_uncond"].mean() - d["samp_r_uncond"].mean()
            pv_g = stats.ttest_ind(s["samp_r_uncond"], d["samp_r_uncond"], equal_var=False).pvalue
            or_s = (s["samp_n11_uncond"].sum() * s["samp_n00_uncond"].sum()) / max(s["samp_n10_uncond"].sum() * s["samp_n01_uncond"].sum(), 1)
            or_d = (d["samp_n11_uncond"].sum() * d["samp_n00_uncond"].sum()) / max(d["samp_n10_uncond"].sum() * d["samp_n01_uncond"].sum(), 1)
            bj, _, pv_b = matched_ols_beta_j(g, "samp_r_uncond")
            ll_part = ""
            if ll is not None:
                gl = ll[(ll["ptype"] == "lin_lin") & (ll["distance"].between(dlo, dhi))].dropna(subset=["ll_delta_nats"])
                ls = gl[gl["jaccard"] >= 0.5]["ll_delta_nats"]
                ld = gl[gl["jaccard"] == 0]["ll_delta_nats"]
                bjl, _, pvl = matched_ols_beta_j(gl, "ll_delta_nats", scale=1e3)
                ll_part = f" | LL gap={(ls.mean()-ld.mean())*1e3:+.3f} mn, beta_J={bjl:+.4f} (p={pvl:.1e})"
            print(
                f"    {name:18s}: Same={s.samp_r_uncond.mean():+.4f}(OR={or_s:.2f}) Disj={d.samp_r_uncond.mean():+.4f}(OR={or_d:.2f}) "
                f"Gap={gap:+.4f}(p={pv_g:.1e}) | beta_J={bj:+.4f}(p={pv_b:.1e}){ll_part}"
            )

    # 3. Paired bootstrap: Exp5_pairs_ep3 minus Exp5_control_ep3 (shared sampling seed!)
    if "Exp5_pairs_ep3" in loaded and "Exp5_ctrl_ep3" in loaded:
        print("\n--- Paired bootstrap (shared seed): Exp5_pairs_ep3 MINUS Exp5_ctrl_ep3 ---")
        sp_p = loaded["Exp5_pairs_ep3"][1]
        sp_c = loaded["Exp5_ctrl_ep3"][1]
        m = sp_p[["pair_id", "ptype", "distance", "jaccard", "r_b3_pool", "samp_r_uncond"]].merge(
            sp_c[["pair_id", "samp_r_uncond"]], on="pair_id", suffixes=("_p", "_c")
        ).dropna()
        print(f"  Pair-to-pair Spearman(pairs, ctrl) = {stats.spearmanr(m['samp_r_uncond_p'], m['samp_r_uncond_c']).statistic:+.4f}")
        for lbl, sub in [
            ("All 1-7kb Sp", m),
            ("2-7kb Sp", m[m["distance"].between(2000, 7000)]),
            ("2-7kb lin_lin Sp", m[(m["ptype"] == "lin_lin") & (m["distance"].between(2000, 7000))]),
        ]:
            obs, lo, hi = paired_boot_diff(
                sub["samp_r_uncond_p"].to_numpy(),
                sub["samp_r_uncond_c"].to_numpy(),
                sub["r_b3_pool"].to_numpy(),
                lambda x, y: stats.spearmanr(x, y).statistic,
            )
            print(f"  {lbl:20s}: diff={obs:+.4f} [95% {lo:+.4f}, {hi:+.4f}]")

        # Paired bootstrap on 2-7 kb lin_lin Same - Disjoint gap!
        ll27 = m[(m["ptype"] == "lin_lin") & (m["distance"].between(2000, 7000)) & ((m["jaccard"] >= 0.5) | (m["jaccard"] == 0))].copy()
        is_same = (ll27["jaccard"] >= 0.5).to_numpy()
        obs_g, lo_g, hi_g = paired_boot_diff(
            ll27["samp_r_uncond_p"].to_numpy(),
            ll27["samp_r_uncond_c"].to_numpy(),
            is_same,
            lambda x, s: x[s].mean() - x[~s].mean(),
        )
        print(f"  2-7kb Same-Disj gap : diff={obs_g:+.4f} [95% {lo_g:+.4f}, {hi_g:+.4f}]")


def main() -> None:
    print_training_curves()
    summarize_split(
        "HELD-OUT VAL (chr8 + chr20, 1-7 kb)",
        [
            ("Exp4_ep24_base", VAL_BASE_LL, VAL_BASE_SP),
            ("Exp5_ctrl_ep3", OUT_DIR / "scores_val_exp5_ctrl_ep3_likelihood.tsv", OUT_DIR / "scores_val_exp5_ctrl_ep3_sampled.tsv"),
            ("Exp5_pairs_ep1", None, OUT_DIR / "scores_val_exp5_pairs_ep1_sampled.tsv"),
            ("Exp5_pairs_ep3", OUT_DIR / "scores_val_exp5_pairs_ep3_likelihood.tsv", OUT_DIR / "scores_val_exp5_pairs_ep3_sampled.tsv"),
        ],
    )
    summarize_split(
        "TRAINING CHROMS (chr12 + chr18, 1-7 kb)",
        [
            ("Exp4_ep24_base", OUT_DIR / "scores_tr1218_exp4_ep24_likelihood.tsv", OUT_DIR / "scores_tr1218_exp4_ep24_sampled.tsv"),
            ("Exp5_ctrl_ep3", OUT_DIR / "scores_tr1218_exp5_ctrl_ep3_likelihood.tsv", OUT_DIR / "scores_tr1218_exp5_ctrl_ep3_sampled.tsv"),
            ("Exp5_pairs_ep3", OUT_DIR / "scores_tr1218_exp5_pairs_ep3_likelihood.tsv", OUT_DIR / "scores_tr1218_exp5_pairs_ep3_sampled.tsv"),
        ],
    )


if __name__ == "__main__":
    main()
