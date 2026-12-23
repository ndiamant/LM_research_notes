"""Build the held-out chr8 + chr20 cardioid 1-7 kb CRE-pair validation benchmark
for 8 kb SMFNet models (fits inside 8,192 bp SMF window with >= 500 bp margin on each side).

Key design choices (incorporating the 2026-12-20 scATAC/Fiber-seq note):
- Restrict strictly to n_sets >= 2 elements (100% excluded from cardioid_pooled_eff b_m fit).
- Use cubic global b_m (plus condition indicator when pooling 002_3 + 002_1) instead of
  cre_pairs.py's local `level` covariate (which removed real neighboring-CRE biology).
- Compute pooled (002_3 + 002_1) r_b3, r_open_b3, split-half r1_b3/r2_b3, OR, lift, and
  per-sample r_b3_0 / r_b3_1, plus external 28-cluster Ci_* Jaccard overlap annotations.
- Also mark a balanced ~1,200-pair sampling panel (`in_sample_panel`) that includes ALL
  J >= 0.5 lineage-lineage pairs + distance/openness-matched J=0 and 0<J<0.5 controls +
  Lin-Const and Const-Const pairs for fast sample-based c_cell evaluation at b_m = 0.0.
"""

from __future__ import annotations

import math
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import special, stats

from smf_net.figwig_data import MoleculeLanes

OUT_DIR = Path("/scratch/users/diamant/smfnet_condition/cre_pairs_val_8kb")
ELEMS_PKL = Path("/scratch/users/diamant/smfnet_condition/cardioid_cellstate_eval/elements_19autosomes.pkl")
FIGWIG_ROOT = Path("/scratch/users/diamant/fiberseq")
EFF_ROOT = Path("/scratch/users/diamant/fiberseq/cardioid_pooled_eff")

VAL_CHROMS = ("chr8", "chr20")
CORE_HW = 150          # +-150 bp (300 bp core, matching elements_19autosomes.pkl)
MIN_DIST = 1000
MAX_DIST = 7000        # fits inside 8,192 bp SMF with >= 596 bp margin per side
MIN_CALLS = 15         # min called A/T sites inside +-150 bp core per molecule
MIN_MOLS_POOL = 40     # min pooled spanning molecules covering both p & q
MIN_MOLS_COND = 15     # min spanning molecules per condition (002_3 and 002_1)
OPEN_LOGIT_THR = float(special.logit(0.35))
SMF_WIDTH = 8192
DNA_FLANK = 512
MODEL_INPUT_LEN = SMF_WIDTH + 2 * DNA_FLANK  # 9216


def partial_corr_cubic_b(
    x: np.ndarray, y: np.ndarray, b: np.ndarray, cond: np.ndarray | None = None
) -> tuple[float, float]:
    """Pearson partial r(x, y | 1, b, b^2, b^3 [, cond]) and two-sided p-value."""
    n = len(x)
    cols = [np.ones(n), b, b * b, b * b * b]
    if cond is not None and np.any(cond != cond[0]):
        cols.append(cond)
    X = np.column_stack(cols)
    df_used = X.shape[1]
    if n <= df_used + 2:
        return math.nan, math.nan
    rx = x - X @ np.linalg.lstsq(X, x, rcond=None)[0]
    ry = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
    sx, sy = rx.std(), ry.std()
    if sx < 1e-12 or sy < 1e-12:
        return math.nan, math.nan
    r = float(np.clip(np.dot(rx, ry) / (n * sx * sy), -0.999999, 0.999999))
    dof = n - df_used - 1
    t_stat = r * math.sqrt(dof / max(1.0 - r * r, 1e-12))
    p_val = float(2.0 * stats.t.sf(abs(t_stat), dof))
    return r, p_val


def extract_elem_mol_core(
    chrom: str, sample: str, centres: np.ndarray
) -> dict[int, tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]]:
    """Fast chunked lane-indexed +-150 bp core extraction for all centres on one chrom & sample.
    Returns {elem_idx: (mol_ids[M], y[M], is_open[M], b[M])} with strictly sorted mol_ids.
    """
    lanes = MoleculeLanes(FIGWIG_ROOT / sample / "figwig" / f"{chrom}.fw")
    eff = np.load(EFF_ROOT / sample / f"{chrom}.efficiency.npz")["efficiency"].astype(np.float64)
    n_lanes = int(lanes.lane.max()) + 1
    tracks = list(range(n_lanes))
    n_elems = len(centres)
    out: dict[int, tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {}

    chunk_bp = 256_000
    c_min = int(centres.min()) - CORE_HW - 10
    c_max = int(centres.max()) + CORE_HW + 10
    elem_ptr = 0

    for c0 in range(max(0, c_min), c_max + 1, chunk_bp):
        c1 = c0 + chunk_bp
        e_start = elem_ptr
        while elem_ptr < n_elems and centres[elem_ptr] < c1:
            elem_ptr += 1
        if elem_ptr == e_start:
            continue

        pad_lo = max(0, int(centres[e_start]) - CORE_HW)
        pad_hi = int(centres[elem_ptr - 1]) + CORE_HW
        vals = lanes.reader.read(chrom, [pad_lo], pad_hi - pad_lo, tracks=tracks, n_jobs=1)[0]  # (n_lanes, width)

        for ei in range(e_start, elem_ptr):
            mid = int(centres[ei])
            lo, hi = mid - CORE_HW, mid + CORE_HW
            mols = lanes.overlapping(lo, hi, 2 * CORE_HW)
            if len(mols) < MIN_MOLS_COND:
                continue
            b = eff[mols]
            ok_b = np.isfinite(b)
            if ok_b.sum() < MIN_MOLS_COND:
                continue
            mols = mols[ok_b]
            b = b[ok_b]

            rel_lo = lo - pad_lo
            ve = vals[:, rel_lo : rel_lo + 2 * CORE_HW]
            acc_lane = (ve == 1).sum(axis=1)
            cal_lane = acc_lane + (ve == 2).sum(axis=1)
            ml = lanes.lane[mols]
            acc = acc_lane[ml].astype(np.float64)
            cal = cal_lane[ml].astype(np.float64)

            ok_c = cal >= MIN_CALLS
            if ok_c.sum() < MIN_MOLS_COND:
                continue
            mols = mols[ok_c].astype(np.int32)
            b = b[ok_c].astype(np.float32)
            y = (acc[ok_c] / cal[ok_c]).astype(np.float32)
            is_open = y > special.expit(OPEN_LOGIT_THR + b)
            out[ei] = (mols, y, is_open, b)
    return out


def classify_pair(ns_p: int, ns_q: int) -> str:
    if 2 <= ns_p <= 8 and 2 <= ns_q <= 8:
        return "lin_lin"
    if ns_p >= 20 and ns_q >= 20:
        return "const_const"
    if (2 <= ns_p <= 8 and ns_q >= 20) or (ns_p >= 20 and 2 <= ns_q <= 8):
        return "lin_const"
    return "other_ge2"


def jaccard_bin(j: float) -> str:
    if j == 0.0:
        return "J=0"
    if j < 0.35:
        return "0<J<0.35"
    if j < 0.70:
        return "0.35<=J<0.70"
    return "J>=0.70"


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    elems_all = pd.read_pickle(ELEMS_PKL)
    ev = elems_all[elems_all["chrom"].isin(VAL_CHROMS)].copy()

    # Build paired element table (n_sets >= 2 only, 100% excluded from b_m fit!)
    e0 = ev[ev["sample"] == "002_3"].set_index(["chrom", "elem_idx"])
    e1 = ev[ev["sample"] == "002_1"].set_index(["chrom", "elem_idx"])
    em = e0[["centre", "n_sets", "bitmask", "p_b0", "pi_mix_50"]].join(
        e1[["p_b0", "pi_mix_50"]], lsuffix="_0", rsuffix="_1", how="inner"
    ).reset_index()
    em = em[(em["n_sets"] >= 2) & em["pi_mix_50_0"].notna() & em["pi_mix_50_1"].notna()].copy()
    em["p_b0"] = 0.5 * (em["p_b0_0"] + em["p_b0_1"])
    em["pi"] = 0.5 * (em["pi_mix_50_0"] + em["pi_mix_50_1"])

    rows = []
    rng = np.random.default_rng(2026)

    for chrom in VAL_CHROMS:
        g = em[em["chrom"] == chrom].sort_values("centre").reset_index(drop=True)
        centres = g["centre"].to_numpy(dtype=np.int64)
        n_sets = g["n_sets"].to_numpy(dtype=np.int32)
        bitmask = g["bitmask"].to_numpy(dtype=np.uint32)
        pb0 = g["p_b0"].to_numpy(dtype=np.float64)
        pi = g["pi"].to_numpy(dtype=np.float64)

        print(f"[{chrom}] extracting +-150 bp core calls for {len(g):,} clean (n_sets>=2) elements...", flush=True)
        mol_0 = extract_elem_mol_core(chrom, "002_3", centres)
        mol_1 = extract_elem_mol_core(chrom, "002_1", centres)

        # Enumerate all pairs with 1000 <= dist <= 7000
        n_e = len(g)
        for i in range(n_e):
            if i not in mol_0 or i not in mol_1:
                continue
            ci = int(centres[i])
            j = i + 1
            while j < n_e and centres[j] - ci <= MAX_DIST:
                dist = int(centres[j] - ci)
                if dist >= MIN_DIST and j in mol_0 and j in mol_1:
                    # Intersect molecules in 002_3 and 002_1
                    m0i, y0i, o0i, b0i = mol_0[i]
                    m0j, y0j, o0j, _ = mol_0[j]
                    _, ix0i, ix0j = np.intersect1d(m0i, m0j, assume_unique=True, return_indices=True)

                    m1i, y1i, o1i, b1i = mol_1[i]
                    m1j, y1j, o1j, _ = mol_1[j]
                    _, ix1i, ix1j = np.intersect1d(m1i, m1j, assume_unique=True, return_indices=True)

                    n0, n1 = len(ix0i), len(ix1i)
                    n_pool = n0 + n1
                    if n0 >= MIN_MOLS_COND and n1 >= MIN_MOLS_COND and n_pool >= MIN_MOLS_POOL:
                        x0, z0, bb0 = y0i[ix0i].astype(np.float64), y0j[ix0j].astype(np.float64), b0i[ix0i].astype(np.float64)
                        x1, z1, bb1 = y1i[ix1i].astype(np.float64), y1j[ix1j].astype(np.float64), b1i[ix1i].astype(np.float64)
                        op0i, op0j = o0i[ix0i], o0j[ix0j]
                        op1i, op1j = o1i[ix1i], o1j[ix1j]

                        xp = np.concatenate([x0, x1])
                        zp = np.concatenate([z0, z1])
                        bp = np.concatenate([bb0, bb1])
                        cp = np.concatenate([np.zeros(n0), np.ones(n1)])
                        opi = np.concatenate([op0i, op1i])
                        opj = np.concatenate([op0j, op1j])

                        r_raw = float(np.corrcoef(xp, zp)[0, 1]) if xp.std() > 0 and zp.std() > 0 else math.nan
                        r_b3, p_b3 = partial_corr_cubic_b(xp, zp, bp, cp)
                        r_open, _ = partial_corr_cubic_b(opi.astype(np.float64), opj.astype(np.float64), bp, cp)
                        r_b3_0, _ = partial_corr_cubic_b(x0, z0, bb0)
                        r_b3_1, _ = partial_corr_cubic_b(x1, z1, bb1)

                        # Split-half of pooled molecules (stratified by condition!)
                        p0_idx = rng.permutation(n0)
                        p1_idx = rng.permutation(n1)
                        h1 = np.concatenate([p0_idx[: n0 // 2], n0 + p1_idx[: n1 // 2]])
                        h2 = np.concatenate([p0_idx[n0 // 2 :], n0 + p1_idx[n1 // 2 :]])
                        r1_b3, _ = partial_corr_cubic_b(xp[h1], zp[h1], bp[h1], cp[h1])
                        r2_b3, _ = partial_corr_cubic_b(xp[h2], zp[h2], bp[h2], cp[h2])

                        n11 = int((opi & opj).sum())
                        n10 = int((opi & (~opj)).sum())
                        n01 = int(((~opi) & opj).sum())
                        n00 = int(((~opi) & (~opj)).sum())

                        mi = int(bitmask[i])
                        mj = int(bitmask[j])
                        inter = (mi & mj).bit_count()
                        union = (mi | mj).bit_count()
                        jacc = inter / union if union > 0 else 0.0

                        mid = (ci + int(centres[j])) // 2
                        win_start = mid - MODEL_INPUT_LEN // 2
                        win_end = win_start + MODEL_INPUT_LEN
                        smf_start = win_start + DNA_FLANK
                        smf_end = win_end - DNA_FLANK
                        assert (ci - CORE_HW) >= smf_start and (int(centres[j]) + CORE_HW) <= smf_end

                        rows.append({
                            "pair_id": f"{chrom}:{ci}-{int(centres[j])}",
                            "chrom": chrom,
                            "p": ci,
                            "q": int(centres[j]),
                            "distance": dist,
                            "win_start": win_start,
                            "win_end": win_end,
                            "n_sets_p": int(n_sets[i]),
                            "n_sets_q": int(n_sets[j]),
                            "ptype": classify_pair(int(n_sets[i]), int(n_sets[j])),
                            "mask_p": mi,
                            "mask_q": mj,
                            "jaccard": jacc,
                            "jaccard_bin": jaccard_bin(jacc),
                            "p_b0_p": float(pb0[i]),
                            "p_b0_q": float(pb0[j]),
                            "pi_p": float(pi[i]),
                            "pi_q": float(pi[j]),
                            "n_mols_pool": n_pool,
                            "n_mols_0": n0,
                            "n_mols_1": n1,
                            "r_raw_pool": r_raw,
                            "r_b3_pool": r_b3,
                            "p_b3_pool": p_b3,
                            "r_open_b3_pool": r_open,
                            "r1_b3_pool": r1_b3,
                            "r2_b3_pool": r2_b3,
                            "r_b3_0": r_b3_0,
                            "r_b3_1": r_b3_1,
                            "n11": n11,
                            "n10": n10,
                            "n01": n01,
                            "n00": n00,
                        })
                j += 1

    df = pd.DataFrame(rows)
    # Mark a balanced sampling panel (~1,200 pairs) for fast sample-based 8 kb scoring:
    # - ALL lin_lin with J >= 0.35 (covers every high-J same-lineage pair on chr8+chr20!)
    # - Up to 400 lin_lin with 0 < J < 0.35
    # - Up to 400 lin_lin with J == 0
    # - Up to 200 lin_const and 200 const_const
    panel_idx = []
    ll = df[df["ptype"] == "lin_lin"]
    panel_idx.append(ll[ll["jaccard"] >= 0.35].index.to_numpy())
    for sub_df, cap in [
        (ll[(ll["jaccard"] > 0) & (ll["jaccard"] < 0.35)], 350),
        (ll[ll["jaccard"] == 0], 400),
        (df[df["ptype"] == "lin_const"], 200),
        (df[df["ptype"] == "const_const"], 200),
    ]:
        idx = sub_df.index.to_numpy()
        if len(idx) > cap:
            idx = np.sort(rng.choice(idx, cap, replace=False))
        panel_idx.append(idx)
    panel_set = set(np.concatenate(panel_idx).tolist())
    df["in_sample_panel"] = df.index.isin(panel_set)

    out_tsv = OUT_DIR / "pairs_val_1to7kb.tsv"
    df.to_csv(out_tsv, sep="\t", index=False)
    print(f"\nSaved {len(df):,} clean chr8+chr20 1-7 kb pairs to {out_tsv} ({time.time()-t0:.1f}s)")
    print(f"Sampling panel size: {int(df['in_sample_panel'].sum()):,} pairs")

    # Summary audit
    ok = df.dropna(subset=["r_b3_pool", "r1_b3_pool", "r2_b3_pool"])
    sh = stats.spearmanr(ok["r1_b3_pool"], ok["r2_b3_pool"]).statistic
    sh_pr = stats.pearsonr(ok["r1_b3_pool"], ok["r2_b3_pool"]).statistic
    pos_01 = (df["r_b3_pool"] > 0) & (df["p_b3_pool"] < 0.01)
    print(f"\n=== POOLED VAL (chr8 + chr20, 1-7 kb, n_sets >= 2) SUMMARY ===")
    print(f"  Total pairs: {len(df):,} (median n_mols_pool={df['n_mols_pool'].median():.0f}, positive p<0.01: {pos_01.sum():,} [{100*pos_01.mean():.1f}%])")
    print(f"  Pooled split-half reliability: Spearman={sh:.3f}, Pearson={sh_pr:.3f} (theoretical ceiling ~{math.sqrt(max(2*sh/(1+sh),0)):.3f})")
    print(f"  Pair types: {df['ptype'].value_counts().to_dict()}")

    print("\n  Lin-Lin (2<=n_sets<=8) Jaccard staircase (pooled 002_3 + 002_1):")
    ll = df[df["ptype"] == "lin_lin"]
    for lbl, sub in [
        ("J = 0 (disjoint)", ll[ll["jaccard"] == 0]),
        ("0 < J < 0.35", ll[(ll["jaccard"] > 0) & (ll["jaccard"] < 0.35)]),
        ("0.35 <= J < 0.70", ll[(ll["jaccard"] >= 0.35) & (ll["jaccard"] < 0.70)]),
        ("J >= 0.50 (same)", ll[ll["jaccard"] >= 0.50]),
        ("J >= 0.70 (high same)", ll[ll["jaccard"] >= 0.70]),
        ("Lin-Const", df[df["ptype"] == "lin_const"]),
        ("Const-Const", df[df["ptype"] == "const_const"]),
    ]:
        if len(sub) < 5:
            continue
        r = sub["r_b3_pool"].dropna().to_numpy()
        ro = sub["r_open_b3_pool"].dropna().to_numpy()
        se = float(r.std() / math.sqrt(len(r)))
        n11, n10, n01, n00 = sub["n11"].sum(), sub["n10"].sum(), sub["n01"].sum(), sub["n00"].sum()
        orv = (n11 * n00) / max(n10 * n01, 1)
        p1 = n11 / max(n11 + n10, 1)
        pa = (n11 + n01) / max(n11 + n10 + n01 + n00, 1)
        print(
            f"    {lbl:<24s} n={len(sub):5d} | r_b3={r.mean():+.4f}±{1.96*se:.4f} | "
            f"r_open={ro.mean():+.4f} | lift={p1/max(pa,1e-9):.2f}x | OR={orv:.2f} | med_dist={sub['distance'].median():.0f} bp"
        )


if __name__ == "__main__":
    main()
