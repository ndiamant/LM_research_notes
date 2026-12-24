"""Build Exp 5 pair-enriched training BED (`exp5_pairs_train_val.bed`) and
matched chr12 + chr18 training-chromosome 1-7 kb CRE-pair panel (`pairs_train1218_1to7kb.tsv`).

Design:
- Annotate all ci_n2.bed peaks across all 19 training chromosomes with 28-bit Ci_* bitmasks.
- Enumerate all 1-7 kb pairs among 2 <= n_sets <= 12 lineage peaks.
- Collect ALL Same (J >= 0.5) pairs (thinned to >= 1,000 bp midpoint spacing to prevent exact duplicate
  windows inside dense clusters) and a 1:1 distance-band-matched sample of Disjoint (J = 0) pairs.
- Write `exp5_pairs_train_val.bed`:
    * pair_active (col 5): balanced Same + Disjoint pair-centered 2,114 bp windows (train chroms only)
    * background  (col 5): all standard kept_n2_bg25_8kb_sp4096 training windows
    * val/test chroms    : exact unmodified rows from kept_n2_bg25_8kb_sp4096/kept_windows.bed
  With `data.cfg.background_fraction=0.50`, every training batch is 50% standard + 25% Same + 25% Disjoint!
- Also build `pairs_train1218_1to7kb.tsv` (exact twin of `pairs_val_1to7kb.tsv` on chr12 + chr18).
"""

from __future__ import annotations

import math
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, "/scratch/users/diamant/smfnet_condition/cre_pairs_val_8kb")
from build_cardioid_cre_pairs_val import (
    CORE_HW,
    DNA_FLANK,
    ELEMS_PKL,
    MAX_DIST,
    MIN_DIST,
    MIN_MOLS_COND,
    MIN_MOLS_POOL,
    MODEL_INPUT_LEN,
    classify_pair,
    extract_elem_mol_core,
    jaccard_bin,
    partial_corr_cubic_b,
)

OUT_DIR = Path("/scratch/users/diamant/smfnet_condition/exp5_pairs_ft")
STD_BED = Path("/scratch/users/diamant/smfnet_condition/regions_ci_v1/kept_n2_bg25_8kb_sp4096/kept_windows.bed")
CI_N2_BED = Path("/scratch/users/diamant/smfnet_condition/regions_ci_v1/ci_n2.bed")
PEAKS_DIR = Path("/scratch/users/diamant/cardioid_peaks/peaks")

TRAIN_CHROMS = {
    "chr2", "chr4", "chr5", "chr7", "chr9", "chr10", "chr11", "chr12", "chr13",
    "chr14", "chr15", "chr16", "chr17", "chr18", "chr19", "chr21", "chr22", "chrX", "chrY",
}
EVAL_TRAIN_CHROMS = ("chr12", "chr18")
WIN_HALF = 1057  # 2,114 bp BED interval matching kept_windows.bed


def annotate_ci_n2_bitmasks() -> pd.DataFrame:
    """Load ci_n2.bed on TRAIN_CHROMS and compute exact 28-bit Ci_* cluster overlap bitmask."""
    df = pd.read_csv(CI_N2_BED, sep="\t", header=None)
    df = df.iloc[:, :5].copy()
    df.columns = ["chrom", "start", "end", "name", "n_sets"]
    df = df[df["chrom"].isin(TRAIN_CHROMS)].copy()
    df["centre"] = ((df["start"] + df["end"]) // 2).astype(np.int64)
    df = df.sort_values(["chrom", "centre"]).reset_index(drop=True)

    peak_files = sorted(PEAKS_DIR.glob("Ci_*_peaks_bpnet.narrowPeak"))
    assert len(peak_files) == 28, f"Expected 28 Ci_* peak files, found {len(peak_files)}"

    # Index elements per chrom for fast vectorized overlap against each Ci_* BED
    chrom_slices = {}
    for ch, g in df.groupby("chrom", sort=False):
        idx = g.index.to_numpy()
        chrom_slices[ch] = (idx, g["start"].to_numpy(np.int64), g["end"].to_numpy(np.int64))

    bitmask = np.zeros(len(df), dtype=np.uint32)
    for k, pf in enumerate(peak_files):
        bit = np.uint32(1 << k)
        pk = pd.read_csv(pf, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "s", "e"])
        pk = pk[pk["chrom"].isin(TRAIN_CHROMS)]
        for ch, g in pk.groupby("chrom", sort=False):
            if ch not in chrom_slices:
                continue
            idx, es, ee = chrom_slices[ch]
            ps = np.sort(g["s"].to_numpy(np.int64))
            pe = g["e"].to_numpy(np.int64)[np.argsort(g["s"].to_numpy(np.int64))]
            # Merge intervals so binary search is exact
            if len(ps) == 0:
                continue
            ms, me = [ps[0]], [pe[0]]
            for a, b in zip(ps[1:], pe[1:]):
                if a <= me[-1]:
                    if b > me[-1]:
                        me[-1] = b
                else:
                    ms.append(a)
                    me.append(b)
            ms_a = np.asarray(ms, dtype=np.int64)
            me_a = np.asarray(me, dtype=np.int64)
            # An element [es, ee) overlaps some merged [ms, me) iff there is j with ms[j] < ee and me[j] > es.
            # Since merged intervals are disjoint and sorted, take j = searchsorted(ms_a, ee, 'left') - 1.
            j = np.searchsorted(ms_a, ee, side="left") - 1
            hit = (j >= 0) & (me_a[np.maximum(j, 0)] > es)
            bitmask[idx[hit]] |= bit

    df["bitmask"] = bitmask
    df["n_bits"] = [int(x).bit_count() for x in bitmask]
    return df


def thin_by_midpoint(df: pd.DataFrame, min_sep: int = 1000) -> pd.DataFrame:
    """Keep pairs greedy per chromosome with midpoint separation >= min_sep (prefer higher jaccard / 2-7kb)."""
    kept = []
    for ch, g in df.groupby("chrom", sort=False):
        g = g.sort_values(["jaccard", "in_2to7", "mid"], ascending=[False, False, True])
        chosen_mids: list[int] = []
        for row in g.itertuples(index=False):
            m = int(row.mid)
            if all(abs(m - cm) >= min_sep for cm in chosen_mids):
                chosen_mids.append(m)
                kept.append(row)
    return pd.DataFrame(kept)


def build_exp5_bed() -> None:
    t0 = time.time()
    print("=== Step 1: Annotating ci_n2.bed with 28 Ci_* bitmasks across 19 training chroms ===", flush=True)
    df = annotate_ci_n2_bitmasks()
    lin = df[df["n_bits"].between(2, 12)].sort_values(["chrom", "centre"]).reset_index(drop=True)
    print(f"Total train ci_n2={len(df):,}, lineage (2<=n_bits<=12)={len(lin):,} ({time.time()-t0:.1f}s)", flush=True)

    same_rows, disj_rows = [], []
    for ch, g in lin.groupby("chrom", sort=False):
        pos = g["centre"].to_numpy(np.int64)
        bm = g["bitmask"].to_numpy(np.uint32)
        nb = g["n_bits"].to_numpy(np.int32)
        n = len(pos)
        for i in range(n):
            pi = int(pos[i])
            mi = int(bm[i])
            j = i + 1
            while j < n and pos[j] - pi <= MAX_DIST:
                d = int(pos[j] - pi)
                if d >= MIN_DIST:
                    mj = int(bm[j])
                    inter = (mi & mj).bit_count()
                    if inter == 0:
                        disj_rows.append((ch, pi, int(pos[j]), (pi + int(pos[j])) // 2, d, 0.0, int(d >= 2000), int(nb[i]), int(nb[j])))
                    else:
                        union = (mi | mj).bit_count()
                        jac = inter / union
                        if jac >= 0.50:
                            same_rows.append((ch, pi, int(pos[j]), (pi + int(pos[j])) // 2, d, jac, int(d >= 2000), int(nb[i]), int(nb[j])))
                j += 1

    cols = ["chrom", "p", "q", "mid", "distance", "jaccard", "in_2to7", "nb_p", "nb_q"]
    same_df = pd.DataFrame(same_rows, columns=cols)
    disj_df = pd.DataFrame(disj_rows, columns=cols)
    print(f"Raw 1-7kb 2..12 pairs: Same(J>=0.5)={len(same_df):,} (2-7kb: {same_df['in_2to7'].sum():,}), Disj(J=0)={len(disj_df):,}", flush=True)

    # Thin Same pairs to >= 1,000 bp midpoint separation so dense loci aren't duplicated
    same_thin = thin_by_midpoint(same_df, min_sep=1000)
    print(f"Thinned (>=1kb mid sep) Same(J>=0.5) windows: {len(same_thin):,} (2-7kb: {same_thin['in_2to7'].sum():,}, 2..8 both: {((same_thin['nb_p']<=8)&(same_thin['nb_q']<=8)).sum():,})", flush=True)

    # Distance-band-matched 1:1 sample of Disjoint (J=0) pairs (also >= 1kb mid sep and non-overlapping Same midpoints)
    rng = np.random.default_rng(2026)
    bins = [(1000, 2000), (2000, 4000), (4000, 7001)]
    disj_picks = []
    same_mid_map = {ch: np.sort(g["mid"].to_numpy(np.int64)) for ch, g in same_thin.groupby("chrom")}
    for lo, hi in bins:
        n_want = int(((same_thin["distance"] >= lo) & (same_thin["distance"] < hi)).sum())
        cand = disj_df[(disj_df["distance"] >= lo) & (disj_df["distance"] < hi)].copy()
        # Exclude candidates whose midpoint is within 1,500 bp of a Same midpoint
        keep_mask = np.ones(len(cand), dtype=bool)
        for ch, g in cand.groupby("chrom", sort=False):
            if ch not in same_mid_map:
                continue
            sm = same_mid_map[ch]
            cm = g["mid"].to_numpy(np.int64)
            idx = np.searchsorted(sm, cm)
            d1 = np.where(idx < len(sm), np.abs(sm[np.minimum(idx, len(sm) - 1)] - cm), 10**9)
            d2 = np.where(idx > 0, np.abs(sm[np.maximum(idx - 1, 0)] - cm), 10**9)
            keep_mask[cand.index.get_indexer(g.index)] = np.minimum(d1, d2) >= 1500
        cand = cand[keep_mask].sample(frac=1.0, random_state=2026 + lo).reset_index(drop=True)
        # Thin greedily per chrom to >= 1,000 bp until we get n_want
        chosen_by_ch: dict[str, list[int]] = {}
        picked = []
        for row in cand.itertuples(index=False):
            cm_list = chosen_by_ch.setdefault(row.chrom, [])
            m = int(row.mid)
            if all(abs(m - cm) >= 1000 for cm in cm_list):
                cm_list.append(m)
                picked.append(row)
                if len(picked) >= n_want:
                    break
        disj_picks.append(pd.DataFrame(picked))
        print(f"  Band {lo}-{hi}: Same={n_want:,}, matched Disj={len(picked):,}", flush=True)

    disj_thin = pd.concat(disj_picks, ignore_index=True)
    same_thin["pair_group"] = "same"
    disj_thin["pair_group"] = "disj"
    pair_meta = pd.concat([same_thin, disj_thin], ignore_index=True)
    pair_meta.to_csv(OUT_DIR / "exp5_pair_windows_meta.tsv", sep="\t", index=False)

    # Read standard BED
    std = pd.read_csv(STD_BED, sep="\t", header=None)
    print(f"Loaded standard BED: {len(std):,} rows, cols={std.shape[1]}", flush=True)
    std_train = std[std[0].isin(TRAIN_CHROMS)].copy()
    std_other = std[~std[0].isin(TRAIN_CHROMS)].copy()

    # Build combined BED: pair_active FIRST (so setdefault keeps pair_active class), then standard train as 'background', then unmodified val/test!
    out_bed = OUT_DIR / "exp5_pairs_train_val.bed"
    n_pair_written = 0
    with open(out_bed, "w") as f:
        for row in pair_meta.itertuples(index=False):
            s = max(0, int(row.mid) - WIN_HALF)
            e = s + 2 * WIN_HALF
            f.write(f"{row.chrom}\t{s}\t{e}\t{row.pair_group}_{row.chrom}:{row.p}-{row.q}\tpair_active\n")
            n_pair_written += 1
        for row in std_train.itertuples(index=False):
            f.write(f"{row[0]}\t{int(row[1])}\t{int(row[2])}\t{row[3]}\tbackground\n")
        for row in std_other.itertuples(index=False):
            f.write(f"{row[0]}\t{int(row[1])}\t{int(row[2])}\t{row[3]}\t{row[4]}\n")

    print(f"Wrote {out_bed}: {n_pair_written:,} pair_active ({len(same_thin):,} Same + {len(disj_thin):,} Disj) + {len(std_train):,} std train (as background) + {len(std_other):,} val/test ({time.time()-t0:.1f}s)", flush=True)


def build_train1218_panel() -> None:
    """Exact twin of build_cardioid_cre_pairs_val.py on training chroms chr12 + chr18."""
    t0 = time.time()
    print("\n=== Step 2: Building matched chr12 + chr18 training-chromosome 1-7 kb CRE-pair panel ===", flush=True)
    elems_all = pd.read_pickle(ELEMS_PKL)
    ev = elems_all[elems_all["chrom"].isin(EVAL_TRAIN_CHROMS)].copy()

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

    for chrom in EVAL_TRAIN_CHROMS:
        g = em[em["chrom"] == chrom].sort_values("centre").reset_index(drop=True)
        centres = g["centre"].to_numpy(dtype=np.int64)
        n_sets = g["n_sets"].to_numpy(dtype=np.int32)
        bitmask = g["bitmask"].to_numpy(dtype=np.uint32)
        pb0 = g["p_b0"].to_numpy(dtype=np.float64)
        pi = g["pi"].to_numpy(dtype=np.float64)

        print(f"[{chrom}] extracting +-150 bp core calls for {len(g):,} clean (n_sets>=2) elements...", flush=True)
        mol_0 = extract_elem_mol_core(chrom, "002_3", centres)
        mol_1 = extract_elem_mol_core(chrom, "002_1", centres)

        n_e = len(g)
        for i in range(n_e):
            if i not in mol_0 or i not in mol_1:
                continue
            ci = int(centres[i])
            j = i + 1
            while j < n_e and centres[j] - ci <= MAX_DIST:
                dist = int(centres[j] - ci)
                if dist >= MIN_DIST and j in mol_0 and j in mol_1:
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

    out_tsv = OUT_DIR / "pairs_train1218_1to7kb.tsv"
    df.to_csv(out_tsv, sep="\t", index=False)
    ok = df.dropna(subset=["r_b3_pool", "r1_b3_pool", "r2_b3_pool"])
    sh = stats.spearmanr(ok["r1_b3_pool"], ok["r2_b3_pool"]).statistic
    print(f"Saved {len(df):,} clean chr12+chr18 1-7 kb pairs to {out_tsv} (panel={int(df['in_sample_panel'].sum()):,}, SH Sp={sh:.3f}) in {time.time()-t0:.1f}s", flush=True)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    build_exp5_bed()
    build_train1218_panel()


if __name__ == "__main__":
    main()
