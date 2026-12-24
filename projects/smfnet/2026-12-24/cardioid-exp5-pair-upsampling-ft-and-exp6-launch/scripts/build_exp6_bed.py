"""Build Exp 6 from-scratch 8 kb pair-enriched training BED (`exp6_pairs_enriched_train_val.bed`).

Goal: Bake balanced co-lineage pair enrichment into a 25-epoch from-scratch 8 kb run while
keeping locus repeat rate low (~3x relative to standard windows) so the model learns
generalizable sequence-based 2-7 kb coupling without memorizing individual loci:
  - pair_active (col 5): ~14,500-15,000 unique pair-centered 2,114 bp windows on 19 train chroms:
      * ALL thinned Same (J >= 0.50) 1-7 kb 2..12 lineage pairs (~2,879)
      * Thinned Mid (0.15 <= J < 0.50) 1-7 kb 2..12 lineage pairs (up to ~4,500, prioritizing higher J & 2-7 kb)
      * Distance-band-matched 1:1 Disjoint (J = 0) 1-7 kb 2..12 lineage pairs (~7,379)
  - background (col 5): all 181,578 standard kept_n2_bg25_8kb_sp4096 training windows
  - val/test chroms: exact unmodified rows from kept_n2_bg25_8kb_sp4096/kept_windows.bed

With data.cfg.background_fraction=0.80, region_length=12288 (+-1,536 bp jitter),
limit_train_batches=5616, max_epochs=25 (140,400 steps, step-matched to Exp 4 ep 24):
  - 80% standard kept_n2_bg25_8kb_sp4096 (~20 passes/window)
  - 20% balanced pair_active (~60 passes/window -> ~10% co-lineage Same+Mid, ~10% Disjoint!)
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, "/scratch/users/diamant/smfnet_condition/exp5_pairs_ft")
from build_exp5_data import (
    MAX_DIST,
    MIN_DIST,
    STD_BED,
    TRAIN_CHROMS,
    WIN_HALF,
    annotate_ci_n2_bitmasks,
    thin_by_midpoint,
)

OUT_DIR = Path("/scratch/users/diamant/smfnet_condition/exp6_8kb_pairs_scratch")


def exclude_near_mids(cand: pd.DataFrame, excl_map: dict[str, np.ndarray], min_dist: int = 1500) -> pd.DataFrame:
    keep_mask = np.ones(len(cand), dtype=bool)
    for ch, g in cand.groupby("chrom", sort=False):
        if ch not in excl_map:
            continue
        sm = excl_map[ch]
        cm = g["mid"].to_numpy(np.int64)
        idx = np.searchsorted(sm, cm)
        d1 = np.where(idx < len(sm), np.abs(sm[np.minimum(idx, len(sm) - 1)] - cm), 10**9)
        d2 = np.where(idx > 0, np.abs(sm[np.maximum(idx - 1, 0)] - cm), 10**9)
        keep_mask[cand.index.get_indexer(g.index)] = np.minimum(d1, d2) >= min_dist
    return cand[keep_mask]


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    df = annotate_ci_n2_bitmasks()
    lin = df[df["n_bits"].between(2, 12)].sort_values(["chrom", "centre"]).reset_index(drop=True)

    same_rows, mid_rows, disj_rows = [], [], []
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
                    mid_pos = (pi + int(pos[j])) // 2
                    row = (ch, pi, int(pos[j]), mid_pos, d, 0.0, int(d >= 2000), int(nb[i]), int(nb[j]))
                    if inter == 0:
                        disj_rows.append(row)
                    else:
                        union = (mi | mj).bit_count()
                        jac = inter / union
                        if jac >= 0.50:
                            same_rows.append((ch, pi, int(pos[j]), mid_pos, d, jac, int(d >= 2000), int(nb[i]), int(nb[j])))
                        elif jac >= 0.15:
                            mid_rows.append((ch, pi, int(pos[j]), mid_pos, d, jac, int(d >= 2000), int(nb[i]), int(nb[j])))
                j += 1

    cols = ["chrom", "p", "q", "mid", "distance", "jaccard", "in_2to7", "nb_p", "nb_q"]
    same_df = pd.DataFrame(same_rows, columns=cols)
    mid_df = pd.DataFrame(mid_rows, columns=cols)
    disj_df = pd.DataFrame(disj_rows, columns=cols)

    same_thin = thin_by_midpoint(same_df, min_sep=1000)
    same_map = {ch: np.sort(g["mid"].to_numpy(np.int64)) for ch, g in same_thin.groupby("chrom")}

    # Exclude Mid candidates within 1,500 bp of Same, then thin to >= 1,000 bp and cap at 4,500 (prioritizing higher J & 2-7kb)
    mid_clean = exclude_near_mids(mid_df, same_map, min_dist=1500)
    mid_thin = thin_by_midpoint(mid_clean, min_sep=1000)
    if len(mid_thin) > 4500:
        mid_thin = mid_thin.sort_values(["in_2to7", "jaccard"], ascending=[False, False]).head(4500).reset_index(drop=True)

    same_thin["pair_group"] = "same"
    mid_thin["pair_group"] = "mid"
    colin = pd.concat([same_thin, mid_thin], ignore_index=True)
    colin_map = {ch: np.sort(g["mid"].to_numpy(np.int64)) for ch, g in colin.groupby("chrom")}

    # Distance-band-matched 1:1 Disjoint (J=0) against Same + Mid
    bins = [(1000, 2000), (2000, 4000), (4000, 7001)]
    disj_clean = exclude_near_mids(disj_df, colin_map, min_dist=1500)
    disj_picks = []
    for lo, hi in bins:
        n_want = int(((colin["distance"] >= lo) & (colin["distance"] < hi)).sum())
        cand = disj_clean[(disj_clean["distance"] >= lo) & (disj_clean["distance"] < hi)].sample(frac=1.0, random_state=2026 + lo)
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
        print(f"  Band {lo}-{hi}: CoLin(Same+Mid)={n_want:,}, matched Disj={len(picked):,}", flush=True)

    disj_thin = pd.concat(disj_picks, ignore_index=True)
    disj_thin["pair_group"] = "disj"
    pair_meta = pd.concat([colin, disj_thin], ignore_index=True)
    pair_meta.to_csv(OUT_DIR / "exp6_pair_windows_meta.tsv", sep="\t", index=False)

    std = pd.read_csv(STD_BED, sep="\t", header=None)
    std_train = std[std[0].isin(TRAIN_CHROMS)].copy()
    std_other = std[~std[0].isin(TRAIN_CHROMS)].copy()

    out_bed = OUT_DIR / "exp6_pairs_enriched_train_val.bed"
    with open(out_bed, "w") as f:
        for row in pair_meta.itertuples(index=False):
            s = max(0, int(row.mid) - WIN_HALF)
            e = s + 2 * WIN_HALF
            f.write(f"{row.chrom}\t{s}\t{e}\t{row.pair_group}_{row.chrom}:{row.p}-{row.q}\tpair_active\n")
        for row in std_train.itertuples(index=False):
            f.write(f"{row[0]}\t{int(row[1])}\t{int(row[2])}\t{row[3]}\tbackground\n")
        for row in std_other.itertuples(index=False):
            f.write(f"{row[0]}\t{int(row[1])}\t{int(row[2])}\t{row[3]}\t{row[4]}\n")

    print(
        f"Wrote {out_bed}: {len(pair_meta):,} pair_active "
        f"({len(same_thin):,} Same + {len(mid_thin):,} Mid + {len(disj_thin):,} Disj) + "
        f"{len(std_train):,} std train (as background) + {len(std_other):,} val/test ({time.time()-t0:.1f}s)",
        flush=True,
    )


if __name__ == "__main__":
    main()
