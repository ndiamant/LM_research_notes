"""Build label-free multi-CRE pair-enriched BED for GM12878 16 kb training (exact cardioid recipe):
  - Train chroms (chr2,4,5,7,9-19,21,22,X):
      * All standard GM12878/kept_windows.bed rows relabelled 'background' (50% batch share).
      * Label-free multi-CRE windows ('pair_active', 50% batch share) covering 100% of
        1.5-13.5 kb active cCRE pairs from active_ccre_pm100.bed via greedy cover (avoiding
        15x duplication of dense promoter clusters), filtered for >=32 molecules covering
        >=75% of the centered 16,384 bp SMF window.
  - Val (chr8, chr20) & Test (chr1, chr3, chr6): UNMODIFIED exact rows from kept_windows.bed!
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from pyfaidx import Fasta

from smf_net.figwig_data import MoleculeLanes

GM_DIR = Path("/scratch/users/diamant/fiberseq/GM12878")
OUT_DIR = Path("/scratch/users/diamant/smfnet_figwig/gm12878_cardioid_recipe")
OUT_DIR.mkdir(parents=True, exist_ok=True)
FASTA = "/scratch/groups/btrippe/ndiamant/reference/hg38.fa"

TRAIN_CHROMS = [
    "chr2", "chr4", "chr5", "chr7", "chr9", "chr10", "chr11", "chr12", "chr13",
    "chr14", "chr15", "chr16", "chr17", "chr18", "chr19", "chr21", "chr22", "chrX",
]
SMF_WIDTH = 16384
REGION_LEN = 24576
HALF_REG = REGION_LEN // 2
HALF_SMF = SMF_WIDTH // 2
MIN_DIST = 1500
MAX_DIST = 13500
MIN_SPAN = 32
MIN_FRAC = 0.75


def main() -> None:
    fasta = Fasta(FASTA, as_raw=True, sequence_always_upper=True)
    ccre = pd.read_csv(GM_DIR / "active_ccre_pm100.bed", sep="\t", header=None, names=["chrom", "start", "end"])
    ccre["mid"] = ((ccre["start"] + ccre["end"]) // 2).astype(np.int64)

    pair_rows = []
    total_pairs = 0
    total_covered = 0

    for chrom in TRAIN_CHROMS:
        chrom_len = len(fasta[chrom])
        sub = ccre[ccre["chrom"] == chrom].sort_values("mid")["mid"].to_numpy()
        if len(sub) < 2:
            continue
        # Find all 1.5-13.5 kb pairs
        pairs = []
        j_start = 0
        for i in range(len(sub)):
            p = int(sub[i])
            while j_start < len(sub) and sub[j_start] < p + MIN_DIST:
                j_start += 1
            j = j_start
            while j < len(sub) and sub[j] - p <= MAX_DIST:
                pairs.append((p, int(sub[j])))
                j += 1
        total_pairs += len(pairs)
        if not pairs:
            continue

        # Greedy cover: pick pair midpoints at least 4,000 bp apart so each multi-CRE locus
        # gets clean coverage (keeping both CREs well inside the 16,384 bp window even under +-3 kb jitter).
        # Specifically: sort pairs by midpoint; greedily add a window centered on the pair if not already
        # covered within [win_smf_lo + 1500, win_smf_hi - 1500] by an accepted window!
        lanes = MoleculeLanes(GM_DIR / "figwig" / f"{chrom}.fw")
        eff_npz = np.load(GM_DIR / "efficiency" / f"{chrom}.efficiency.npz")
        rate_ok = eff_npz["background_rate"] >= 0.02

        min_cov = int(SMF_WIDTH * MIN_FRAC)
        accepted_mids: list[int] = []
        covered = 0
        for p, q in pairs:
            # Check if an already-accepted window holds both p and q within central 13,384 bp (+-6,692 bp)
            if accepted_mids and (p >= accepted_mids[-1] - 6692) and (q <= accepted_mids[-1] + 6692):
                covered += 1
                continue
            mid = (p + q) // 2
            if mid - HALF_REG < 0 or mid + HALF_REG > chrom_len:
                continue
            smf_lo = mid - HALF_SMF
            smf_hi = mid + HALF_SMF
            mols = lanes.overlapping(smf_lo, smf_hi, min_cov)
            if len(mols) < MIN_SPAN:
                continue
            # Also verify >=32 molecules survive min_molecule_rate=0.02!
            if int(rate_ok[mols].sum()) < MIN_SPAN:
                continue
            accepted_mids.append(mid)
            covered += 1
            pair_rows.append(
                (chrom, mid - HALF_REG, mid + HALF_REG, f"{chrom}:{mid-HALF_REG+1}-{mid+HALF_REG}", "pair_active", 0.5)
            )
        total_covered += covered
        print(f"  {chrom:5s}: {len(pairs):5d} active cCRE pairs (1.5-13.5 kb) -> {len(accepted_mids):4d} pair_active windows ({covered}/{len(pairs)} covered)")

    # Combine with kept_windows.bed (train relabelled 'background', val/test untouched!)
    kw = pd.read_csv(GM_DIR / "kept_windows.bed", sep="\t", header=None, names=["chrom", "start", "end", "name", "rtype", "score"])
    is_train = kw["chrom"].isin(TRAIN_CHROMS)
    kw_train = kw[is_train].copy()
    kw_train["rtype"] = "background"
    kw_valtest = kw[~is_train].copy()

    pair_df = pd.DataFrame(pair_rows, columns=["chrom", "start", "end", "name", "rtype", "score"])
    out_df = pd.concat([kw_train, pair_df, kw_valtest], ignore_index=True)
    out_path = OUT_DIR / "gm12878_pairs50_16kb_train_val.bed"
    out_df.to_csv(out_path, sep="\t", header=False, index=False)

    print(f"\n=== SUMMARY ===")
    print(f"Total 1.5-13.5 kb active cCRE pairs on 18 train chroms: {total_pairs:,} ({total_covered:,} covered = {100*total_covered/max(total_pairs,1):.1f}%)")
    print(f"Train standard ('background', 50% batch share): {len(kw_train):,}")
    print(f"Train multi-CRE ('pair_active', 50% batch share): {len(pair_df):,}")
    print(f"Val/Test untouched from kept_windows.bed: {len(kw_valtest):,} (val chr8+20={(kw_valtest['chrom'].isin(['chr8','chr20'])).sum():,})")
    print(f"Wrote: {out_path}")


if __name__ == "__main__":
    main()
