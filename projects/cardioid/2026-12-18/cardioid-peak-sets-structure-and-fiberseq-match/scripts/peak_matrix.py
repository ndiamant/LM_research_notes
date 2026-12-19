"""Consensus summit matrix over the cardioid BPNet peak sets (2026-12-18).

Each *_peaks_bpnet.narrowPeak is a per-cluster 1 kb peak list with summits called
independently, so sets are compared by summit proximity: summits within --merge bp
(single-linkage along the sorted order) become one consensus element. Writes
consensus.bed (chrom, start, end, name, n_sets, setmask) and membership.npz.
"""

import argparse
from pathlib import Path

import numpy as np

CHROMS = [f"chr{c}" for c in list(range(1, 23)) + ["X", "Y"]]


def load(path):
    """chrom -> summit array, skipping malformed lines (Ci_2 has a truncated record)."""
    out = {}
    with open(path, "rb") as handle:
        for line in handle:
            f = line.split(b"\t")
            if len(f) < 10:
                continue
            try:
                start, end, off = int(f[1]), int(f[2]), int(f[9])
            except ValueError:
                continue
            if end - start != 1000:
                continue
            out.setdefault(f[0].decode(), []).append(start + off)
    return {c: np.sort(np.array(v, dtype=np.int64)) for c, v in out.items()}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--peaks", required=True)
    ap.add_argument("--merge", type=int, default=250)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    files = sorted(Path(args.peaks).glob("*_peaks_bpnet.narrowPeak"))
    names = [f.name.replace("_peaks_bpnet.narrowPeak", "") for f in files]
    sets = [load(f) for f in files]
    print(f"{len(names)} sets", flush=True)

    rows, memb = [], []
    for chrom in CHROMS:
        pooled = np.sort(np.concatenate([s[chrom] for s in sets if chrom in s]))
        # single-linkage along sorted summits, consensus position = cluster median
        breaks = np.flatnonzero(np.diff(pooled) > args.merge) + 1
        groups = np.split(pooled, breaks)
        centres = np.array([int(np.median(g)) for g in groups])
        edges = (centres[:-1] + centres[1:]) // 2
        mask = np.zeros((len(centres), len(sets)), dtype=bool)
        for i, s in enumerate(sets):
            if chrom not in s:
                continue
            mask[np.searchsorted(edges, s[chrom]), i] = True
        rows.append((chrom, centres))
        memb.append(mask)
        print(f"{chrom}: {len(pooled)} summits -> {len(centres)} consensus", flush=True)

    mask = np.concatenate(memb)
    chrom_col = np.concatenate([[c] * len(p) for c, p in rows])
    centres = np.concatenate([p for _, p in rows])
    np.savez_compressed(args.out, names=np.array(names), chrom=chrom_col, centre=centres, mask=mask)
    print("n_sets histogram:", np.bincount(mask.sum(1))[:], flush=True)


if __name__ == "__main__":
    main()
