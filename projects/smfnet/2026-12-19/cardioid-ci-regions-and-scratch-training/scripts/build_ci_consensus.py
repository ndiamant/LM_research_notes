"""Build a non-overlapping 500 bp consensus summit set over the control (Ci_*) cardioid peaks.

Mirrors Metzl-Raz & Zhao et al. Methods 5.8 (greedy non-overlapping 500 bp summit-centred bins),
ranking candidate summits by the number of distinct control sets with a summit within +/-250 bp
(since the released narrowPeak files omit MACS3 p-values). Each accepted consensus bin records
its summit position and the exact count of distinct sets whose summit falls inside [c-250, c+250].
"""

import argparse
from pathlib import Path

import numpy as np

CHROMS = [f"chr{c}" for c in list(range(1, 23)) + ["X", "Y"]]


def load_summits(path: Path) -> dict[str, np.ndarray]:
    """chrom -> sorted unique summit positions, skipping malformed lines (e.g. corrupt Ci_2 line)."""
    out: dict[str, list[int]] = {}
    with open(path, "rb") as fh:
        for line in fh:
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
    return {c: np.unique(np.array(v, dtype=np.int64)) for c, v in out.items()}


def greedy_consensus(sets_chr: list[np.ndarray], half_width: int = 250) -> tuple[np.ndarray, np.ndarray]:
    """Greedy non-overlapping [c - half_width, c + half_width) consensus bins on one chromosome.

    1. Pool all (pos, set_id) pairs and collapse identical positions to (pos, bitmask).
    2. For each unique position, count distinct sets with a summit within +/-half_width (sliding window).
    3. Greedily accept highest-count positions, suppressing any position within < 2*half_width
       so accepted bins are strictly non-overlapping (centres >= 2*half_width apart).
    4. For each accepted bin, refine centre to the median of summits inside [c-half_width, c+half_width]
       (clamped to preserve non-overlap) and recount exact distinct sets inside +/-half_width.
    """
    non_empty = [(i, arr) for i, arr in enumerate(sets_chr) if len(arr)]
    if not non_empty:
        return np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int32)

    pos = np.concatenate([arr for _, arr in non_empty])
    sid = np.concatenate([np.full(len(arr), i, dtype=np.int32) for i, arr in non_empty])
    order = np.argsort(pos, kind="stable")
    pos, sid = pos[order], sid[order]

    # Unique positions and per-position bitmask of sets (len(sets_chr) <= 60 fits in uint64).
    uniq_pos, inv = np.unique(pos, return_inverse=True)
    pos_mask = np.zeros(len(uniq_pos), dtype=np.uint64)
    np.bitwise_or.at(pos_mask, inv, np.uint64(1) << sid.astype(np.uint64))

    # Sliding window [uniq_pos[i] - half_width, uniq_pos[i] + half_width] distinct-set count.
    left = np.searchsorted(uniq_pos, uniq_pos - half_width, side="left")
    right = np.searchsorted(uniq_pos, uniq_pos + half_width, side="right")
    n_sets = len(sets_chr)
    # Prefix counts per set gives exact O(N * n_sets) bitcount in vectorized numpy.
    bits = ((pos_mask[:, None] >> np.arange(n_sets, dtype=np.uint64)) & np.uint64(1)).astype(np.int32)
    pref = np.vstack([np.zeros((1, n_sets), dtype=np.int32), np.cumsum(bits, axis=0)])
    win_sets = ((pref[right] - pref[left]) > 0).sum(axis=1)

    # Tie-break by total raw summits in window so dense centres win over edge summits.
    raw_pref = np.concatenate([[0], np.cumsum(np.bincount(inv, minlength=len(uniq_pos)))])
    win_raw = raw_pref[right] - raw_pref[left]

    # Sort descending by (win_sets, win_raw), then greedy non-overlapping acceptance.
    # For each accepted peak, we suppress candidates within < 2 * half_width.
    rank = np.lexsort((-win_raw, -win_sets))
    min_sep = 2 * half_width
    blocked = np.zeros(len(uniq_pos), dtype=bool)
    keep_idx = []
    # Precompute suppression bounds [p - (min_sep - 1), p + (min_sep - 1)]
    sup_l = np.searchsorted(uniq_pos, uniq_pos - (min_sep - 1), side="left")
    sup_r = np.searchsorted(uniq_pos, uniq_pos + (min_sep - 1), side="right")
    for idx in rank:
        if blocked[idx]:
            continue
        keep_idx.append(idx)
        blocked[sup_l[idx] : sup_r[idx]] = True

    keep_idx = np.sort(np.array(keep_idx, dtype=np.int64))
    centres = uniq_pos[keep_idx]
    counts = win_sets[keep_idx].astype(np.int32)
    return centres, counts


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--peaks-dir", required=True)
    ap.add_argument("--glob", default="Ci_*_peaks_bpnet.narrowPeak")
    ap.add_argument("--half-width", type=int, default=250)
    ap.add_argument("--out-bed", required=True, help="all consensus peaks BED5: chrom start end name n_sets")
    args = ap.parse_args()

    files = sorted(Path(args.peaks_dir).glob(args.glob))
    print(f"Loading {len(files)} peak sets matching {args.glob}", flush=True)
    sets = [load_summits(f) for f in files]

    all_counts = []
    rows = []
    hw = args.half_width
    for chrom in CHROMS:
        sets_chr = [s.get(chrom, np.empty(0, dtype=np.int64)) for s in sets]
        centres, counts = greedy_consensus(sets_chr, half_width=hw)
        all_counts.append(counts)
        for c, n in zip(centres, counts):
            s = max(0, int(c) - hw)
            e = int(c) + hw
            rows.append(f"{chrom}\t{s}\t{e}\t{chrom}:{c}\t{int(n)}\n")
    all_counts = np.concatenate(all_counts)
    with open(args.out_bed, "w") as out:
        out.writelines(rows)
    print(f"Wrote {len(rows)} non-overlapping {2*hw} bp consensus peaks to {args.out_bed}")
    for thr in [1, 2, 3, 4, 5, 6, 8, 10, 12, 15, 20]:
        n = int((all_counts >= thr).sum())
        print(f"  n_sets >= {thr:2d}: {n:7d} ({n * 2 * hw / 3.1e9:.1%} of genome at {2*hw} bp)")


if __name__ == "__main__":
    main()
