"""Compute per-molecule labelling efficiency b_m on a COMMON pooled site scale across two samples.

Matches data_preparation/fiberseq/molecule_efficiency.py (logit P(m6A_{m,s}) = a_s + b_m),
except a_s is estimated from the POOLED pileup of all samples together so b_m=0 means the
exact same labelling level in both samples. Background sites exclude +/-500 bp around all
peaks in --peaks (e.g. ci_n2.bed) and active window centres in --elements.
"""

import argparse
import gzip
import os
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
from smf_net.figwig_data import MoleculeLanes

CHUNK = 1 << 18
MIN_DEPTH = 10
LOGIT_LO, LOGIT_HI, BINS = -8.0, 4.0, 96
CENTRES = LOGIT_LO + (np.arange(BINS) + 0.5) * (LOGIT_HI - LOGIT_LO) / BINS


def solve(hist: np.ndarray, m6a: np.ndarray, iters: int = 50) -> np.ndarray:
    lo = np.full(len(hist), -12.0)
    hi = np.full(len(hist), 12.0)
    for _ in range(iters):
        mid = (lo + hi) / 2
        expected = (hist / (1.0 + np.exp(-(CENTRES[None, :] + mid[:, None])))).sum(1)
        too_low = expected < m6a
        lo = np.where(too_low, mid, lo)
        hi = np.where(too_low, hi, mid)
    return (lo + hi) / 2


def load_exclusions(peaks_path: str, elements_path: str | None) -> dict[str, list[tuple[int, int]]]:
    excl: dict[str, list[tuple[int, int]]] = defaultdict(list)
    opener = gzip.open if peaks_path.endswith(".gz") else open
    with opener(peaks_path, "rt") as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.split("\t")
            excl[f[0]].append((int(f[1]), int(f[2])))
    if elements_path:
        with open(elements_path) as fh:
            for line in fh:
                f = line.split("\t")
                if len(f) >= 5 and f[4] == "active":
                    c = (int(f[1]) + int(f[2])) // 2
                    excl[f[0]].append((c, c + 1))
    return excl


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--figwig-dirs", nargs=2, required=True, help="condition 0 (father), condition 1 (proband)")
    ap.add_argument("--out-dirs", nargs=2, required=True, help="output efficiency dirs for cond 0 and cond 1")
    ap.add_argument("--peaks", required=True)
    ap.add_argument("--elements", default=None)
    ap.add_argument("--margin", type=int, default=500)
    ap.add_argument("--threads", type=int, default=6)
    ap.add_argument("chroms", nargs="+")
    args = ap.parse_args()

    for d in args.out_dirs:
        os.makedirs(d, exist_ok=True)
    excl = load_exclusions(args.peaks, args.elements)

    for chrom in args.chroms:
        t0 = time.time()
        lanes = [MoleculeLanes(Path(d) / f"{chrom}.fw") for d in args.figwig_dirs]
        L = lanes[0].chrom_length
        assert lanes[1].chrom_length == L
        n_lanes = [int(ln.lane.max()) + 1 for ln in lanes]

        background = np.ones(L, dtype=bool)
        for s, e in excl[chrom]:
            background[max(s - args.margin, 0) : e + args.margin] = False

        # Pass 1: pooled per-site intercept a_s over both samples
        a_bin = np.full(L, 255, dtype=np.uint8)
        for c0 in range(0, L, CHUNK):
            w = min(CHUNK, L - c0)
            acc = np.zeros(w, dtype=np.int32)
            called = np.zeros(w, dtype=np.int32)
            for ln, nl in zip(lanes, n_lanes):
                v = ln.reader.read(chrom, [c0], w, tracks=list(range(nl)), n_jobs=args.threads)[0]
                a = (v == 1).sum(0)
                acc += a
                called += a + (v == 2).sum(0)
            ok = called >= MIN_DEPTH
            logit = np.log((acc + 0.5) / (called - acc + 0.5))
            k = np.clip(((logit - LOGIT_LO) / (LOGIT_HI - LOGIT_LO) * BINS).astype(int), 0, BINS - 1)
            a_bin[c0 : c0 + w] = np.where(ok, k, 255)
        t1 = time.time()

        # Pass 2: per-molecule histograms against the SAME pooled a_bin
        for cond, (ln, nl, out_dir) in enumerate(zip(lanes, n_lanes, args.out_dirs)):
            n = len(ln)
            hist = np.zeros((n, BINS), dtype=np.int32)
            m6a = np.zeros(n, dtype=np.int64)
            for c0 in range(0, L, CHUNK):
                w = min(CHUNK, L - c0)
                lo = np.searchsorted(ln.start, c0 - ln.max_length)
                hi = np.searchsorted(ln.start, c0 + w)
                idx = np.arange(lo, hi)
                idx = idx[ln.end[idx] > c0]
                if len(idx) == 0:
                    continue
                v = ln.reader.read(chrom, [c0], w, tracks=list(range(nl)), n_jobs=args.threads)[0]
                bg = background[c0 : c0 + w]
                ab = a_bin[c0 : c0 + w]
                for i in idx:
                    a, z = max(ln.start[i], c0) - c0, min(ln.end[i], c0 + w) - c0
                    seg = v[ln.lane[i], a:z]
                    use = (seg > 0) & bg[a:z] & (ab[a:z] != 255)
                    if use.any():
                        hist[i] += np.bincount(ab[a:z][use], minlength=BINS)
                        m6a[i] += int((seg[use] == 1).sum())
            n_sites = hist.sum(1)
            b = np.full(n, np.nan, dtype=np.float32)
            fit = n_sites >= 500
            b[fit] = solve(hist[fit].astype(float), m6a[fit])
            with np.errstate(invalid="ignore", divide="ignore"):
                rate = (m6a / n_sites).astype(np.float32)
            np.savez(
                Path(out_dir) / f"{chrom}.efficiency.npz",
                efficiency=b,
                background_sites=n_sites.astype(np.int32),
                background_m6a=m6a.astype(np.int32),
                background_rate=rate,
            )
            print(
                f"{chrom} cond{cond}: {n:,} mols, {fit.sum():,} fitted ({fit.mean():.1%}), "
                f"b med={np.nanmedian(b):+.3f} IQR=[{np.nanpercentile(b, 25):+.3f},{np.nanpercentile(b, 75):+.3f}], "
                f"bg_rate med={np.nanmedian(rate):.4f}",
                flush=True,
            )
        print(f"{chrom}: pass1={t1 - t0:.1f}s, pass2={time.time() - t1:.1f}s", flush=True)


if __name__ == "__main__":
    main()
