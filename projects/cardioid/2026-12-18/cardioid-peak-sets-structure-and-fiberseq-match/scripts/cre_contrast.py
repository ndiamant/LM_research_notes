"""How different two conditions' Fiber-seq accessibility is at CREs (2026-12-16).

For each CRE (BED; narrowPeak summits if column 10 is an offset, else interval centres; columns
from the 4th on are carried to the output's annot column, joined by |) and
each condition (one lane-packed figwig directory per condition), the molecules covering
all of the core window (summit +/- --core bp):

- per-molecule accessible fraction of the core's A/T calls: mean and variance over
  molecules per condition, the difference d = mean_1 - mean_0 and z = d / SE with
  SE^2 = var_0 / n_0 + var_1 / n_1 (molecules as the unit, so molecule-to-molecule
  heterogeneity is in the noise);
- the same molecules' m6A rate in flanks 1-3 kb either side of the summit (labelling
  and background, not the CRE), to tell a global labelling difference from CRE contrast;
- a cross-validated per-site log-likelihood gain (nats) of condition-specific over pooled
  per-site accessibility rates: molecules of each condition split in two halves, rates fit
  on one (add-0.5 smoothing) and scored on the other, both ways. Positive: the label tells
  something about a read at this CRE beyond the pooled profile; the data-level analogue of
  the model's val loss_uncond - loss. Computed for the core and, as a technical baseline,
  for the flanks; perm_core_cv_gain is the core gain with condition labels permuted
  among the CRE's molecules, its null (the halving makes it negative on average).

Writes one TSV row per CRE with enough molecules in both conditions; summarise with
summarize_contrast.py. Run in the SMFNet pixi env with PYTHONPATH=<SMFNet_condition>/src.
"""

import argparse
import gzip
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from pyfaidx import Fasta

from pathlib import Path

from smf_net.figwig_data import MoleculeLanes

FLANK_IN, FLANK_OUT = 1000, 3000


def read_cres(path, chroms):
    opener = gzip.open if path.endswith(".gz") else open
    cres = {}
    with opener(path, "rt") as handle:
        for line in handle:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            chrom, start, end = f[0], int(f[1]), int(f[2])
            if chrom not in chroms:
                continue
            narrow = len(f) > 9 and f[9].isdigit()
            summit = start + int(f[9]) if narrow else (start + end) // 2
            annot = "." if narrow or len(f) < 4 else "|".join(f[3:])
            cres.setdefault(chrom, {}).setdefault(summit, annot)
    return {c: sorted(d.items()) for c, d in cres.items()}


def cv_gain(calls0, calls1, rng):
    """Cross-validated log-likelihood gain (nats, total) and calls scored, of per-site
    rates per condition over pooled rates. calls: (molecules, sites) in {-1, 0, 1}, 1 =
    accessible here."""
    halves = []
    for calls in (calls0, calls1):
        order = rng.permutation(len(calls))
        halves.append((calls[order[::2]], calls[order[1::2]]))
    gain, scored = 0.0, 0
    for fit, test in ((0, 1), (1, 0)):
        counts = []
        for c in range(2):
            x = halves[c][fit]
            counts.append(((x == 1).sum(0), (x != -1).sum(0)))
        pooled = (counts[0][0] + counts[1][0] + 0.5) / (counts[0][1] + counts[1][1] + 1.0)
        for c in range(2):
            p = (counts[c][0] + 0.5) / (counts[c][1] + 1.0)
            x = halves[c][test]
            acc, obs = (x == 1).sum(0), (x != -1).sum(0)
            ll = lambda q: acc * np.log(q) + (obs - acc) * np.log1p(-q)  # noqa: E731
            gain += float((ll(p) - ll(pooled)).sum())
            scored += int(obs.sum())
    return gain, scored


def chrom_rows(args_tuple):
    chrom, summits, dirs, fasta_path, core, min_molecules, seed = args_tuple
    lanes = [MoleculeLanes(Path(d) / f"{chrom}.fw") for d in dirs]
    seq = str(Fasta(fasta_path, as_raw=True)[chrom][:]).upper()
    rng = np.random.default_rng([seed, int.from_bytes(chrom.encode(), "little") % 2**31])
    rows = []
    for summit, annot in summits:
        lo, hi = summit - FLANK_OUT, summit + FLANK_OUT
        if lo < 0 or hi > lanes[0].chrom_length:
            continue
        window = np.frombuffer(seq[lo:hi].encode(), dtype=np.uint8)
        at = (window == ord("A")) | (window == ord("T"))
        offset = np.arange(lo, hi) - summit
        core_sites = at & (np.abs(offset) <= core)
        flank_sites = at & (np.abs(offset) >= FLANK_IN)
        per_cond = []
        for chrom_lanes in lanes:
            mols = chrom_lanes.overlapping(summit - core, summit + core + 1, 2 * core + 1)
            if len(mols) < min_molecules:
                break
            calls = chrom_lanes.calls(mols, lo, hi - lo).numpy()  # 1 protected, 0 accessible
            calls = np.where(calls == -1, -1, 1 - calls)  # 1 accessible
            per_cond.append(calls)
        if len(per_cond) < 2:
            continue
        row = [chrom, summit, annot]
        fractions = []
        if any(((calls[:, core_sites] != -1).sum(1) > 0).sum() < min_molecules for calls in per_cond):
            continue  # too few molecules with a call in the core
        for calls in per_cond:
            c = calls[:, core_sites]
            obs = (c != -1).sum(1)
            frac = (c == 1).sum(1)[obs > 0] / obs[obs > 0]
            f = calls[:, flank_sites]
            flank_rate = (f == 1).sum() / max((f != -1).sum(), 1)
            fractions.append(frac)
            row += [len(frac), frac.mean(), frac.var(ddof=1), flank_rate]
        se = np.sqrt(fractions[0].var(ddof=1) / len(fractions[0]) + fractions[1].var(ddof=1) / len(fractions[1]))
        d = fractions[1].mean() - fractions[0].mean()
        row += [d, d / se if se > 0 else np.nan]
        for sites in (core_sites, flank_sites):
            gain, scored = cv_gain(per_cond[0][:, sites], per_cond[1][:, sites], rng)
            row += [gain, scored]
        # Null for the core gain: the same molecules with condition labels permuted.
        pooled = np.concatenate([per_cond[0][:, core_sites], per_cond[1][:, core_sites]])
        order = rng.permutation(len(pooled))
        n0 = len(per_cond[0])
        row.append(cv_gain(pooled[order[:n0]], pooled[order[n0:]], rng)[0])
        rows.append(row)
    return rows


HEADER = [
    "chrom", "summit", "annot",
    "n0", "mean0", "var0", "flank_rate0",
    "n1", "mean1", "var1", "flank_rate1",
    "diff", "z",
    "core_cv_gain", "core_calls", "flank_cv_gain", "flank_calls", "perm_core_cv_gain",
]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cres", required=True)
    ap.add_argument("--figwig-dirs", nargs=2, required=True, help="condition 0, condition 1")
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--chroms", nargs="+", required=True)
    ap.add_argument("--core", type=int, default=150, help="half-width of the CRE core (bp)")
    ap.add_argument("--min-molecules", type=int, default=10, help="per condition")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    cres = read_cres(args.cres, set(args.chroms))
    jobs = [
        (c, cres[c], args.figwig_dirs, args.fasta, args.core, args.min_molecules, args.seed)
        for c in args.chroms
        if c in cres
    ]
    with ProcessPoolExecutor(args.workers) as pool, open(args.out, "w") as out:
        out.write(f"# cres={args.cres} dirs={args.figwig_dirs} core={args.core} "
                  f"min_molecules={args.min_molecules} seed={args.seed}\n")
        out.write("\t".join(HEADER) + "\n")
        for rows in pool.map(chrom_rows, jobs):
            for row in rows:
                out.write("\t".join(f"{v:.6g}" if isinstance(v, float) else str(v) for v in row) + "\n")


if __name__ == "__main__":
    main()
