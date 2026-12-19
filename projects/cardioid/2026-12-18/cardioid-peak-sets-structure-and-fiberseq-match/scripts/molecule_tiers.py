"""Are low-tier cardioid peaks open in a minority of molecules? (2026-12-18)

For peaks grouped by how many of the 59 cluster peak sets contain them, pools the
per-molecule accessible fraction over the core (summit +/- core bp) and compares it
with a null built from the same molecule's flanks (1-3 kb) over an equally sized
random subset of A/T sites, which matches both the library's labelling rate and the
sampling noise of a short core. A minority-open state shows as a heavy right tail
of the core distribution over the null, not as a shift of the mean.
"""

import argparse
from collections import defaultdict

import numpy as np
from pyfaidx import Fasta

from pathlib import Path

from smf_net.figwig_data import MoleculeLanes

FLANK_IN, FLANK_OUT = 1000, 3000
EDGES = np.array([0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.7, 1.01])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--regions", required=True, help="BED: chrom start end sets n_sets")
    ap.add_argument("--figwig-dir", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--core", type=int, default=150)
    ap.add_argument("--max-per-tier", type=int, default=4000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--tiers", default="1,2,5,10,20,35,50", help="lower bounds on n_sets")
    args = ap.parse_args()

    edges = [int(x) for x in args.tiers.split(",")]
    labels = [f"{a}-{b}" if a != b else f"{a}" for a, b in zip(edges, [e - 1 for e in edges[1:]] + [59])]

    def tier(n):
        return labels[max(i for i, e in enumerate(edges) if n >= e)]

    by_tier = defaultdict(list)
    for line in open(args.regions):
        f = line.split("\t")
        if f[0] != args.chrom:
            continue
        by_tier[tier(int(f[4]))].append((int(f[1]) + int(f[2])) // 2)
    rng = np.random.default_rng(args.seed)
    lanes = MoleculeLanes(Path(args.figwig_dir) / f"{args.chrom}.fw")
    seq = str(Fasta(args.fasta, as_raw=True)[args.chrom][:]).upper()

    print(f"{'tier':>7} {'peaks':>6} {'mols':>8}  {'mean core':>9} {'mean null':>9}   "
          + " ".join(f"{EDGES[i]:.1f}-{EDGES[i+1]:.1f}" for i in range(len(EDGES) - 1)))
    for name in labels:
        summits = np.array(by_tier.get(name, []))
        if not len(summits):
            continue
        if len(summits) > args.max_per_tier:
            summits = rng.choice(summits, args.max_per_tier, replace=False)
        core_fracs, null_fracs, npeaks = [], [], 0
        for summit in summits:
            lo, hi = summit - FLANK_OUT, summit + FLANK_OUT
            if lo < 0 or hi > lanes.chrom_length:
                continue
            window = np.frombuffer(seq[lo:hi].encode(), dtype=np.uint8)
            at = (window == ord("A")) | (window == ord("T"))
            off = np.arange(lo, hi) - summit
            core_sites = np.flatnonzero(at & (np.abs(off) <= args.core))
            flank_sites = np.flatnonzero(at & (np.abs(off) >= FLANK_IN))
            mols = lanes.overlapping(summit - args.core, summit + args.core + 1, 2 * args.core + 1)
            if len(mols) < 5 or len(core_sites) < 20:
                continue
            calls = lanes.calls(mols, lo, hi - lo).numpy()
            calls = np.where(calls == -1, -1, 1 - calls)  # 1 accessible
            c = calls[:, core_sites]
            obs = (c != -1).sum(1)
            keep = obs >= 20
            if keep.sum() < 5:
                continue
            core_fracs.append((c == 1).sum(1)[keep] / obs[keep])
            # null: equal number of flank sites per molecule
            f = calls[:, rng.choice(flank_sites, len(core_sites), replace=False)]
            fobs = (f != -1).sum(1)
            fkeep = fobs >= 20
            null_fracs.append((f == 1).sum(1)[fkeep] / fobs[fkeep])
            npeaks += 1
        core = np.concatenate(core_fracs)
        null = np.concatenate(null_fracs)
        h = np.histogram(core, EDGES)[0] / len(core)
        hn = np.histogram(null, EDGES)[0] / len(null)
        print(f"{name:>7} {npeaks:6d} {len(core):8d}  {core.mean():9.4f} {null.mean():9.4f}   "
              + " ".join(f"{a:.4f}" for a in h))
        print(f"{'':>7} {'':>6} {'null':>8}  {'':>9} {'':>9}   " + " ".join(f"{a:.4f}" for a in hn))


if __name__ == "__main__":
    main()
