"""Guess each cardioid cluster's cell state from peak density at marker loci (2026-12-18).

For every marker gene, the fraction of consensus elements within +/- WIN of its TSS that
a peak set contains, divided by that set's genome-wide fraction (so big sets do not win
everywhere), log2, then z-scored across sets. States are averaged over their markers.
Inference only: the authors' own cluster labels were not available.
Needs consensus.npz from peak_matrix.py and UCSC refGene.txt.gz.
"""

import argparse
import gzip

import numpy as np

MARKERS = {  # states and markers from Metzl-Raz et al. Fig. 1-2 and 5
    "pluripotent": ["POU5F1", "NANOG", "SOX2", "LIN28A", "DNMT3B", "L1TD1"],
    "mesendoderm": ["TBXT", "MIXL1", "EOMES", "GSC"],
    "precard_meso": ["MESP1", "HAND1", "ISL1", "PDGFRA", "GATA4"],
    "vCM": ["MYL7", "TTN", "MYH6", "MYH7", "NKX2-5", "TNNT2", "ACTN2", "MYL2", "RYR2"],
    "pCM": ["SHOX2", "TBX3", "HCN4"],
    "EC": ["PECAM1", "CDH5", "KDR", "TIE1", "ERG"],
    "endoderm_hep": ["HNF4A", "FOXA2", "AFP", "TTR", "APOA1", "GATA6"],
    "ectoderm_NNE": ["WNT5A", "NR2F2", "TFAP2A", "KRT8", "KRT18", "DLX5"],
    "epicard_mes": ["WT1", "TBX18", "TCF21", "POSTN", "COL1A1"],
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--consensus", default="consensus.npz")
    ap.add_argument("--refgene", required=True)
    ap.add_argument("--window", type=int, default=100_000)
    args = ap.parse_args()

    genes = {g for v in MARKERS.values() for g in v}
    tss = {}
    with gzip.open(args.refgene, "rt") as fh:
        for line in fh:
            f = line.split("\t")
            name, chrom, strand, s, e = f[12], f[2], f[3], int(f[4]), int(f[5])
            if name in genes and "_" not in chrom and name not in tss:
                tss[name] = (chrom, s if strand == "+" else e)

    d = np.load(args.consensus, allow_pickle=True)
    names, mask, chrom, centre = list(d["names"]), d["mask"], d["chrom"], d["centre"]
    glob = mask.mean(0)
    rows, labels = [], []
    for state, gs in MARKERS.items():
        for g in gs:
            if g not in tss:
                continue
            c, t = tss[g]
            sel = (chrom == c) & (np.abs(centre - t) <= args.window)
            if sel.sum() < 10:
                continue
            rows.append(np.log2((mask[sel].mean(0) + 0.01) / (glob + 0.01)))
            labels.append((state, g))
    M = np.array(rows)
    Z = (M - M.mean(1, keepdims=True)) / M.std(1, keepdims=True)
    states = [s for s in MARKERS if any(lab == s for lab, _ in labels)]
    S = np.array([Z[[i for i, (s, _) in enumerate(labels) if s == st]].mean(0) for st in states])
    for st, z in zip(states, S):
        print(f"{st:14s} " + "  ".join(f"{names[j]}:{z[j]:+.2f}" for j in np.argsort(-z)[:6]))
    print("\nbest-matching state per cluster:")
    for j, nm in enumerate(names):
        o = np.argsort(-S[:, j])[:2]
        print(f"  {nm:12s} {states[o[0]]:14s} {S[o[0], j]:+.2f}   (next {states[o[1]]} {S[o[1], j]:+.2f})")


if __name__ == "__main__":
    main()
