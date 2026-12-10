"""How often do the val CRE pairs fall inside the 16 kb regions built as training builds them
(kept_windows.bed centres on chr8/chr20, scored window centre +-8192; coverage filter ignored, it keeps
~97%)? Pair inside = both elements +-100 bp in the window, as long16.py."""
import sys
import numpy as np, pandas as pd
W = 16384
t = pd.read_csv(sys.argv[2], sep="\t")
b = pd.read_csv(sys.argv[1], sep="\t", header=None, usecols=[0, 1, 2, 4], names=["chrom", "a", "b", "cls"])
b = b[b.chrom.isin(t.chrom.unique())]
b["s"] = (b.a + b.b) // 2 - W // 2
counts = np.zeros(len(t), int); counts_active = np.zeros(len(t), int)
for c, g in b.groupby("chrom"):
    s = np.sort(g.s.values); sa = np.sort(g.s[g.cls == "active"].values); i = (t.chrom == c).values
    lo, hi = t.q[i].values + 100 - W, t.p[i].values - 100  # window start must lie in [lo, hi]
    counts[i] = np.searchsorted(s, hi, "right") - np.searchsorted(s, lo, "left")
    counts_active[i] = np.searchsorted(sa, hi, "right") - np.searchsorted(sa, lo, "left")
print(f"{len(b)} val regions ({(b.cls == 'active').sum()} active); {len(t)} pairs")
for name, x in (("all regions", counts), ("active-centred only", counts_active)):
    print(f"  {name}: pairs in >= 1 region {np.mean(x > 0):.1%}; regions per pair median {np.median(x):.0f}, "
          f"10-90% {np.percentile(x, 10):.0f}-{np.percentile(x, 90):.0f}; by distance: " +
          ", ".join(f"{lo // 1000}-{hi // 1000} kb {np.median(x[(t.distance >= lo) & (t.distance < hi)]):.0f}" for lo, hi in ((2000, 5000), (5000, 10000), (10000, 15001))))
for lo, hi in ((2000, 5000), (5000, 10000), (10000, 12000), (12000, 15001)):
    k = ((t.distance >= lo) & (t.distance < hi)).values
    print(f"  {lo / 1000:g}-{hi // 1000} kb: {k.sum()} pairs, in >= 1 region {np.mean(counts[k] > 0):.1%}, regions per pair mean {counts[k].mean():.1f}")
pairs_per_region = len(t) and counts.sum() / len(b)
print(f"  mean pairs per region {pairs_per_region:.2f}")
