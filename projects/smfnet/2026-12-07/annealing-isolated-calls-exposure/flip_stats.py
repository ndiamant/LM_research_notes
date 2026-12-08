"""Local switching statistics of generated vs observed Fiber-seq reads (call sites only, 1 = occupied):
isolated occupied calls (0 1 0), isolated accessible calls (1 0 1), switch rate between adjacent call
sites, and the share of occupied runs of length 1. Observed reads skip triples with a missing call.
Usage: flip_stats.py LABEL=samples.h5 ...; per-region means, then the median over regions and the paired
mean difference from observed (+/- SE)."""
import sys, h5py, numpy as np
def stats(x):
    x = x.astype(np.int16); v = (x == 0) | (x == 1)
    a, b, c = x[:, :-2], x[:, 1:-1], x[:, 2:]; t = v[:, :-2] & v[:, 1:-1] & v[:, 2:]
    p = v[:, :-1] & v[:, 1:]
    iso1 = ((a == 0) & (b == 1) & (c == 0) & t).sum() / t.sum()
    iso0 = ((a == 1) & (b == 0) & (c == 1) & t).sum() / t.sum()
    sw = ((x[:, :-1] != x[:, 1:]) & p).sum() / p.sum()
    occ = ((x == 1) & v).sum() / v.sum()
    # share of occupied-run starts (0 -> 1) that end after one call (1 -> 0), within valid triples
    starts = ((a == 0) & (b == 1) & t).sum()
    return np.array([occ, sw, iso1, iso0, iso1 * t.sum() / max(starts, 1)])
names = ["occupied frac", "switch rate", "isolated 1 (010)", "isolated 0 (101)", "len-1 share of occ runs"]
res = {}
for arg in sys.argv[1:]:
    lab, path = arg.split("=", 1)
    with h5py.File(path) as f:
        g = f["regions"]; keys = sorted(g.keys())
        o = np.array([stats(g[k]["observed/smf"][()]) for k in keys])
        m = np.array([stats(g[k]["predicted/smf"][()]) for k in keys])
    res.setdefault("observed", o); res[lab] = m
    print(lab, "done", file=sys.stderr)
obs = res["observed"]
print(f"{'':28s}" + "".join(f"{n:>28s}" for n in names))
print(f"{'observed (median)':28s}" + "".join(f"{np.median(obs[:, i]):28.4f}" for i in range(len(names))))
for lab, m in res.items():
    if lab == "observed": continue
    d = m - obs
    print(f"{lab:28s}" + "".join(f"{np.median(m[:, i]):10.4f} {d[:, i].mean():+.4f}±{d[:, i].std() / np.sqrt(len(d)):.4f}" for i in range(len(names))))
