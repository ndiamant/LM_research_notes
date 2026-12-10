"""Paired comparison of two models' sampled CRE-pair partial r (long16.py *_pairs_*.tsv), with
split-half ceilings: noise-free (Spearman-Brown of the observed halves) and for a perfect model scored
from N sampled reads (its own sampling noise ~ 1/(N - 3) per pair added).
Usage: python pairs_compare.py A.tsv B.tsv [N_READS]"""
import sys
import numpy as np, pandas as pd
from scipy import stats
a, b = (pd.read_csv(p, sep="\t", index_col=0) for p in sys.argv[1:3]); n_reads = int(sys.argv[3]) if len(sys.argv) > 3 else 512
i = a.index.intersection(b.index); a, b = a.loc[i], b.loc[i]
rng = np.random.default_rng(0)
sp = lambda x, y: stats.spearmanr(x, y)[0]
def ceilings(t):
    h = t[["partial_r_half1", "partial_r_half2"]].dropna(); rh = sp(h.partial_r_half1, h.partial_r_half2)
    rel = max(2 * rh / (1 + rh), 0); signal = rel * t.partial_r.var()
    rel_m = signal / (signal + 1 / (n_reads - 3)) if signal > 0 else 0
    return rel ** 0.5, (rel * rel_m) ** 0.5
def report(name, k):
    x, y, o = a.sampled_partial_r[k], b.sampled_partial_r[k], a.partial_r[k]
    sa, sb = sp(x, o), sp(y, o); idx = np.arange(k.sum()); boots = []
    for _ in range(1000):
        j = rng.choice(idx, len(idx)); boots.append(sp(y.values[j], o.values[j]) - sp(x.values[j], o.values[j]))
    lo, hi = np.percentile(boots, [2.5, 97.5]); c0, c512 = ceilings(a[k])
    print(f"  {name:22s} n {k.sum():5d}  ceiling {c0:.3f} (512 reads {c512:.3f})  A {sa:.3f}  B {sb:.3f}  B-A {sb - sa:+.3f} [{lo:+.3f}, {hi:+.3f}]  "
          f"A~B {sp(x, y):.3f}")
print(f"Spearman with observed partial r (pairs {len(i)}); A = {sys.argv[1].split('_pairs_')[-1]}, B = {sys.argv[2].split('_pairs_')[-1]}; A~B = Spearman between the models' sampled r")
allk = a.index == a.index
report("all", allk); report(">= 75 molecules", a.n_molecules >= 75); report(">= 100 molecules", a.n_molecules >= 100)
for lo, hi in ((2000, 5000), (5000, 10000), (10000, 15001)):
    report(f"{lo // 1000}-{hi // 1000} kb", (a.distance >= lo) & (a.distance < hi))
for kind in a.kind.unique():
    report(kind, a.kind == kind)
print(f"sampled r SD: A {a.sampled_partial_r.std():.4f}, B {b.sampled_partial_r.std():.4f}; expected noise SD at {n_reads} reads {1 / np.sqrt(n_reads - 3):.4f}; observed partial r SD {a.partial_r.std():.4f}")
