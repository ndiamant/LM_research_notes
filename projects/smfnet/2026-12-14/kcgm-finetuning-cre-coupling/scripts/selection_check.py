"""Is the flow e25 model globally under-coupled, or did window selection inflate the observed coupling?
Selects val CRE pairs on observed half 1 and compares observed half 2 (unbiased for the selected set) with the
model's seed-averaged sampled partial r. Run in kcgm/seeds/ (long16 pair tables of seeds 1-3)."""
import numpy as np
import pandas as pd

d = pd.concat([pd.read_csv(f"long16_seed{s}_pairs_flow_e25_seed{s}.tsv", sep="\t").assign(seed=s) for s in (1, 2, 3)])
d = d[np.isfinite(d.sampled_partial_r) & np.isfinite(d.partial_r_half1) & np.isfinite(d.partial_r_half2)]
m = d.groupby(["chrom", "p", "q"]).agg(s=("sampled_partial_r", "mean"), h1=("partial_r_half1", "first"),
                                       h2=("partial_r_half2", "first"), p1=("pvalue_half1", "first"),
                                       full=("partial_r", "first")).reset_index()
print("pairs", len(m))
for thr in (0.2, 0.15, 0.1):
    sel = m[m.h1 > thr]
    print(f"half1 r>{thr}: n={len(sel)}  half2 (unbiased) {sel.h2.mean():.3f}  model {sel.s.mean():.3f}  "
          f"half1 (selected) {sel.h1.mean():.3f}")
for thr in (0.01, 0.001):
    sel = m[m.p1 < thr]
    print(f"half1 p<{thr}: n={len(sel)}  half2 {sel.h2.mean():.3f}  model {sel.s.mean():.3f}")
for lo, hi in ((-1, 0), (0, 0.05), (0.05, 0.1), (0.1, 0.2), (0.2, 1)):
    g = m[(m.s > lo) & (m.s <= hi)]
    print(f"model r in ({lo},{hi}]: n={len(g)} model {g.s.mean():.3f} observed {g.full.mean():.3f}")
print("overall: model %.3f observed %.3f, SD model %.3f observed %.3f" % (m.s.mean(), m.full.mean(), m.s.std(), m.full.std()))
