"""Mean Fiber-seq core accessibility per cardioid cluster (2026-12-18).

Input: cre_contrast.py output over probe_regions.bed, whose annot is the set of
clusters a consensus peak belongs to (or SHARED) joined by '+' then '|' with n_sets.
For each cluster, averages over the peaks that contain it, with the per-peak flank
rate subtracted so the library labelling difference between samples cancels.
"""

import sys

import numpy as np
import pandas as pd

d = pd.read_csv(sys.argv[1], sep="\t", comment="#")
d["sets"] = d.annot.str.split("|").str[0]
d["n_sets"] = d.annot.str.split("|").str[1].astype(int)
for s in ("0", "1"):
    d[f"exc{s}"] = d[f"mean{s}"] - d[f"flank_rate{s}"]
shared = d[d.sets == "SHARED"]
print(f"SHARED n={len(shared):6d}  father {shared.exc0.mean():.4f}  proband {shared.exc1.mean():.4f}")
spec = d[d.sets != "SHARED"].copy()
rows = []
for name in sorted({s for sets in spec.sets for s in sets.split("+")}):
    g = spec[spec.sets.str.split("+").apply(lambda x, n=name: n in x)]
    if len(g) < 50:
        continue
    rows.append({
        "cluster": name, "n_peaks": len(g),
        "father": g.exc0.mean(), "proband": g.exc1.mean(),
        "mean": (g.exc0.mean() + g.exc1.mean()) / 2,
        "diff": g.exc1.mean() - g.exc0.mean(),
        "se": np.sqrt(g.exc0.var(ddof=1) / len(g) + g.exc1.var(ddof=1) / len(g)),
    })
t = pd.DataFrame(rows).sort_values("mean", ascending=False)
t["z"] = t["diff"] / t.se
pd.set_option("display.width", 200)
print(t.to_string(index=False, float_format=lambda v: f"{v:.4f}"))
t.to_csv(sys.argv[2], sep="\t", index=False, float_format="%.5g")
