"""Paired summary of partial_cov.py tables: per metric, the median per label, the paired mean diff
vs a reference label, and the median ceilings (from the reference's observed reads): noise-free,
a perfect model from this many sampled reads (512), and the split-half check.
Usage: python summarize_partial_cov.py TABLE.tsv REF [CHECK_LABEL=METRICS_DIR ...]"""
import sys

import numpy as np
import pandas as pd

path, ref, *checks = sys.argv[1:]
t = pd.read_csv(path, sep="\t", header=[0, 1], index_col=0)
labels = list(dict.fromkeys(t.columns.get_level_values(0)))
for spec in checks:  # raw_all should match metrics.py's all-reads corr-of-corr
    lab, d = spec.split("=", 1)
    m = pd.read_csv(f"{d}/metrics.tsv", sep="\t").set_index("region")["covariation_corr_of_corr_pearson_all_reads"]
    i = m.index.intersection(t.index)
    x = t.loc[i, (lab, "raw_all")]
    print(f"check {lab}: mine {x.median():.4f} metrics.py {m[i].median():.4f} max abs diff {(x - m[i]).abs().max():.4f}")
r = t[ref]
metrics = [c for c in r.columns if c.split("_")[0] in ("raw", "partial") and "mean" not in c and r[c].notna().any()]
print(f"\n{'metric':18s}{'ceil':>7s}{'ceil512':>8s}{'split½':>8s}" + "".join(f"{l:>27s}" for l in labels))
for c in metrics:
    s = f"{c:18s}" + "".join(f"{r[f'{n}_{c}'].median():>8.4f}" if f"{n}_{c}" in r else f"{'':>8s}" for n in ("ceil", "ceil512", "ceilsh"))
    for lab in labels:
        x = t[(lab, c)]
        if lab == ref:
            s += f"{x.median():>27.4f}"
            continue
        d = (x - r[c]).dropna()
        s += f"{x.median():>11.4f} {d.mean():+.4f}±{d.std() / np.sqrt(len(d)):.4f}"
    print(s)
print("\nmean pair r <= 500 bp (observed; model per label)")
for c in ("raw", "partial"):
    print(f"  {c:8s} observed {r[f'{c}_mean_obs_r_le500'].median():.4f}  " + "  ".join(
        f"{lab} {t[(lab, f'{c}_mean_model_r_le500')].median():.4f}" for lab in labels))
