"""Summary of binned_cov.py tables (and the per-site partial_cov.py table for comparison): per metric,
median ceilings (split-half; measured noise), median corr-of-corr per label and paired diff vs REF,
then mean pair r (observed vs model) per band.
Usage: python summarize_binned_cov.py REF TABLE.tsv [...]"""
import sys
import numpy as np, pandas as pd
ref, *paths = sys.argv[1:]
for path in paths:
    t = pd.read_csv(path, sep="\t", header=[0, 1], index_col=0)
    labels = list(dict.fromkeys(t.columns.get_level_values(0))); r = t[ref]
    print(f"\n##### {path}  (median observed reads {r['obs_reads'].median():.0f})")
    print(f"{'metric':20s}{'ceil sh':>8s}{'ceil m':>8s}" + "".join(f"{l:>26s}" for l in labels))
    for c in [c for c in r.columns if c.split("_")[0] in ("raw", "partial")]:
        s = f"{c:20s}" + "".join(f"{r[f'{n}_{c}'].median():>8.3f}" for n in ("ceilsh", "ceilm"))
        for lab in labels:
            x = t[(lab, c)]
            if lab == ref: s += f"{x.median():>26.4f}"; continue
            d = (x - r[c]).dropna(); s += f"{x.median():>10.4f} {d.mean():+.4f}±{d.std() / np.sqrt(len(d)):.4f}"
        print(s)
    print("mean pair r: band  observed raw / partial | model raw / partial per label")
    for band in [c[len("obs_r_raw_"):] for c in r.columns if c.startswith("obs_r_raw_")]:
        print(f"  {band:8s} obs {r[f'obs_r_raw_{band}'].median():+.4f} / {r[f'obs_r_partial_{band}'].median():+.4f} | " + "  ".join(
            f"{lab} {t[(lab, f'model_r_raw_{band}')].median():+.4f} / {t[(lab, f'model_r_partial_{band}')].median():+.4f}" for lab in labels))
