"""Rank training-chromosome pair-dense windows for the kCGM pilot: CREs of the train pair table inside
the window, observed reads, and the observed coupling of the window's pairs (region-level partial r
from the window's observed reads, and the chromosome-wide table's partial r / q-value)."""
import sys
import h5py, numpy as np, pandas as pd
from mmd_diag import features, fit_residualizer, residualize, HALF

pairs = pd.read_csv(sys.argv[1], sep="\t"); f = h5py.File(sys.argv[2], "r")
elems = pd.concat([pairs[["chrom", "p"]].rename(columns={"p": "c"}), pairs[["chrom", "q"]].rename(columns={"q": "c"})]).drop_duplicates()
by_chrom = {c: np.sort(t.c.values) for c, t in elems.groupby("chrom")}
rows = []
for name, r in f["regions"].items():
    rid = r.attrs["region_id"]; rid = rid.decode() if isinstance(rid, bytes) else rid
    chrom, span = rid.split(":"); s = int(span.split("-")[0]); g0 = s - 1 + int(r.attrs["window_start"])
    L = int(r["dna"].shape[0]); c = by_chrom[chrom] - g0; c = c[(c - HALF >= 0) & (c + HALF <= L)]
    m = r["observed/smf"].shape[0]
    t = pairs[(pairs.chrom == chrom) & (pairs.p - g0 - HALF >= 0) & (pairs.q - g0 + HALF <= L)]
    if len(c) < 3:
        continue
    raw, lv = features(r["observed/smf"][()], r["observed/positions"][()], c)
    res = residualize(raw, lv, fit_residualizer(raw, lv))
    cc = np.corrcoef(res.T)[np.triu_indices(len(c), 1)]
    rows.append(dict(region=rid, k=len(c), m=m, n_pairs=len(t), sig_pairs=int((t.qvalue < 0.2).sum()),
                     table_mean_abs_r=t.partial_r.abs().mean(), table_max_r=t.partial_r.max(),
                     window_mean_r=np.nanmean(cc), window_max_r=np.nanmax(cc)))
df = pd.DataFrame(rows)
df["score"] = df.window_mean_r.rank() + df.k.rank() + df.m.rank() + df.table_mean_abs_r.rank()
df = df.sort_values("score", ascending=False)
pd.set_option("display.width", 200)
print(df.head(15).round(3).to_string(index=False)); df.to_csv(sys.argv[3], sep="\t", index=False) if len(sys.argv) > 3 else None
print(df[["k", "m", "window_mean_r"]].describe().round(3))
