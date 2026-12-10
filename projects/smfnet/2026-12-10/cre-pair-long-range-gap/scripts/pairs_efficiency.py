"""CRE-pair partial r of sampled reads with each read's labelling efficiency b_m removed too, as the
observed partial r (cre_pairs.tsv, covariates level+efficiency) does.

b_m is fitted as data_preparation/fiberseq/molecule_efficiency.py fits it for real molecules:
logit P(m6A at s) = a_s + b_m over the read's background sites (outside +-500 bp of the IDR ATAC
peaks and of the active cCRE centres, sites with >= 10 calls), binned a_s, b_m NaN with < 500 such
sites. Real molecules use their whole length; a sampled read only has the 16 kb window. Two sources
for the site intercepts a_s:
- "obs": the pileup of all observed molecules (every lane of the figwig) at the site, as for real
  molecules;
- "self": the pileup of this file's sampled reads (each read's offset from the model's own reads).
The observed reads in each window are fitted the same way (in-window, "obs" a_s) for comparison of
the spread of b.

Per pair (the first region holding both elements, as long16.py), partial r of the two elements'
accessible share (+-100 bp) across sampled reads given: level (as long16.py), level + b_obs,
level + b_self. Writes OUT_LABEL_{level,obs,self}.tsv in long16.py's *_pairs_* format
(sampled_partial_r column) for pairs_compare.py, and prints a summary.

Usage: python pairs_efficiency.py OUT_PREFIX CRE_PAIRS.tsv FIGWIG_DIR PEAKS.bed.gz ELEMENTS.bed
       LABEL=SAMPLES.h5 [...]
"""

import gzip
import os
import sys
from collections import defaultdict

import h5py
import numpy as np
import pandas as pd
from scipy import stats

from smf_net.figwig_data import MoleculeLanes

HALF, EXCLUDE, MARGIN, MIN_DEPTH, MIN_SITES = 100, 300, 500, 10, 500
LOGIT_LO, LOGIT_HI, BINS = -8.0, 4.0, 96
centres = LOGIT_LO + (np.arange(BINS) + 0.5) * (LOGIT_HI - LOGIT_LO) / BINS


def solve(hist, m6a, iters=50):
    lo, hi = np.full(len(hist), -12.0), np.full(len(hist), 12.0)
    for _ in range(iters):
        mid = (lo + hi) / 2
        too_low = (hist / (1 + np.exp(-(centres[None] + mid[:, None])))).sum(1) < m6a
        lo, hi = np.where(too_low, mid, lo), np.where(too_low, hi, mid)
    return (lo + hi) / 2


def a_bins(acc, called):
    """Binned site intercepts; -1 where too shallow."""
    logit = np.log((acc + 0.5) / (called - acc + 0.5))
    k = np.clip(((logit - LOGIT_LO) / (LOGIT_HI - LOGIT_LO) * BINS).astype(int), 0, BINS - 1)
    return np.where(called >= MIN_DEPTH, k, -1)


def fit_b(smf, ab, bg):
    """b per read from its calls (0 accessible, 1 protected, -1 none) on background sites."""
    use = (smf != -1) & bg[None] & (ab >= 0)[None]
    onehot = np.zeros((smf.shape[1], BINS))
    ok = ab >= 0
    onehot[np.nonzero(ok)[0], ab[ok]] = 1
    hist = use.astype(float) @ onehot
    m6a = ((smf == 0) & use).sum(1)
    b = np.full(smf.shape[0], np.nan)
    fit = hist.sum(1) >= MIN_SITES
    if fit.any():
        b[fit] = solve(hist[fit], m6a[fit])
    return b


def read_means(smf):
    called = smf != -1
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(called.sum(1) > 0, ((smf == 0) & called).sum(1) / called.sum(1), np.nan)


def partial_r(x, y, *z):
    ok = np.isfinite(x) & np.isfinite(y)
    for c in z:
        ok &= np.isfinite(c)
    if ok.sum() < 20:
        return np.nan
    d = np.column_stack([np.ones(ok.sum())] + [c[ok] for c in z])
    rx = x[ok] - d @ np.linalg.lstsq(d, x[ok], rcond=None)[0]
    ry = y[ok] - d @ np.linalg.lstsq(d, y[ok], rcond=None)[0]
    if rx.std() == 0 or ry.std() == 0:
        return np.nan
    return float(np.corrcoef(rx, ry)[0, 1])


def masked_regions(peaks, elements):
    out = defaultdict(list)
    with gzip.open(peaks, "rt") as h:
        for line in h:
            f = line.split("\t")
            out[f[0]].append((int(f[1]), int(f[2])))
    with open(elements) as h:
        for line in h:
            f = line.split("\t")
            if f[4].strip() == "active":
                c = (int(f[1]) + int(f[2])) // 2
                out[f[0]].append((c, c + 1))
    return out


def score(path, pairs, figwig, masked):
    g = h5py.File(path, "r")["regions"]
    lanes = {}
    by_chrom = {c: t for c, t in pairs.groupby("chrom")}
    rows, done, region_rows = {}, set(), []
    for name in list(g)[: int(os.environ.get("LIMIT", 10**9))]:
        r = g[name]
        rid = r.attrs["region_id"]
        rid = rid.decode() if isinstance(rid, bytes) else rid
        chrom, span = rid.split(":")
        s, _ = map(int, span.split("-"))
        g0 = s - 1 + int(r.attrs["window_start"])
        pred, ppos = r["predicted/smf"][()], r["predicted/positions"][()]
        obs, opos = r["observed/smf"][()], r["observed/positions"][()]
        length = int(r["dna"].shape[0])
        if chrom not in lanes:
            lanes[chrom] = MoleculeLanes(f"{figwig}/{chrom}.fw")
        ln = lanes[chrom]
        v = ln.reader.read(chrom, [g0], length, tracks=list(range(int(ln.lane.max()) + 1)), n_jobs=4)[0]
        acc_all, called_all = (v == 1).sum(0), (v == 1).sum(0) + (v == 2).sum(0)
        bg_full = np.ones(length, bool)
        for a, e in masked[chrom]:
            if e + MARGIN > g0 and a - MARGIN < g0 + length:
                bg_full[max(a - MARGIN - g0, 0) : max(e + MARGIN - g0, 0)] = False
        ab_obs_full = a_bins(acc_all, called_all)
        # sampled reads
        b_obs = fit_b(pred, ab_obs_full[ppos], bg_full[ppos])
        acc_m, called_m = (pred == 0).sum(0), (pred != -1).sum(0)
        b_self = fit_b(pred, a_bins(acc_m, called_m), bg_full[ppos])
        b_o = fit_b(obs, ab_obs_full[opos], bg_full[opos])
        # check of the alignment: per-site m6A fraction of the window's observed reads vs the pileup
        oc = (obs != -1).sum(0)
        k = (oc >= 10) & (called_all[opos] >= MIN_DEPTH)
        frac_win = (obs == 0).sum(0)[k] / oc[k]
        frac_all = acc_all[opos][k] / called_all[opos][k]
        region_rows.append({
            "region": rid, "bg_sites": int(bg_full[ppos].sum()),
            "align_r": float(np.corrcoef(frac_win, frac_all)[0, 1]) if k.sum() > 10 else np.nan,
            "sd_b_model_obs": np.nanstd(b_obs), "sd_b_model_self": np.nanstd(b_self), "sd_b_observed": np.nanstd(b_o),
            "fit_model": np.isfinite(b_obs).mean(), "fit_observed": np.isfinite(b_o).mean(),
            "r_b_obs_self": float(pd.Series(b_obs).corr(pd.Series(b_self))),
        })
        level_all = read_means(pred)
        region_rows[-1]["r_b_level_model"] = float(pd.Series(b_obs).corr(pd.Series(level_all)))
        region_rows[-1]["r_b_level_observed"] = float(pd.Series(b_o).corr(pd.Series(read_means(obs))))
        t = by_chrom.get(chrom)
        if t is None:
            continue
        inside = t[(t.p - g0 - HALF >= 0) & (t.q - g0 + HALF <= length)]
        for key, row in inside.iterrows():
            if key in done:
                continue
            done.add(key)
            pp, qq = row.p - g0, row.q - g0
            sel = lambda c: (ppos >= c - HALF) & (ppos < c + HALF)  # noqa: E731
            rest = ~((np.abs(ppos - pp) < EXCLUDE) | (np.abs(ppos - qq) < EXCLUDE))
            xs, ys, ls = (read_means(pred[:, m]) for m in (sel(pp), sel(qq), rest))
            rows[key] = {"level": partial_r(xs, ys, ls), "obs": partial_r(xs, ys, ls, b_obs),
                         "self": partial_r(xs, ys, ls, b_self), "eff_only": partial_r(xs, ys, b_obs)}
    return pd.DataFrame.from_dict(rows, orient="index"), pd.DataFrame(region_rows)


if __name__ == "__main__":
    out, pairs_path, figwig, peaks, elements, *specs = sys.argv[1:]
    pairs = pd.read_csv(pairs_path, sep="\t")
    masked = masked_regions(peaks, elements)
    for spec in specs:
        label, path = spec.split("=", 1)
        t, reg = score(path, pairs, figwig, masked)
        reg.to_csv(f"{out}_{label}_regions.tsv", sep="\t", index=False)
        print(f"== {label}: {len(reg)} regions, {len(t)} pairs")
        print("  regions (median):", reg.drop(columns="region").median().round(3).to_dict())
        for v in t.columns:
            p = pairs.loc[t.index].copy()
            p["sampled_partial_r"] = t[v]
            p.to_csv(f"{out}_pairs_{label}_{v}.tsv", sep="\t")
            ok = p.sampled_partial_r.notna() & p.partial_r.notna()
            many = ok & (p.n_molecules >= 75)
            print(f"  {v:9s} Spearman {stats.spearmanr(p.sampled_partial_r[ok], p.partial_r[ok])[0]:.4f} "
                  f"(n>=75 {stats.spearmanr(p.sampled_partial_r[many], p.partial_r[many])[0]:.4f}); "
                  f"mean sampled r {p.sampled_partial_r[ok].mean():.4f} vs observed {p.partial_r[ok].mean():.4f}; "
                  f"pairs {ok.sum()}", flush=True)
