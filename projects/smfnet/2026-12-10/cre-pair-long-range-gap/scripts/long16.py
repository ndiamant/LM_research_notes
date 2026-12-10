"""Long-range sample metrics for 16 kb samples files (scripts/sample.py output), model-agnostic (no
likelihoods, so masked and flow models are scored alike):

1. Co-accessibility by distance: each read's accessible share (calls == 0) in 100 bp bins; per
   region, the correlation across reads between bins d apart, averaged over bin pairs, for d up to
   16 kb. "raw" uses the bin values, "centred" first removes each read's mean over its bins (the
   molecule-wide component). Sampled and observed reads alike; the observed curve is noisier
   (median ~44 reads per region vs 512) but scored the same way.
2. Spread of read means: per region, the SD across reads of each read's accessible share over its
   called sites, sampled / observed (median and mean over regions).
3. CRE pairs from samples: for each pair in a cre_pairs.tsv (build_cre_pairs.py; 2-15 kb apart)
   with both elements inside a sampled window (at the first region that holds it), the partial
   correlation across sampled reads of the two elements' accessible share (+-100 bp), given the
   read's level (accessible share of the window outside +-300 bp of both). Spearman with the
   observed partial r (level+efficiency, from all molecules) over pairs.

Usage: python long16.py OUT.json CRE_PAIRS.tsv LABEL=SAMPLES.h5 [...]
(also writes OUT_pairs_LABEL.tsv: each scored pair's sampled partial and raw r)
"""

import json
import sys

import h5py
import numpy as np
import pandas as pd
from scipy import stats

BIN = 100
HALF, EXCLUDE = 100, 300


def binned(smf, pos, length):
    """(reads, bins) accessible share per 100 bp bin, NaN where a bin has no call."""
    nb = length // BIN
    b = pos // BIN
    keep = b < nb
    smf, b = smf[:, keep], b[keep]
    called = smf != -1
    acc = (smf == 0) & called
    num = np.zeros((smf.shape[0], nb)); den = np.zeros((smf.shape[0], nb))
    np.add.at(num.T, b, acc.T); np.add.at(den.T, b, called.T)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(den > 0, num / den, np.nan)


def decay(x, max_lag):
    """Mean over bin pairs of the across-read correlation at each lag 1..max_lag (bins).
    Missing bins are filled with the read's mean (adds no covariance)."""
    m = np.nanmean(x, 1, keepdims=True)
    x = np.where(np.isnan(x), m, x)
    x = x - x.mean(0, keepdims=True)
    sd = x.std(0)
    ok = sd > 0
    z = np.where(ok, x / np.where(ok, sd, 1), 0)
    n = x.shape[0]
    out = np.full(max_lag, np.nan)
    for lag in range(1, max_lag + 1):
        pair_ok = ok[:-lag] & ok[lag:]
        if pair_ok.any():
            out[lag - 1] = ((z[:, :-lag] * z[:, lag:]).sum(0) / n)[pair_ok].mean()
    return out


def read_means(smf):
    called = smf != -1
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(called.sum(1) > 0, ((smf == 0) & called).sum(1) / called.sum(1), np.nan)


def partial_r(x, y, z):
    d = np.column_stack([np.ones(len(x)), z])
    rx = x - d @ np.linalg.lstsq(d, x, rcond=None)[0]
    ry = y - d @ np.linalg.lstsq(d, y, rcond=None)[0]
    if rx.std() == 0 or ry.std() == 0:
        return np.nan
    return float(np.corrcoef(rx, ry)[0, 1])


def score(path, pairs, pairs_out=None):
    f = h5py.File(path, "r")
    g = f["regions"]
    curves = {k: [] for k in ("model_raw", "model_centred", "obs_raw", "obs_centred")}
    spread = []
    by_chrom = {c: t for c, t in pairs.groupby("chrom")}
    sampled_r, done = {}, set()
    for name in g:
        r = g[name]
        rid = r.attrs["region_id"]; rid = rid.decode() if isinstance(rid, bytes) else rid
        chrom, span = rid.split(":"); s, _ = map(int, span.split("-"))
        g0 = s - 1 + int(r.attrs["window_start"])  # genomic position of output position 0
        pred = r["predicted/smf"][()]; ppos = r["predicted/positions"][()]
        obs = r["observed/smf"][()]; opos = r["observed/positions"][()]
        length = int(r["dna"].shape[0])
        max_lag = length // BIN - 1
        for who, smf, pos in (("model", pred, ppos), ("obs", obs, opos)):
            x = binned(smf, pos, length)
            curves[f"{who}_raw"].append(decay(x, max_lag))
            curves[f"{who}_centred"].append(decay(x - np.nanmean(x, 1, keepdims=True), max_lag))
        mo, mm = read_means(obs), read_means(pred)
        if np.isfinite(mo).sum() > 2 and np.nanstd(mo) > 0:
            spread.append((np.nanstd(mm), np.nanstd(mo)))
        t = by_chrom.get(chrom)
        if t is None:
            continue
        inside = t[(t.p - g0 - HALF >= 0) & (t.q - g0 + HALF <= length)]
        for key, row in inside.iterrows():
            if key in done:
                continue
            done.add(key)
            pp, qq = row.p - g0, row.q - g0
            sel = lambda c: (ppos >= c - HALF) & (ppos < c + HALF)
            rest = ~((np.abs(ppos - pp) < EXCLUDE) | (np.abs(ppos - qq) < EXCLUDE))
            xs, ys, ls = (read_means(pred[:, m]) for m in (sel(pp), sel(qq), rest))
            sampled_r[key] = (partial_r(xs, ys, ls), float(np.corrcoef(xs, ys)[0, 1]) if xs.std() and ys.std() else np.nan)
    sp = np.array(spread)
    curves = {k: np.nanmean(np.array(v), 0) for k, v in curves.items()}
    t = pairs.loc[list(sampled_r)].copy()
    t["sampled_partial_r"] = [v[0] for v in sampled_r.values()]
    t["sampled_raw_r"] = [v[1] for v in sampled_r.values()]
    ok = t[["sampled_partial_r", "partial_r"]].notna().all(1)
    t = t[ok]
    many = t.n_molecules >= 75
    t.to_csv(pairs_out, sep="\t") if pairs_out else None
    return {
        "regions": len(g),
        "read_mean_sd_ratio_median": float(np.median(sp[:, 0] / sp[:, 1])),
        "read_mean_sd_ratio_of_means": float(sp[:, 0].mean() / sp[:, 1].mean()),
        "pairs": int(len(t)),
        "pairs_spearman_partial": float(stats.spearmanr(t.sampled_partial_r, t.partial_r)[0]),
        "pairs_spearman_partial_n75": float(stats.spearmanr(t.sampled_partial_r[many], t.partial_r[many])[0]),
        "pairs_spearman_raw": float(stats.spearmanr(t.sampled_raw_r, t.raw_r)[0]),
        "pairs_mean_sampled_partial_r": float(t.sampled_partial_r.mean()),
        "pairs_mean_observed_partial_r": float(t.partial_r.mean()),
        "pairs_mean_sampled_raw_r": float(t.sampled_raw_r.mean()),
        "pairs_mean_observed_raw_r": float(t.raw_r.mean()),
        "distance_bp": [(i + 1) * BIN for i in range(len(curves["model_raw"]))],
        **{k: v.tolist() for k, v in curves.items()},
    }


if __name__ == "__main__":
    out, pairs_path, *specs = sys.argv[1:]
    pairs = pd.read_csv(pairs_path, sep="\t")
    results = {}
    for spec in specs:
        label, path = spec.split("=", 1)
        results[label] = score(path, pairs, out.replace('.json', f'_pairs_{label}.tsv'))
        r = results[label]
        d = np.array(r["distance_bp"])
        at = {b: int(np.searchsorted(d, b)) for b in (200, 1000, 2000, 5000, 10000, 15000)}
        print(f"{label}: read-mean SD ratio median {r['read_mean_sd_ratio_median']:.3f} "
              f"(of means {r['read_mean_sd_ratio_of_means']:.3f}); pairs {r['pairs']}: Spearman partial "
              f"{r['pairs_spearman_partial']:.3f} (n>=75 {r['pairs_spearman_partial_n75']:.3f}), raw "
              f"{r['pairs_spearman_raw']:.3f}; mean partial r sampled {r['pairs_mean_sampled_partial_r']:.3f} "
              f"vs observed {r['pairs_mean_observed_partial_r']:.3f}", flush=True)
        for k in ("model_raw", "obs_raw", "model_centred", "obs_centred"):
            print(f"   {k:14s} " + "  ".join(f"{b}bp {r[k][i]:+.3f}" for b, i in at.items()), flush=True)
        json.dump(results, open(out, "w"))
