"""SDE (stochastic bridge, sampling.remask = eta) vs the deterministic ODE (eta = 0) for the 16 kb flow e25
model, paired over the same val regions / CRE pairs; masked e25 (ODE-free, its own sampler) for reference.
1. full 16 kb windows (metrics.py); 2. cropped to the 2 kb windows (residual_scan.py); 3. long-range
(long16.py on the standard windows: read-mean spread, co-accessibility by distance); 4. binned 100 bp
co-accessibility (binned_cov.py); 5. CRE pairs on the pair-dense windows (Spearman with the observed
partial r; paired bootstrap of the difference from eta = 0).
Usage: python summarize_sde16.py"""

import json
import os

import numpy as np
import pandas as pd
from scipy import stats

S = os.environ["SCRATCH"] + "/smfnet_figwig"
M, X, RS, P = f"{S}/eval16_matched", f"{S}/eval16_sde", f"{S}/residual", f"{S}/eval16_pairs"
ETAS = ("0.25", "0.5", "1.0")
RUNS = ["eta0"] + [f"eta{e}" for e in ETAS] + ["masked"]


def tsv(path, index="region"):
    return pd.read_csv(path, sep="\t").set_index(index) if os.path.exists(path) else None


def paired(a, b, c):
    i = a.index.intersection(b.index)
    d = (a.loc[i, c] - b.loc[i, c]).dropna()
    return f"{d.mean():+.4f}±{d.std() / np.sqrt(len(d)):.4f}"


def table(title, runs, cols):
    print(f"\n== {title} (median; paired mean diff vs eta0 below)")
    print(f"  {'':8s}" + "".join(f"{n:>18s}" for n in cols))
    ref = runs["eta0"]
    for name, d in runs.items():
        if d is None:
            print(f"  {name:8s} missing")
            continue
        print(f"  {name:8s}" + "".join(f"{d[c].median():>18.4f}" for c in cols.values()))
        if name != "eta0" and ref is not None:
            print(f"  {'  -eta0':8s}" + "".join(f"{paired(d, ref, c):>18s}" for c in cols.values()))


full = {"eta0": tsv(f"{M}/metrics_flow_e25/metrics.tsv"), "masked": tsv(f"{M}/metrics_masked_e25/metrics.tsv")}
crop = {"eta0": tsv(f"{RS}/m16_cropped_flow_e25/metrics.tsv"), "masked": tsv(f"{RS}/m16_cropped_masked_e25/metrics.tsv")}
for e in ETAS:
    full[f"eta{e}"] = tsv(f"{X}/metrics_flow_e25_eta{e}/metrics.tsv")
    crop[f"eta{e}"] = tsv(f"{RS}/m16_cropped_flow_e25_eta{e}/metrics.tsv")
full = {k: full[k] for k in RUNS}
crop = {k: crop[k] for k in RUNS}
table("full 16 kb windows (metrics.py)", full, {
    "cov(matched)": "covariation_corr_of_corr_pearson", "cov(all reads)": "covariation_corr_of_corr_pearson_all_reads",
    "profile r": "pearson_matched", "acc run mean": "run_length_zeros_mean_model",
    "acc run W1": "run_length_zeros_wasserstein", "occ run W1": "run_length_ones_wasserstein"})
if full["eta0"] is not None:
    print(f"  observed accessible run mean {full['eta0'].run_length_zeros_mean_observed.median():.4f}")
table("cropped to the 2 kb windows (residual metrics)", crop, {
    "cov(all reads)": "covariation_residual_corr_of_corr_pearson_all_reads", "profile r": "pearson",
    "acc run mean": "run_length_zeros_mean_model", "acc run W1": "run_length_zeros_wasserstein",
    "occ run W1": "run_length_ones_wasserstein"})

print("\n== long-range (long16.py, standard windows): read-mean SD ratio; co-accessibility by distance (raw / centred)")
long = {"eta0": f"{M}/long16_flow_e25.json", "masked": f"{M}/long16_masked_e25.json"}
long.update({f"eta{e}": f"{X}/long16_std_flow_e25_eta{e}.json" for e in ETAS})
DIST = (200, 1000, 2000, 5000, 10000)
obs = None
for name in RUNS:
    p = long[name]
    if not os.path.exists(p):
        print(f"  {name:8s} missing")
        continue
    d = next(iter(json.load(open(p)).values()))
    idx = [d["distance_bp"].index(x) for x in DIST]
    obs = d
    print(f"  {name:8s} SD ratio {d['read_mean_sd_ratio_median']:.3f}  raw " + " ".join(f"{d['model_raw'][i]:+.3f}" for i in idx)
          + "  centred " + " ".join(f"{d['model_centred'][i]:+.3f}" for i in idx))
if obs is not None:
    print(f"  {'observed':8s} {'':14s}  raw " + " ".join(f"{obs['obs_raw'][i]:+.3f}" for i in idx)
          + "  centred " + " ".join(f"{obs['obs_centred'][i]:+.3f}" for i in idx) + f"   (distances {DIST})")

print("\n== binned 100 bp co-accessibility (binned_cov.py): corr-of-corr by band (median; paired diff vs eta0)")
bt = pd.read_csv(f"{M}/binned_cov_100.tsv", sep="\t", header=[0, 1], index_col=0)
binned = {"eta0": bt["flow_e25"], "masked": bt["masked_e25"]}
for e in ETAS:
    p = f"{X}/binned_cov_100_flow_e25_eta{e}.tsv"
    binned[f"eta{e}"] = pd.read_csv(p, sep="\t", header=[0, 1], index_col=0)[f"flow_e25_eta{e}"] if os.path.exists(p) else None
binned = {k: binned[k] for k in RUNS}
table("binned 100 bp", binned, {n: n for n in ("partial_dt_le500", "partial_dt_500_2k", "raw_gt2k", "partial_gt2k")})
print("  mean pair r beyond 2 kb (raw / partial): " + "  ".join(
    f"{k} {d['model_r_raw_gt2k'].median():+.4f}/{d['model_r_partial_gt2k'].median():+.4f}" for k, d in binned.items() if d is not None)
      + f"  observed {bt['flow_e25']['obs_r_raw_gt2k'].median():+.4f}/{bt['flow_e25']['obs_r_partial_gt2k'].median():+.4f}")

print("\n== CRE pairs, pair-dense windows: Spearman of sampled vs observed partial r; diff vs eta0 [95% paired bootstrap]")
pairs = {"eta0": f"{P}/long16_pairs_pairs_flow_e25.tsv", "masked": f"{P}/long16_pairs_pairs_masked_e25.tsv"}
pairs.update({f"eta{e}": f"{X}/long16_pairs_flow_e25_eta{e}_pairs_flow_e25_eta{e}.tsv" for e in ETAS})
tabs = {k: pd.read_csv(p, sep="\t", index_col=0) for k, p in pairs.items() if os.path.exists(p)}
ref = tabs["eta0"]
rng = np.random.default_rng(0)
for subset in ("all", ">=75 molecules", "5-10 kb"):
    print(f"  {subset}")
    for name in RUNS:
        if name not in tabs:
            print(f"    {name:8s} missing")
            continue
        t = tabs[name]
        i = t.index.intersection(ref.index)
        t, r = t.loc[i], ref.loc[i]
        k = {"all": t.index == t.index, ">=75 molecules": t.n_molecules >= 75,
             "5-10 kb": (t.distance >= 5000) & (t.distance < 10000)}[subset]
        x, y, o = t.sampled_partial_r[k].values, r.sampled_partial_r[k].values, t.partial_r[k].values
        s = stats.spearmanr(x, o)[0]
        line = f"    {name:8s} n {k.sum():5d}  Spearman {s:.3f}  mean sampled r {x.mean():+.4f} (obs {o.mean():+.4f})  SD {x.std():.4f}"
        if name != "eta0":
            boots = []
            for _ in range(1000):
                j = rng.integers(0, len(x), len(x))
                boots.append(stats.spearmanr(x[j], o[j])[0] - stats.spearmanr(y[j], o[j])[0])
            lo, hi = np.percentile(boots, [2.5, 97.5])
            line += f"  diff {s - stats.spearmanr(y, o)[0]:+.3f} [{lo:+.3f}, {hi:+.3f}]  ~eta0 {stats.spearmanr(x, y)[0]:.3f}"
        print(line, flush=True)
