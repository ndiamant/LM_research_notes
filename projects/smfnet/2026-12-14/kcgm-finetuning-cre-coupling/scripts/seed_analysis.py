"""Independent-seed reliability of the sampled CRE-pair partial r (flow e25, pair-dense val windows).

Inputs: long16.py pair tables (OUT_pairs_LABEL.tsv) of runs that differ only in sampling.seed.
For each pair of runs, cov(r_a, r_b) estimates the model's reproducible pair-signal variance and
var - cov the per-run sampling noise (now unbiased: independent seeds share no noise). Then:
  single-run reliability rho = signal var / (signal var + noise var),
  observed reliability from the split halves (Spearman-Brown) as pairs_compare.py,
  disattenuated correlation of the model's noise-free pair signal with the true coupling:
      corr = Pearson(sampled, observed) / sqrt(rho_model * rho_observed)
  (Pearson-based; Spearman reported alongside), and the Spearman of the seed-averaged r.

Usage: python seed_analysis.py OUT.txt SEED0.tsv SEED1.tsv [...]
"""

import itertools
import sys

import numpy as np
import pandas as pd
from scipy import stats

out, *paths = sys.argv[1:]
key = ["chrom", "p", "q"]
runs = [pd.read_csv(p, sep="\t").set_index(key) for p in paths]
common = runs[0].index
for r in runs[1:]:
    common = common.intersection(r.index)
obs = runs[0].loc[common]
S = np.column_stack([r.loc[common, "sampled_partial_r"].values for r in runs])
ok = np.isfinite(S).all(1) & np.isfinite(obs.partial_r.values) & np.isfinite(obs.partial_r_half1.values) \
    & np.isfinite(obs.partial_r_half2.values)
S, obs = S[ok], obs[ok]
y = obs.partial_r.values
lines = [f"pairs {len(y)}, runs {S.shape[1]}"]

cov, var = [], []
for a, b in itertools.combinations(range(S.shape[1]), 2):
    c = np.cov(S[:, a], S[:, b])
    cov.append(c[0, 1]); var.append((c[0, 0] + c[1, 1]) / 2)
    lines.append(f"  runs {a},{b}: Pearson {np.corrcoef(S[:, a], S[:, b])[0, 1]:.3f}, Spearman "
                 f"{stats.spearmanr(S[:, a], S[:, b])[0]:.3f}, signal SD {np.sqrt(max(c[0, 1], 0)):.4f}, "
                 f"noise SD {np.sqrt(var[-1] - c[0, 1]):.4f}")
sig, tot = np.mean(cov), np.mean(var)
rho_m = sig / tot
# observed reliability: split-half Pearson, Spearman-Brown
h = np.corrcoef(obs.partial_r_half1, obs.partial_r_half2)[0, 1]
rho_o = 2 * h / (1 + h)
hs = stats.spearmanr(obs.partial_r_half1, obs.partial_r_half2)[0]
rho_o_s = 2 * hs / (1 + hs)
lines.append(f"model: signal SD {np.sqrt(sig):.4f}, noise SD {np.sqrt(tot - sig):.4f}, single-run reliability "
             f"{rho_m:.3f}; observed: reliable SD {np.sqrt(rho_o * y.var()):.4f}, reliability (Pearson SB) "
             f"{rho_o:.3f}, (Spearman SB) {rho_o_s:.3f}")
for i in range(S.shape[1]):
    lines.append(f"  run {i}: Spearman with observed {stats.spearmanr(S[:, i], y)[0]:.3f}, "
                 f"Pearson {np.corrcoef(S[:, i], y)[0, 1]:.3f}")
p1 = np.mean([np.corrcoef(S[:, i], y)[0, 1] for i in range(S.shape[1])])
s1 = np.mean([stats.spearmanr(S[:, i], y)[0] for i in range(S.shape[1])])
avg = S.mean(1)
rho_avg = S.shape[1] * rho_m / (1 + (S.shape[1] - 1) * rho_m)
lines.append(f"average of {S.shape[1]} runs: Spearman {stats.spearmanr(avg, y)[0]:.3f}, Pearson "
             f"{np.corrcoef(avg, y)[0, 1]:.3f} (predicted from one run's Pearson {p1:.3f}: "
             f"{p1 * np.sqrt(rho_avg / rho_m):.3f})")
rho_m_s = np.mean([stats.spearmanr(S[:, a], S[:, b])[0] for a, b in itertools.combinations(range(S.shape[1]), 2)])
lines.append(f"model single-run reliability from rank agreement between seeds: {rho_m_s:.3f}")
lines.append(f"disattenuated corr(model noise-free signal, true coupling), Spearman-based: "
             f"{s1 / np.sqrt(rho_m_s * rho_o_s):.3f}  [Pearson-based {p1 / np.sqrt(rho_m * rho_o):.3f}, unstable: "
             f"heavy-tailed r make the Pearson split-half reliability noisy]")
lines.append(f"noise-free model score (Spearman vs observed with infinite reads) ~ {s1 / np.sqrt(rho_m_s):.3f}; "
             f"noise-free ceiling sqrt(rho_obs) {np.sqrt(rho_o_s):.3f}; perfect model at 512 reads "
             f"{np.sqrt(rho_o_s) * np.sqrt(rho_o_s * y.var() / (rho_o_s * y.var() + 1 / 509)):.3f}")
rng = np.random.default_rng(0)
boots = []
for _ in range(1000):
    idx = rng.integers(0, len(y), len(y))
    Sb, yb, o = S[idx], y[idx], obs.iloc[idx]
    rm = np.mean([stats.spearmanr(Sb[:, a], Sb[:, b])[0] for a, b in itertools.combinations(range(S.shape[1]), 2)])
    hb = stats.spearmanr(o.partial_r_half1, o.partial_r_half2)[0]
    ro = 2 * hb / (1 + hb)
    sb = np.mean([stats.spearmanr(Sb[:, i], yb)[0] for i in range(S.shape[1])])
    boots.append(sb / np.sqrt(max(rm, 1e-6) * max(ro, 1e-6)))
lo, hi = np.percentile(boots, [2.5, 97.5])
lines.append(f"  95% bootstrap over pairs (Spearman-based): [{lo:.3f}, {hi:.3f}]")
s = "\n".join(lines)
print(s)
open(out, "w").write(s + "\n")
