"""Summarise cre_contrast.py output: how big the between-condition contrast is at CREs."""

import sys

import numpy as np
import pandas as pd
from scipy.stats import norm

df = pd.read_csv(sys.argv[1], sep="\t", comment="#")
n = len(df)
z = df["z"].to_numpy()
p = 2 * norm.sf(np.abs(z))
order = np.sort(p)
bh = order <= 0.05 * np.arange(1, n + 1) / n
n_fdr = int(np.max(np.nonzero(bh)[0]) + 1) if bh.any() else 0
se2 = df["var0"] / df["n0"] + df["var1"] / df["n1"]
signal_var = df["diff"].var() - se2.mean()
mol_sd = np.sqrt(((df["var0"] + df["var1"]) / 2).mean())
print(f"CREs with >= min molecules in both conditions: {n}")
print(f"molecules per CRE, median: cond0 {df['n0'].median():.0f}, cond1 {df['n1'].median():.0f}")
print(f"mean accessible fraction: cond0 {df['mean0'].mean():.4f}, cond1 {df['mean1'].mean():.4f}")
print(f"flank m6A rate (labelling/background), median: cond0 {df['flank_rate0'].median():.4f}, "
      f"cond1 {df['flank_rate1'].median():.4f}")
print(f"diff (cond1 - cond0): mean {df['diff'].mean():+.4f}, sd {df['diff'].std():.4f}, "
      f"median SE {np.sqrt(se2).median():.4f}")
print(f"mean z^2 {np.mean(z**2):.3f} (1 under no contrast); |z| > 3: {np.mean(np.abs(z) > 3):.4f} "
      f"(0.0027 null); BH FDR 5%: {n_fdr} CREs ({n_fdr / n:.2%})")
zc = (df["diff"] - df["diff"].median()) / np.sqrt(se2)
pc = 2 * norm.sf(np.abs(zc.to_numpy()))
bhc = np.sort(pc) <= 0.05 * np.arange(1, n + 1) / n
n_fdr_c = int(np.max(np.nonzero(bhc)[0]) + 1) if bhc.any() else 0
print(f"centred on the median diff (global shift removed): mean z^2 {np.mean(zc**2):.3f}; "
      f"|z| > 3: {np.mean(np.abs(zc) > 3):.4f}; BH FDR 5%: {n_fdr_c} CREs ({n_fdr_c / n:.2%})")
print(f"true-diff sd (excess over noise): {np.sqrt(max(signal_var, 0)):.4f}; "
      f"between-molecule sd within a CRE: {mol_sd:.4f}; ratio {np.sqrt(max(signal_var, 0)) / mol_sd:.3f}")
print(f"corr(diff, flank rate diff): {np.corrcoef(df['diff'], df['flank_rate1'] - df['flank_rate0'])[0, 1]:+.3f}")
for name, gain, calls in [("core", "core_cv_gain", "core_calls"), ("flank", "flank_cv_gain", "flank_calls"),
                          ("core, labels permuted", "perm_core_cv_gain", "core_calls")]:
    print(f"CV log-lik gain of condition-specific rates, {name}: "
          f"{1000 * df[gain].sum() / df[calls].sum():+.4f} mnats/call, "
          f"{np.mean(df[gain] > 0):.1%} of CREs positive")
excess = df["core_cv_gain"] - df["perm_core_cv_gain"]
print(f"core gain over permuted, per call: {1000 * excess.sum() / df['core_calls'].sum():+.4f} mnats "
      f"(top 1% of CREs hold {np.sort(excess)[::-1][: max(n // 100, 1)].sum() / max(excess.sum(), 1e-9):.1%} of it)")
