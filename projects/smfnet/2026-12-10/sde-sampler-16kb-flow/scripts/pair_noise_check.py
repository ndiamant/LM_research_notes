"""Model-side sampling noise of the sampled CRE-pair partial r, measured from repeated sampling runs of
the same model (flow e25: ODE and SDE eta 0.25 / 0.5 / 1.0 on the same pair-dense windows, 512 reads
each). For two runs x, y with a shared signal: cov(x, y) = signal variance, var(x) - cov = noise
variance. Compared with the 1/(N - 3) noise the 512-read ceiling assumes.
Usage: python pair_noise_check.py"""

import itertools
import os

import numpy as np
import pandas as pd

S = os.environ["SCRATCH"] + "/smfnet_figwig"
runs = {"eta0": f"{S}/eval16_pairs/long16_pairs_pairs_flow_e25.tsv"}
runs.update({f"eta{e}": f"{S}/eval16_sde/long16_pairs_flow_e25_eta{e}_pairs_flow_e25_eta{e}.tsv" for e in ("0.25", "0.5", "1.0")})
r = pd.DataFrame({k: pd.read_csv(p, sep="\t", index_col=0).sampled_partial_r for k, p in runs.items()}).dropna()
obs = pd.read_csv(runs["eta0"], sep="\t", index_col=0).loc[r.index]
print(f"{len(r)} pairs; assumed noise variance 1/(512-3) = {1 / 509:.5f} (SD {509 ** -0.5:.4f})")
for a, b in itertools.combinations(r.columns, 2):
    c = np.cov(r[a], r[b])
    print(f"  {a:8s} {b:8s} Pearson {np.corrcoef(r[a], r[b])[0, 1]:.3f}  signal var {c[0, 1]:.5f} (SD {c[0, 1] ** 0.5:.4f})  "
          f"noise var {(c[0, 0] + c[1, 1]) / 2 - c[0, 1]:.5f} (SD {((c[0, 0] + c[1, 1]) / 2 - c[0, 1]) ** 0.5:.4f})")
# observed reliable SD (split halves, Pearson on r)
h = obs[["partial_r_half1", "partial_r_half2"]].dropna()
rh = np.corrcoef(h.partial_r_half1, h.partial_r_half2)[0, 1]
rel = 2 * rh / (1 + rh)
print(f"observed partial r: SD {obs.partial_r.std():.4f}, split-half Pearson reliability {rel:.3f}, reliable SD {obs.partial_r.std() * rel ** 0.5:.4f}")
# model signal vs observed: correlation of the mean over runs with observed, and the disattenuated value
m = r.mean(1)
print(f"mean of 4 runs vs observed: Pearson {np.corrcoef(m, obs.partial_r)[0, 1]:.3f}, Spearman {m.corr(obs.partial_r, method='spearman'):.3f}; "
      f"single run (eta0) Spearman {r.eta0.corr(obs.partial_r, method='spearman'):.3f}")
