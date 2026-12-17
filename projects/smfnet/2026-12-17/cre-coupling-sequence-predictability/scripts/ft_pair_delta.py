"""Is the partner-only fine-tune's change in sampled pair coupling pair-specific or global? Per pair,
partner vs control sampled partial r (shared sampling seed): fit partner = a + b * control, then test
whether the residual (what the partner run does beyond rescaling the control) tracks the observed
coupling. Also the strong tail selected on observed half 1 and scored on half 2 (no selection bias).
Usage: python ft_pair_delta.py"""

import numpy as np
import pandas as pd
from scipy import stats

R = "/scratch/users/diamant/smfnet_figwig"
for split, d in (("val", f"{R}/eval16_pairs"), ("train", f"{R}/eval16_pairs_train")):
    c = pd.read_csv(f"{d}/long16_ft_control_pairs_ft_control.tsv", sep="\t", index_col=0)
    p = pd.read_csv(f"{d}/long16_ft_partner_pairs_ft_partner.tsv", sep="\t", index_col=0)
    keep = c.sampled_partial_r.notna() & p.sampled_partial_r.notna() & c.partial_r.notna()
    c, p = c[keep], p[keep]
    x, y, obs = c.sampled_partial_r.values, p.sampled_partial_r.values, c.partial_r.values
    b, a = np.polyfit(x, y, 1)
    resid = y - (a + b * x)
    delta = y - x
    rho = lambda u, v: stats.spearmanr(u, v, nan_policy="omit")[0]
    rng = np.random.default_rng(0)
    boot = []
    for _ in range(1000):
        i = rng.integers(0, len(x), len(x))
        boot.append(rho(resid[i], obs[i]))
    lo, hi = np.percentile(boot, [2.5, 97.5])
    print(f"=== {split}: {len(x)} pairs")
    print(f"  mean sampled r: control {x.mean():.4f}  partner {y.mean():.4f}  observed {obs.mean():.4f}")
    print(f"  fit partner = {a:+.4f} + {b:.3f} * control   (Pearson control~partner {np.corrcoef(x, y)[0, 1]:.3f})")
    print(f"  SD of delta {delta.std():.4f}, of residual {resid.std():.4f}")
    print(f"  Spearman(residual, observed) {rho(resid, obs):+.3f} [{lo:+.3f}, {hi:+.3f}]")
    print(f"  Spearman(delta, observed) {rho(delta, obs):+.3f}; Spearman(delta, control) {rho(delta, x):+.3f}")
    raw_c, raw_p = c.sampled_raw_r.values, p.sampled_raw_r.values
    print(f"  mean sampled raw r: control {raw_c.mean():.4f}  partner {raw_p.mean():.4f}  observed {c.raw_r.mean():.4f}")
    for thr in (0.01, 0.001):
        m = (c.pvalue_half1 < thr) & (c.partial_r_half1 > 0)
        print(f"  half-1 p < {thr} and r > 0 (n {m.sum()}): observed half 2 {c.partial_r_half2[m].mean():.3f}"
              f"  control {x[m.values].mean():.3f}  partner {y[m.values].mean():.3f}")
    for kind in ("CTCF-other", "other-other"):
        m = (c.kind == kind).values
        print(f"  {kind} (n {m.sum()}): slope {np.polyfit(x[m], y[m], 1)[0]:.3f}, mean delta {delta[m].mean():+.4f}")
    for lo_d, hi_d in ((2000, 5000), (5000, 10000), (10000, 15000)):
        m = ((c.distance >= lo_d) & (c.distance < hi_d)).values
        print(f"  {lo_d // 1000}-{hi_d // 1000} kb (n {m.sum()}): mean delta {delta[m].mean():+.4f}, "
              f"control mean {x[m].mean():.4f}")
