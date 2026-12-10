"""Summary of pairs_haplotype.py: split-half ceilings and model Spearman for the observed pair partial
r with and without the haplotype removed, the haplotype component's size and reliability, and how
common allele-specific accessibility (ASA) is at the elements.

Usage: python summarize_haplotype.py PAIRS_HAPLOTYPE.tsv LABEL=LONG16_PAIRS.tsv [...]
"""

import sys

import numpy as np
import pandas as pd
from scipy import stats

from smf_net.evaluation.cre_pairs import benjamini_hochberg

t = pd.read_csv(sys.argv[1], sep="\t", index_col=0)
models = {}
for spec in sys.argv[2:]:
    lab, path = spec.split("=", 1)
    m = pd.read_csv(path, sep="\t", index_col=0)
    models[lab] = m.set_index(["chrom", "p", "q"]).sampled_partial_r
t = t.set_index(["chrom", "p", "q"], drop=False)
for lab, m in models.items():
    t[f"model_{lab}"] = m.reindex(t.index)
V = ("base", "hap", "within")
cols = [f"r_{v}{s}" for v in V for s in ("", "_half1", "_half2")] + [f"model_{lab}" for lab in models]
S = t.dropna(subset=cols)
z = lambda r: np.arctanh(np.clip(r, -0.999999, 0.999999))  # noqa: E731
brown = lambda c: 2 * c / (1 + c) if c > 0 else np.nan  # noqa: E731


def ceilings(d, v):
    a, b = z(d[f"r_{v}_half1"]), z(d[f"r_{v}_half2"])
    rel = brown(np.corrcoef(a, b)[0, 1])
    rel_s = brown(stats.spearmanr(a, b)[0])
    return rel, np.sqrt(rel), np.sqrt(rel_s)


def table(d, title):
    print(f"\n{title}: {len(d)} pairs (median tagged molecules {d.n_tagged.median():.0f})")
    print(f"  {'observed r':12s}{'SD':>7s}{'reliab':>8s}{'reliable SD':>12s}{'ceil P':>8s}{'ceil S':>8s}"
          + "".join(f"{lab + ' S':>12s}{'/ceil':>7s}" for lab in models))
    for v in V:
        rel, cp, cs = ceilings(d, v)
        sd = d[f"r_{v}"].std()
        s = f"  {v:12s}{sd:>7.4f}{rel:>8.3f}{sd * np.sqrt(max(rel, 0)):>12.4f}{cp:>8.3f}{cs:>8.3f}"
        for lab in models:
            rho = stats.spearmanr(d[f"model_{lab}"], d[f"r_{v}"])[0]
            s += f"{rho:>12.4f}{rho / cs:>7.2f}"
        print(s)
    dd = d.r_base - d.r_hap
    dh = [d[f"r_base_half{k}"] - d[f"r_hap_half{k}"] for k in (1, 2)]
    print(f"  haplotype component r_base - r_hap: SD {dd.std():.4f}, mean {dd.mean():+.4f}, split-half r "
          f"{np.corrcoef(*dh)[0, 1]:.3f}; corr(r_base, r_hap) {np.corrcoef(d.r_base, d.r_hap)[0, 1]:.3f}")


print(f"all pairs {len(t)}; recomputed = table partial r: max diff {(t.partial_r - t.check_partial_r).abs().max():.2e}")
print(f"tagged share of molecules: median {np.median(t.n_tagged / t.n_all):.3f}; pairs with all variants and both "
      f"haplotypes (>= 10 molecules each, >= 5 per half): {len(S)}")
table(S, "all usable pairs")
table(S[S.n_tagged >= 75], ">= 75 tagged molecules")

# ASA at the elements (unique elements; the first pair's estimate)
el = pd.concat([S[["chrom", "p", "asa_p", "asa_p_p"]].set_axis(["chrom", "pos", "asa", "pval"], axis=1),
                S[["chrom", "q", "asa_q", "asa_p_q"]].set_axis(["chrom", "pos", "asa", "pval"], axis=1)])
el = el.drop_duplicates(["chrom", "pos"]).reset_index(drop=True)
el["qval"] = benjamini_hochberg(el.pval.to_numpy())
print(f"\nelements {len(el)}: ASA p < 0.05 {np.mean(el.pval < 0.05):.3f} (null 0.05), p < 0.01 {np.mean(el.pval < 0.01):.3f}, "
      f"BH q < 0.1 {np.mean(el.qval < 0.1):.3f}; |hap1 - hap2| median {el.asa.abs().median():.3f}")
both = (S.asa_p_p < 0.05) & (S.asa_p_q < 0.05)
print(f"pairs with both elements ASA p < 0.05: {both.sum()} ({both.mean():.3f}); "
      f"product of allelic differences vs haplotype component: Spearman "
      f"{stats.spearmanr(S.asa_p * S.asa_q, S.r_base - S.r_hap)[0]:.3f}")
if both.sum() >= 30:
    d = S[both]
    print("  in those pairs: " + ", ".join(f"{v} mean r {d[f'r_{v}'].mean():+.4f}" for v in V) + "; "
          + ", ".join(f"{lab} S vs base {stats.spearmanr(d[f'model_{lab}'], d.r_base)[0]:.3f} / hap "
                      f"{stats.spearmanr(d[f'model_{lab}'], d.r_hap)[0]:.3f}" for lab in models))
for lo, hi in ((2000, 5000), (5000, 10000), (10000, 15001)):
    d = S[(S.distance >= lo) & (S.distance < hi)]
    rb, rh = ceilings(d, "base")[2], ceilings(d, "hap")[2]
    print(f"  {lo // 1000}-{hi // 1000} kb ({len(d)}): Spearman ceiling base {rb:.3f} hap {rh:.3f}; "
          + ", ".join(f"{lab} {stats.spearmanr(d[f'model_{lab}'], d.r_base)[0]:.3f} / "
                      f"{stats.spearmanr(d[f'model_{lab}'], d.r_hap)[0]:.3f}" for lab in models))
