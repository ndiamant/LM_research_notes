"""How much of the observed CRE-pair coupling is haplotype (allele-specific accessibility)?

For each pair of a cre_pairs.tsv (build_cre_pairs.py), the same molecules and statistics as
smf_net.evaluation.cre_pairs.pair_statistics (accessible share +-100 bp at each element; level =
accessible share over the pair's span +-4 kb outside +-300 bp of both; efficiency b_m), restricted
to the haplotype-tagged molecules (HP 1/2), partial r of the two elements given:
- base:   level + efficiency (as the table, on tagged molecules only);
- hap:    level + efficiency + haplotype indicator (removes coupling from allelic differences);
- within: hap plus haplotype x level and haplotype x efficiency (separate fits per haplotype).
Each on two random halves of the molecules too (split-half ceilings). Also per element the
allelic difference in accessibility (hap1 - hap2) and its Welch t-test p-value.

Usage: python pairs_haplotype.py CRE_PAIRS.tsv FIGWIG_DIR EFFICIENCY_DIR OUT.tsv
"""

import sys

import numpy as np
import pandas as pd
from scipy import stats

from smf_net.evaluation.cre_pairs import PairTableConfig, accessible_fraction, pair_molecules, partial_correlation
from smf_net.figwig_data import open_lanes

pairs_path, figwig, eff_dir, out = sys.argv[1:]
cfg = PairTableConfig()
pairs = pd.read_csv(pairs_path, sep="\t")
lanes = open_lanes(figwig, eff_dir)
hap = {c: np.load(f"{figwig}/{c}.molecules.npz")["haplotype"] for c in pairs.chrom.unique()}

rows = []
for i, row in pairs.iterrows():
    ln, p, q = lanes[row.chrom], int(row.p), int(row.q)
    start, end = p - cfg.pad, q + cfg.pad
    mol = pair_molecules(ln, p, q, cfg.half_width)
    calls = ln.calls(mol, start, end - start).numpy()
    h = cfg.half_width
    x, nx = accessible_fraction(calls, p - start - h, p - start + h)
    y, ny = accessible_fraction(calls, q - start - h, q - start + h)
    rest = calls.copy()
    for c in (p - start, q - start):
        rest[:, max(c - cfg.exclude, 0) : c + cfg.exclude] = -1
    level, nl = accessible_fraction(rest, 0, end - start)
    eff = ln.efficiency[mol]
    ok = (nx >= cfg.min_element_calls) & (ny >= cfg.min_element_calls) & (nl >= cfg.min_level_calls) & ~np.isnan(eff)
    r_all, _ = partial_correlation(x[ok], y[ok], [level[ok], eff[ok]])
    hp = hap[row.chrom][mol]
    t = ok & (hp > 0)
    out_row = {"i": i, "check_partial_r": r_all, "n_all": int(ok.sum()), "n_tagged": int(t.sum()),
               "n_hap1": int((t & (hp == 1)).sum()), "n_hap2": int((t & (hp == 2)).sum())}
    xt, yt, lt, et, ht = x[t], y[t], level[t], eff[t], (hp[t] == 1).astype(float)
    n = len(xt)
    variants = {"base": [lt, et], "hap": [lt, et, ht], "within": [lt, et, ht, ht * lt, ht * et]}
    half = np.random.default_rng([cfg.seed, p, q]).permutation(n) < n // 2
    both = ht.sum() >= 10 and (1 - ht).sum() >= 10
    for name, cov in variants.items():
        if name != "base" and not both:
            out_row[f"r_{name}"] = out_row[f"r_{name}_half1"] = out_row[f"r_{name}_half2"] = np.nan
            continue
        out_row[f"r_{name}"] = partial_correlation(xt, yt, cov)[0] if n >= 20 else np.nan
        for k, part in enumerate((half, ~half), start=1):
            ok_k = part.sum() >= 15 and (name == "base" or (ht[part].sum() >= 5 and (1 - ht[part]).sum() >= 5))
            out_row[f"r_{name}_half{k}"] = partial_correlation(xt[part], yt[part], [c[part] for c in cov])[0] if ok_k else np.nan
    for el, v in (("p", xt), ("q", yt)):
        a, b = v[ht == 1], v[ht == 0]
        if both:
            out_row[f"asa_{el}"] = float(a.mean() - b.mean())
            out_row[f"asa_p_{el}"] = float(stats.ttest_ind(a, b, equal_var=False).pvalue)
    rows.append(out_row)
    if len(rows) % 500 == 0:
        print(len(rows), flush=True)

res = pd.DataFrame(rows).set_index("i")
pd.concat([pairs, res], axis=1).to_csv(out, sep="\t")
print("done", flush=True)
