import os
"""Joint SMF / Pol2 region analysis at 1024 bp bins on dm6."""

import numpy as np

S = os.environ.get("SMFNET_SCRATCH", ".")
B = 1024
MAIN = ["chr2L", "chr2R", "chr3L", "chr3R", "chr4", "chrX"]


def load(path, ncols):
    d = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] not in MAIN:
                continue
            d[(f[0], int(f[1]))] = [float(x) if x else 0.0 for x in f[2 : 2 + ncols]]
    return d


smf = load(f"{S}/smf_bins.tsv", 3)  # nsites, sumcov, summeth
pol = load(f"{S}/pol2_bins.tsv", 5)  # nsites, sumcov, summeth, maxfrac, nhi

keys = sorted(set(smf) & set(pol))
print(f"bins with both modalities (main chroms): {len(keys)}")

chrom = np.array([k[0] for k in keys])
start = np.array([k[1] * B for k in keys])
sm = np.array([smf[k] for k in keys])
po = np.array([pol[k] for k in keys])

smf_sites, smf_cov, smf_meth = sm[:, 0], sm[:, 1], sm[:, 2]
pol_sites, pol_cov, pol_meth, pol_max, pol_hi = po[:, 0], po[:, 1], po[:, 2], po[:, 3], po[:, 4]

smf_dep = np.divide(smf_cov, smf_sites, out=np.zeros_like(smf_cov), where=smf_sites > 0)
pol_dep = np.divide(pol_cov, pol_sites, out=np.zeros_like(pol_cov), where=pol_sites > 0)
pol_rate = np.divide(pol_meth, pol_cov, out=np.zeros_like(pol_meth), where=pol_cov > 0)

bg = pol_meth.sum() / pol_cov.sum()
print(f"\ngenome-wide Pol2 background methylation rate: {bg:.5f}")
print(f"Pol2 bin-rate percentiles: " + ", ".join(
    f"p{q}={np.percentile(pol_rate, q):.4f}" for q in (50, 75, 90, 95, 99, 99.9)))

# enrichment over background
enr = pol_rate / bg
for t in (1.5, 2, 3, 5, 10):
    n = int((enr >= t).sum())
    print(f"  bins with Pol2 >= {t:4.1f}x background: {n:6d} ({100 * n / len(keys):5.2f}%)")

# --- TSS validation ---
tss = {}
with open("/g/krebs/boulanger/DB/Annotation_genome/Dmelanogaster/dm6/"
          "TSSs_CAGE_dm6_unique_All-TSSs_-500-500bp.bed") as fh:
    for line in fh:
        f = line.split("\t")
        if f[0] not in MAIN:
            continue
        mid = (int(f[1]) + int(f[2])) // 2
        tss.setdefault(f[0], []).append(mid)

tss_bins = set()
for c, mids in tss.items():
    for m in mids:
        tss_bins.add((c, m // B))
is_tss = np.array([k in tss_bins for k in keys], dtype=bool)

print(f"\nbins overlapping a CAGE TSS: {is_tss.sum()}  (of {len(keys)})")
print(f"  mean Pol2 rate at TSS bins   : {pol_meth[is_tss].sum() / pol_cov[is_tss].sum():.5f}")
print(f"  mean Pol2 rate at non-TSS    : {pol_meth[~is_tss].sum() / pol_cov[~is_tss].sum():.5f}")
print(f"  enrichment                   : "
      f"{(pol_meth[is_tss].sum() / pol_cov[is_tss].sum()) / (pol_meth[~is_tss].sum() / pol_cov[~is_tss].sum()):.2f}x")
print(f"  mean SMF meth at TSS bins    : {smf_meth[is_tss].sum() / smf_cov[is_tss].sum():.4f}")
print(f"  mean SMF meth at non-TSS     : {smf_meth[~is_tss].sum() / smf_cov[~is_tss].sum():.4f}")

# --- per chromosome ---
print(f"\n{'chrom':6} {'bins':>7} {'SMFdep':>7} {'Pol2dep':>8} {'Pol2rate':>9} "
      f"{'enr>=3x':>8} {'%':>6} {'TSSbins':>8}")
for c in MAIN:
    m = chrom == c
    n3 = int((enr[m] >= 3).sum())
    print(f"{c:6} {m.sum():7d} {smf_dep[m].mean():7.0f} {pol_dep[m].mean():8.0f} "
          f"{pol_meth[m].sum() / pol_cov[m].sum():9.5f} {n3:8d} {100 * n3 / m.sum():6.2f} "
          f"{int(is_tss[m].sum()):8d}")

# --- usable training bins: both modalities deep enough ---
print("\n--- joint usable bins (SMF dep >= 100, Pol2 dep >= 50) ---")
ok = (smf_dep >= 100) & (pol_dep >= 50)
print(f"usable bins: {ok.sum()} ({100 * ok.sum() / len(keys):.1f}%)  = {ok.sum() * B / 1e6:.1f} Mb")
for c in MAIN:
    m = (chrom == c) & ok
    n3 = int((enr[m] >= 3).sum())
    print(f"  {c:6} usable {m.sum():7d}  Pol2-signal(>=3x) {n3:6d}  TSS {int(is_tss[m].sum()):6d}")

np.savez(f"{S}/bins.npz", chrom=chrom, start=start, smf_dep=smf_dep, pol_dep=pol_dep,
         pol_rate=pol_rate, enr=enr, is_tss=is_tss, smf_sites=smf_sites, pol_sites=pol_sites,
         pol_max=pol_max, pol_hi=pol_hi)
print(f"\nsaved {S}/bins.npz")
