"""Test whether b_m should be more local within reads, or whether:
(a) non-linear global b_m (vs linear b_m) is what mattered, and
(b) local flank 'level' beyond global b_m carries biological multi-kb chromatin variation
    (and/or neighbouring CREs) that is shared with scATAC.

Three direct checks on GM12878 val chroms (chr8, chr20):
1. Check whether the component removed by local 'level' (r_b_poly3 - r_lb_poly3)
   correlates positively with scATAC r (using saved pair table).
2. Measure within-molecule spatial variation of pure-background accessibility along
   long (>=16 kb) chr20 molecules (4 kb background chunks, adjacent vs distant).
3. On chr8+chr20 val pairs, compare:
   - global b_m (poly3)
   - local pure-background level (4 kb pad, excluding ALL active cCREs +-500 bp) + global b_m
   - local all-site level (4 kb pad, excluding only p,q +-300 bp, as in cre_pairs.py) + global b_m
   against scATAC r and split-half reliability.
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from smf_net.figwig_data import MoleculeLanes

OUT_DIR = Path("/home/users/diamant/.gemini/antigravity-cli/brain/2894ea4b-b31f-4e49-8915-a562f8659c48/scratch/scatac_fs_out")
CANDIDATES_BED = Path("/scratch/groups/btrippe/ndiamant/fiberseq/GM12878/candidates.bed")
FIGWIG_DIR = Path("/scratch/users/diamant/fiberseq/GM12878/figwig")
EFF_DIR = Path("/scratch/users/diamant/fiberseq/GM12878/efficiency")
SCATAC_PAIRS_TSV = Path("/scratch/users/diamant/smfnet_figwig/long_range/scatac/pairs_fs250_pileup_hw250_7runs_raw50/scatac_pairs.tsv")

# ---------------------------------------------------------------------------
# 1. Decompose saved pair table: does (r_b_poly3 - r_lb_poly3) track scATAC?
# ---------------------------------------------------------------------------
pdf = pd.read_csv(OUT_DIR / "pairs_chr8_chr20_bm_comparison.tsv", sep="\t")
el = pd.read_csv(OUT_DIR / "elements_chr8_chr20_hw250.tsv", sep="\t")
el_key = el.set_index(["chrom", "centre"])[["p_b0_fix1", "beta_b"]]
pdf = pdf.join(el_key.add_suffix("_p"), on=["chrom", "p"]).join(el_key.add_suffix("_q"), on=["chrom", "q"])
ok = pdf["scatac_r"].notna() & pdf["r_b_poly3"].notna() & pdf["r_lb_poly3"].notna() & pdf["p_b0_fix1_p"].notna() & pdf["p_b0_fix1_q"].notna()
p_sub = pdf.loc[ok].copy()

diff_local = p_sub["r_b_poly3"] - p_sub["r_lb_poly3"]
diff_local_lin = p_sub["r_b_lin"] - p_sub["r_lb_lin"]
diff_nonlin = p_sub["r_b_poly3"] - p_sub["r_b_lin"]
# Split-half of diff_local!
diff_local_h1 = p_sub["r1_b_poly3"] - p_sub["r1_lb_poly3"]
diff_local_h2 = p_sub["r2_b_poly3"] - p_sub["r2_lb_poly3"]
diff_nonlin_h1 = p_sub["r1_b_poly3"] - p_sub["r1_b_lin"]
diff_nonlin_h2 = p_sub["r2_b_poly3"] - p_sub["r2_b_lin"]

print("=== 1. SAVED PAIR DECOMPOSITION (n=" + str(len(p_sub)) + ") ===")
for lbl, v, h1, h2 in [
    ("Local component (b_poly3 - lb_poly3)", diff_local, diff_local_h1, diff_local_h2),
    ("Local component (b_lin   - lb_lin)  ", diff_local_lin, p_sub["r1_b_lin"] - p_sub["r1_lb_lin"], p_sub["r2_b_lin"] - p_sub["r2_lb_lin"]),
    ("Nonlin b_m delta (b_poly3 - b_lin)  ", diff_nonlin, diff_nonlin_h1, diff_nonlin_h2),
]:
    sh = stats.spearmanr(h1, h2, nan_policy="omit").statistic
    sp = stats.spearmanr(v, p_sub["scatac_r"])
    pr = stats.pearsonr(v, p_sub["scatac_r"])
    print(f"  {lbl}: mean={v.mean():+.4f}, sd={v.std():.4f}, SH_Sp={sh:+.4f}, Sp(scATAC)={sp.statistic:+.4f} (p={sp.pvalue:.2e}), Pr={pr.statistic:+.4f}")

# Control for marginal openness & distance on diff_local vs scatac_r
log_dp = np.log(p_sub["scatac_counts_p"] / p_sub["scatac_cells"] + 1e-4)
log_dq = np.log(p_sub["scatac_counts_q"] / p_sub["scatac_cells"] + 1e-4)
sqrt_dd = np.sqrt((p_sub["scatac_counts_p"] / p_sub["scatac_cells"]) * (p_sub["scatac_counts_q"] / p_sub["scatac_cells"]))
X_cov = np.column_stack([
    np.ones(len(p_sub)), log_dp, log_dq, log_dp * log_dq,
    p_sub["p_b0_fix1_p"], p_sub["p_b0_fix1_q"], sqrt_dd, np.log(p_sub["distance"])
])

def rank_partial_p(a: np.ndarray, b: np.ndarray, X: np.ndarray) -> tuple[float, float]:
    ra = stats.rankdata(a)
    rb = stats.rankdata(b)
    ea = ra - X @ np.linalg.lstsq(X, ra, rcond=None)[0]
    eb = rb - X @ np.linalg.lstsq(X, rb, rcond=None)[0]
    r, p = stats.pearsonr(ea, eb)
    return float(r), float(p)

r_dl_p, p_dl_p = rank_partial_p(diff_local.to_numpy(), p_sub["scatac_r"].to_numpy(), X_cov)
r_nl_p, p_nl_p = rank_partial_p(diff_nonlin.to_numpy(), p_sub["scatac_r"].to_numpy(), X_cov)
print(f"  Partial Sp(local component, scATAC | open+dist)   = {r_dl_p:+.4f} (p={p_dl_p:.2e})")
print(f"  Partial Sp(nonlin b_m delta, scATAC | open+dist)  = {r_nl_p:+.4f} (p={p_nl_p:.2e})")

# ---------------------------------------------------------------------------
# 2. Build active-cCRE mask for chr8 and chr20 (+-500 bp around all active cCREs)
# ---------------------------------------------------------------------------
active_by_chrom: dict[str, list[int]] = {"chr8": [], "chr20": []}
with open(CANDIDATES_BED) as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) >= 5 and f[4] == "active" and f[0] in active_by_chrom:
            active_by_chrom[f[0]].append((int(f[1]) + int(f[2])) // 2)

lanes_by_chrom: dict[str, MoleculeLanes] = {}
cre_mask_by_chrom: dict[str, np.ndarray] = {}
for chrom in ("chr8", "chr20"):
    lanes = MoleculeLanes(FIGWIG_DIR / f"{chrom}.fw")
    lanes.attach_efficiency(EFF_DIR)
    lanes_by_chrom[chrom] = lanes
    mask = np.zeros(lanes.chrom_length, dtype=bool)
    for c in active_by_chrom[chrom]:
        mask[max(c - 500, 0) : min(c + 500, lanes.chrom_length)] = True
    cre_mask_by_chrom[chrom] = mask

# ---------------------------------------------------------------------------
# 2b. Within-molecule spatial drift of pure-background accessibility (chr20)
# ---------------------------------------------------------------------------
print("\n=== 2. WITHIN-MOLECULE SPATIAL CORRELATION OF PURE-BACKGROUND m6A (chr20, 4 kb chunks) ===")
lanes20 = lanes_by_chrom["chr20"]
mask20 = cre_mask_by_chrom["chr20"]
lengths = lanes20.end - lanes20.start
long_idx = np.flatnonzero((lengths >= 18000) & (~np.isnan(lanes20.efficiency)))
rng = np.random.default_rng(1)
sample_mols = rng.choice(long_idx, size=min(4000, len(long_idx)), replace=False)

# For each molecule, split [start+1000, start+17000) into 4 contiguous 4 kb chunks (pure bg only)
# Compute excess above global predicted bg rate? Or residual after regressing out global b_m across molecules!
chunk_rates = []
chunk_n = []
chunk_b = []
chunk_pos = []
for m in sample_mols:
    s = int(lanes20.start[m]) + 1000
    e = s + 16000
    if e > lanes20.chrom_length:
        continue
    calls = lanes20.calls(np.array([m]), s, 16000).numpy()[0]
    bg_ok = ~mask20[s:e]
    calls = np.where(bg_ok, calls, -1)
    c4 = calls.reshape(4, 4000)
    n4 = (c4 != -1).sum(axis=1)
    if (n4 < 400).any():
        continue
    k4 = (c4 == 0).sum(axis=1)
    chunk_rates.append(k4 / n4)
    chunk_n.append(n4)
    chunk_b.append(float(lanes20.efficiency[m]))
    chunk_pos.append(s)

R = np.array(chunk_rates)  # [M, 4]
N = np.array(chunk_n)      # [M, 4]
B = np.array(chunk_b)      # [M]
print(f"  Sampled {len(R):,} long (>=18 kb) chr20 molecules with >=400 pure-bg A/T calls per 4 kb chunk")
print(f"  Mean chunk rate = {R.mean():.4f}, across-mol SD = {R.std():.4f}")

# Regress each chunk on cubic polynomial of global b_m to get within-molecule residuals beyond global b_m
Xb = np.column_stack([np.ones(len(B)), B, B**2, B**3])
Res = np.zeros_like(R)
for j in range(4):
    Res[:, j] = R[:, j] - Xb @ np.linalg.lstsq(Xb, R[:, j], rcond=None)[0]

# Expected binomial variance per chunk
var_binom = float(np.mean(R * (1.0 - R) / N))
var_res_total = float(np.mean(np.var(Res, axis=0)))
# Pairwise correlation of residuals at lag 1 (4 kb), lag 2 (8 kb), lag 3 (12 kb)
lag1 = [np.corrcoef(Res[:, j], Res[:, j + 1])[0, 1] for j in range(3)]
lag2 = [np.corrcoef(Res[:, j], Res[:, j + 2])[0, 1] for j in range(2)]
lag3 = [np.corrcoef(Res[:, 0], Res[:, 3])[0, 1]]
# Also compare raw correlation (before removing b_m)
raw_lag1 = [np.corrcoef(R[:, j], R[:, j + 1])[0, 1] for j in range(3)]
raw_lag3 = [np.corrcoef(R[:, 0], R[:, 3])[0, 1]]
# And check locus-level mean (does different genomic region explain lag correlation? Subtract molecule-position effect?
# Wait: compare Res correlation to same-locus DIFFERENT molecules! Let's check quickly using adjacent pairs on same locus)
print(f"  Raw chunk-chunk corr: lag 4kb={np.mean(raw_lag1):.4f}, lag 12kb={np.mean(raw_lag3):.4f}")
print(f"  After cubic global b_m removal:")
print(f"    Residual variance = {var_res_total:.6f} (SD={math.sqrt(var_res_total):.4f}) vs binomial noise = {var_binom:.6f} (SD={math.sqrt(var_binom):.4f})")
print(f"    Excess non-binomial SD = {math.sqrt(max(var_res_total - var_binom, 0)):.4f}")
print(f"    Chunk-chunk residual corr: lag 4kb={np.mean(lag1):+.4f}, lag 8kb={np.mean(lag2):+.4f}, lag 12kb={np.mean(lag3):+.4f}")

# Check if residual corr is due to genomic position (different loci having different background m6A)
# Measure on molecules spanning the SAME fixed 16 kb windows!
# Pick 200 non-overlapping 16 kb windows on chr20 with >=30 spanning molecules
win_lag1, win_lag2, win_lag3, win_raw1, win_raw3 = [], [], [], [], []
win_var_res, win_var_bin = [], []
for start_pos in range(1_000_000, lanes20.chrom_length - 1_000_000, 150_000):
    mols = lanes20.overlapping(start_pos, start_pos + 16000, 16000)
    if len(mols) < 35:
        continue
    b_w = lanes20.efficiency[mols]
    ok_w = ~np.isnan(b_w)
    mols, b_w = mols[ok_w], b_w[ok_w].astype(np.float64)
    if len(mols) < 35:
        continue
    calls = lanes20.calls(mols, start_pos, 16000).numpy()
    bg_ok = ~mask20[start_pos : start_pos + 16000]
    calls = np.where(bg_ok[None, :], calls, -1)
    c4 = calls.reshape(len(mols), 4, 4000)
    n4 = (c4 != -1).sum(axis=2)
    ok_m = (n4 >= 400).all(axis=1)
    if ok_m.sum() < 35:
        continue
    c4, n4, b_w = c4[ok_m], n4[ok_m], b_w[ok_m]
    r4 = (c4 == 0).sum(axis=2) / n4
    Xw = np.column_stack([np.ones(len(b_w)), b_w, b_w**2, b_w**3])
    res4 = np.column_stack([r4[:, j] - Xw @ np.linalg.lstsq(Xw, r4[:, j], rcond=None)[0] for j in range(4)])
    win_raw1.append(np.mean([np.corrcoef(r4[:, j], r4[:, j + 1])[0, 1] for j in range(3)]))
    win_raw3.append(np.corrcoef(r4[:, 0], r4[:, 3])[0, 1])
    win_lag1.append(np.mean([np.corrcoef(res4[:, j], res4[:, j + 1])[0, 1] for j in range(3)]))
    win_lag2.append(np.mean([np.corrcoef(res4[:, j], res4[:, j + 2])[0, 1] for j in range(2)]))
    win_lag3.append(np.corrcoef(res4[:, 0], res4[:, 3])[0, 1])
    win_var_res.append(float(np.mean(np.var(res4, axis=0))))
    win_var_bin.append(float(np.mean(r4 * (1.0 - r4) / n4)))

print(f"\n  SAME-LOCUS check ({len(win_lag1)} fixed 16 kb chr20 windows, controlling for genomic position):")
print(f"    Raw chunk-chunk corr     : lag 4kb={np.mean(win_raw1):+.4f}, lag 12kb={np.mean(win_raw3):+.4f}")
print(f"    After cubic global b_m   : lag 4kb={np.mean(win_lag1):+.4f}, lag 8kb={np.mean(win_lag2):+.4f}, lag 12kb={np.mean(win_lag3):+.4f}")
print(f"    Mean residual SD={math.sqrt(np.mean(win_var_res)):.4f} vs binomial SD={math.sqrt(np.mean(win_var_bin)):.4f}")

# ---------------------------------------------------------------------------
# 3. Pair-level test: global b_m vs local PURE-BG level vs local ALL-SITE level
# ---------------------------------------------------------------------------
print("\n=== 3. PAIR-LEVEL: GLOBAL b_m vs LOCAL PURE-BG vs LOCAL ALL-SITE LEVEL (chr8+chr20) ===")
pairs_raw = pd.read_csv(SCATAC_PAIRS_TSV, sep="\t").dropna(subset=["scatac_r"]).reset_index(drop=True)
pad, exclude, h = 4000, 300, 250


def partial_r(x: np.ndarray, y: np.ndarray, X: np.ndarray) -> float:
    rx = x - X @ np.linalg.lstsq(X, x, rcond=None)[0]
    ry = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
    if rx.std() < 1e-12 or ry.std() < 1e-12:
        return math.nan
    return float(np.corrcoef(rx, ry)[0, 1])


rows = []
rng2 = np.random.default_rng(0)
for row in pairs_raw.itertuples(index=False):
    chrom = row.chrom
    p, q = int(row.p), int(row.q)
    lanes = lanes_by_chrom[chrom]
    cre_mask = cre_mask_by_chrom[chrom]
    start, end = p - pad, q + pad
    if start < 0 or end > lanes.chrom_length:
        continue
    mols = lanes.overlapping(p - h, q + h, q - p + 2 * h)
    if len(mols) < 50:
        continue
    calls = lanes.calls(mols, start, end - start).numpy()
    wp = calls[:, p - start - h : p - start + h]
    wq = calls[:, q - start - h : q - start + h]
    np_ = (wp != -1).sum(1).astype(np.float64)
    nq_ = (wq != -1).sum(1).astype(np.float64)
    kp = (wp == 0).sum(1).astype(np.float64)
    kq = (wq == 0).sum(1).astype(np.float64)

    # All-site level (excluding only p, q +-300 bp)
    rest_all = calls.copy()
    for c in (p - start, q - start):
        rest_all[:, max(c - exclude, 0) : c + exclude] = -1
    nl_all = (rest_all != -1).sum(1).astype(np.float64)
    kl_all = (rest_all == 0).sum(1).astype(np.float64)

    # Pure-background local level (excluding ALL active cCREs +-500 bp AND p, q +-500 bp)
    bg_slice = ~cre_mask[start:end]
    rest_bg = np.where(bg_slice[None, :], rest_all, -1)
    nl_bg = (rest_bg != -1).sum(1).astype(np.float64)
    kl_bg = (rest_bg == 0).sum(1).astype(np.float64)

    # Neighbouring-CRE-only local level (sites INSIDE other active cCREs in [start, end), excluding p,q)
    other_cre_slice = cre_mask[start:end].copy()
    for c in (p - start, q - start):
        other_cre_slice[max(c - 500, 0) : c + 500] = False
    n_other_cre_bp = int(other_cre_slice.sum())

    b = lanes.efficiency[mols].astype(np.float64)
    ok = (np_ >= 10) & (nq_ >= 10) & (nl_all >= 500) & (nl_bg >= 300) & (~np.isnan(b))
    if ok.sum() < 50:
        continue
    xp = kp[ok] / np_[ok]
    xq = kq[ok] / nq_[ok]
    lvl_all = kl_all[ok] / nl_all[ok]
    lvl_bg = kl_bg[ok] / nl_bg[ok]
    b = b[ok]
    n = len(xp)
    ones = np.ones(n)

    X_b3 = np.column_stack([ones, b, b**2, b**3])
    X_bg_only = np.column_stack([ones, lvl_bg, lvl_bg**2, lvl_bg**3])
    X_b3_bg = np.column_stack([ones, b, b**2, b**3, lvl_bg])
    X_b3_all = np.column_stack([ones, b, b**2, b**3, lvl_all])
    X_all_only = np.column_stack([ones, lvl_all, lvl_all**2, lvl_all**3])

    perm = rng2.permutation(n)
    h1, h2 = perm[: n // 2], perm[n // 2 :]

    rec = {
        "chrom": chrom,
        "p": p,
        "q": q,
        "distance": int(row.distance),
        "n_other_cre_bp": n_other_cre_bp,
        "scatac_r": float(row.scatac_r),
        "scatac_counts_p": float(row.scatac_counts_p),
        "scatac_counts_q": float(row.scatac_counts_q),
        "scatac_cells": int(row.scatac_cells),
    }
    for name, X in [
        ("global_b3", X_b3),
        ("local_bg3_only", X_bg_only),
        ("global_b3+local_bg", X_b3_bg),
        ("global_b3+local_all", X_b3_all),
        ("local_all3_only", X_all_only),
    ]:
        rec[f"r_{name}"] = partial_r(xp, xq, X)
        rec[f"r1_{name}"] = partial_r(xp[h1], xq[h1], X[h1])
        rec[f"r2_{name}"] = partial_r(xp[h2], xq[h2], X[h2])
    rows.append(rec)

df3 = pd.DataFrame(rows)
df3 = df3.join(el_key.add_suffix("_p"), on=["chrom", "p"]).join(el_key.add_suffix("_q"), on=["chrom", "q"])
ok3 = df3["p_b0_fix1_p"].notna() & df3["p_b0_fix1_q"].notna()
df3 = df3.loc[ok3].reset_index(drop=True)

log_dp3 = np.log(df3["scatac_counts_p"] / df3["scatac_cells"] + 1e-4)
log_dq3 = np.log(df3["scatac_counts_q"] / df3["scatac_cells"] + 1e-4)
sqrt_dd3 = np.sqrt((df3["scatac_counts_p"] / df3["scatac_cells"]) * (df3["scatac_counts_q"] / df3["scatac_cells"]))
X_cov3 = np.column_stack([
    np.ones(len(df3)), log_dp3, log_dq3, log_dp3 * log_dq3,
    df3["p_b0_fix1_p"], df3["p_b0_fix1_q"], sqrt_dd3, np.log(df3["distance"])
])

print(f"n = {len(df3):,} pairs (with >=300 pure-bg flank calls):")
print(f"{'Covariate set':<24s} {'Mean r':>8s} {'SH Sp':>8s} {'Reliab':>8s} {'Sp(scATAC)':>11s} {'Pr(scATAC)':>11s} {'Partial Sp|open+dist':>21s}")
for name in ["global_b3", "local_bg3_only", "global_b3+local_bg", "global_b3+local_all", "local_all3_only"]:
    r = df3[f"r_{name}"]
    r1 = df3[f"r1_{name}"]
    r2 = df3[f"r2_{name}"]
    sh = float(stats.spearmanr(r1, r2, nan_policy="omit").statistic)
    rel = (2 * sh) / (1 + sh) if sh > 0 else 0.0
    sp = float(stats.spearmanr(r, df3["scatac_r"]).statistic)
    pr = float(stats.pearsonr(r, df3["scatac_r"]).statistic)
    psp, _ = rank_partial_p(r.to_numpy(), df3["scatac_r"].to_numpy(), X_cov3)
    print(f"{name:<24s} {r.mean():+8.4f} {sh:8.4f} {rel:8.4f} {sp:11.4f} {pr:11.4f} {psp:21.4f}")

# Check difference between global_b3 and global_b3+local_bg (pure background local drift!)
d_bg = df3["r_global_b3"] - df3["r_global_b3+local_bg"]
d_cre = df3["r_global_b3+local_bg"] - df3["r_global_b3+local_all"]
print("\nSeparating local PURE-BG vs local OTHER-CRE components:")
for lbl, v in [
    ("Removed by local PURE-BG (global_b3 - b3+local_bg)    ", d_bg),
    ("Removed by OTHER CREs    (b3+local_bg - b3+local_all) ", d_cre),
]:
    sp = stats.spearmanr(v, df3["scatac_r"])
    psp, pp = rank_partial_p(v.to_numpy(), df3["scatac_r"].to_numpy(), X_cov3)
    print(f"  {lbl}: mean={v.mean():+.4f}, Sp(scATAC)={sp.statistic:+.4f} (p={sp.pvalue:.2e}), Partial|open+dist={psp:+.4f} (p={pp:.2e})")
