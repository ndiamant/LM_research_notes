"""Which MMD kernel on per-read CRE features carries the CRE-pair coupling signal with the least noise?

Per pair-dense val window (eval16_pairs samples), each read's features are its accessible share (+-100 bp)
at each CRE of the val pair table inside the window. "res" features remove the per-molecule level: per CRE,
a_j - (alpha_j + beta_j * level), with alpha, beta fitted on the window's observed reads and the residual
divided by its observed SD; the level is the accessible share outside +-300 bp of every CRE. These are
fixed functions of one read, so they work as kCGM features. Missing CRE values (no calls) become 0
(the level prediction). "raw" features are the shares themselves.

Kernels: energy, RBF (median heuristic mixture), soft Tanimoto (raw shares; and residuals split into
positive and negative parts), quadratic (x.y)^2, pair-product (the cross terms of the quadratic,
sum_{i<j} x_i x_j y_i y_j: MMD^2 = squared distance of the off-diagonal second moments), pair-energy
(sum over CRE pairs of the energy kernel on the 2-d (x_i, x_j)).

Tests (all MMD^2 are unbiased U-statistics; a z-score is the mean over windows / its SE, so the kernel's
scale doesn't matter):
  T1 observed coupling detectable from the target alone: observed halves A, B;
     MMD^2(shuffle(A), B) - MMD^2(A, B), averaged over 8 splits. shuffle = permute each feature column
     independently within read-level quartiles: keeps the marginals and the level, removes the coupling.
  T2 model coupling vs none, against the observed reads (128 model reads):
     MMD^2(shuffle(model), obs) - MMD^2(model, obs).
  T3 flow vs masked: MMD^2(masked, obs) - MMD^2(flow, obs), 128 reads each.
  noise: per window, SD of MMD^2(model_128, obs) over the 4 disjoint 128-read subsets (model side).
  coef_rel: kCGM per-read coefficient reliability: Pearson over the 128 model reads of
     g_i = 2 (mean_j k(x_i, x_j) - mean_y k(x_i, y)) computed with observed half A vs half B.
  coef_coupling: correlation over model reads between g_i(obs) - g_i(shuffle(obs)) from halves A and B:
     how reproducible the coupling-specific part of the per-read reward is.

Usage: python mmd_diag.py OUT_PREFIX PAIRS.tsv FLOW.h5 MASKED.h5 [n_workers]
"""

import sys
from multiprocessing import Pool

import h5py
import numpy as np
import pandas as pd

HALF, EXCLUDE, NMOD = 100, 300, 128
import os
DONOR = os.environ.get("DONOR", "1") == "1"


def acc_share(smf, mask):
    s = smf[:, mask]
    called = s != -1
    n = called.sum(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(n > 0, ((s == 0) & called).sum(1) / n, np.nan)


def features(smf, pos, cres):
    """raw (n, k) shares (NaN where uncalled) and level (n,)."""
    raw = np.column_stack([acc_share(smf, (pos >= c - HALF) & (pos < c + HALF)) for c in cres])
    rest = np.ones(len(pos), bool)
    for c in cres:
        rest &= np.abs(pos - c) >= EXCLUDE
    return raw, acc_share(smf, rest)


def fit_residualizer(raw, level):
    k = raw.shape[1]
    coef = np.zeros((k, 2)); sd = np.ones(k)
    lv = np.where(np.isfinite(level), level, np.nanmean(level))
    for j in range(k):
        ok = np.isfinite(raw[:, j])
        d = np.column_stack([np.ones(ok.sum()), lv[ok]])
        coef[j] = np.linalg.lstsq(d, raw[ok, j], rcond=None)[0]
        r = raw[ok, j] - d @ coef[j]
        sd[j] = max(r.std(), 1e-3)
    return coef, sd, np.nanmean(level)


def residualize(raw, level, fit):
    coef, sd, lmean = fit
    lv = np.where(np.isfinite(level), level, lmean)
    r = (raw - coef[:, 0] - lv[:, None] * coef[:, 1]) / sd
    return np.where(np.isfinite(r), r, 0.0)


def fill_raw(raw):
    m = np.nanmean(raw, 0)
    m = np.where(np.isfinite(m), m, 0.0)
    return np.where(np.isfinite(raw), raw, m)


# ---- kernels: (n,k),(m,k) -> (n,m) ----
def k_energy(x, y):
    return -np.sqrt(np.maximum(((x[:, None] - y[None]) ** 2).sum(-1), 0))


def make_rbf(ref):
    d = np.sqrt(((ref[:, None] - ref[None]) ** 2).sum(-1))
    med = max(np.median(d[np.triu_indices(len(ref), 1)]), 1e-3)
    sig = med * np.array([0.25, 0.5, 1, 2, 4])

    def k(x, y):
        d2 = ((x[:, None] - y[None]) ** 2).sum(-1)
        return np.exp(-d2[..., None] / (2 * sig**2)).mean(-1)

    return k


def k_tanimoto(x, y):
    xy = x @ y.T
    den = (x * x).sum(1)[:, None] + (y * y).sum(1)[None] - xy
    return np.where(den > 1e-12, xy / np.maximum(den, 1e-12), 1.0)


def k_tanimoto_split(x, y):
    sp = lambda a: np.concatenate([np.maximum(a, 0), np.maximum(-a, 0)], 1)
    return k_tanimoto(sp(x), sp(y))


def k_quad(x, y):
    return (x @ y.T) ** 2


def k_pair_prod(x, y):
    return 0.5 * ((x @ y.T) ** 2 - (x * x) @ (y * y).T)


def k_pair_energy(x, y):
    k = x.shape[1]
    out = np.zeros((len(x), len(y)))
    for i in range(k):
        for j in range(i + 1, k):
            out -= np.sqrt((x[:, None, i] - y[None, :, i]) ** 2 + (x[:, None, j] - y[None, :, j]) ** 2)
    return out


def mmd2(kern, x, y):
    n, m = len(x), len(y)
    kxx, kyy, kxy = kern(x, x), kern(y, y), kern(x, y)
    return ((kxx.sum() - np.trace(kxx)) / (n * (n - 1)) + (kyy.sum() - np.trace(kyy)) / (m * (m - 1))
            - 2 * kxy.mean())


def coef(kern, x, y):
    kxx = kern(x, x)
    n = len(x)
    return 2 * ((kxx.sum(1) - np.diag(kxx)) / (n - 1) - kern(x, y).mean(1))


def shuffle(x, level, rng):
    """Permute each column independently within level quartiles."""
    out = x.copy()
    lv = np.where(np.isfinite(level), level, np.nanmean(level))
    q = np.quantile(lv, [0.25, 0.5, 0.75])
    b = np.searchsorted(q, lv)
    for g in np.unique(b):
        idx = np.flatnonzero(b == g)
        for j in range(x.shape[1]):
            out[idx, j] = x[rng.permutation(idx), j]
    return out


KERNELS = ["energy_res", "rbf_res", "tanimoto_raw", "tanimoto_res", "quad_res", "pair_prod_res",
           "pair_energy_res", "energy_raw"]


def kernel_for(name, ref):
    return {"energy_res": k_energy, "energy_raw": k_energy, "rbf_res": make_rbf(ref),
            "tanimoto_raw": k_tanimoto, "tanimoto_res": k_tanimoto_split, "quad_res": k_quad,
            "pair_prod_res": k_pair_prod, "pair_energy_res": k_pair_energy}[name]


def region_rows(args):
    rid, cres, flow, masked, obs, seed = args
    rng = np.random.default_rng(seed)
    (fp, fpos), (mp, mpos), (op, opos) = flow, masked, obs
    o_raw, o_lv = features(op, opos, cres)
    fit = fit_residualizer(o_raw, o_lv)
    sets = {}
    o_miss = ~np.isfinite(o_raw)
    for name, (smf, pos) in {"obs": (op, opos), "flow": (fp, fpos), "masked": (mp, mpos)}.items():
        raw, lv = (o_raw, o_lv) if name == "obs" else features(smf, pos, cres)
        if name != "obs" and DONOR:
            # donor missingness: model read i takes the missing CREs of an observed read
            donors = np.concatenate([rng.permutation(len(op)) for _ in range(len(raw) // len(op) + 1)])
            raw = np.where(o_miss[donors[: len(raw)]], np.nan, raw)
        sets[name] = {"res": residualize(raw, lv, fit), "raw": fill_raw(raw), "lv": lv}
    m = len(op)
    rows = []
    for kname in KERNELS:
        ft = "raw" if kname.endswith("_raw") else "res"
        O, F, M = sets["obs"][ft], sets["flow"][ft], sets["masked"][ft]
        olv, flv = sets["obs"]["lv"], sets["flow"]["lv"]
        kern = kernel_for(kname, O)
        # T1: observed halves
        t1, rel, crel = [], [], []
        fsub = F[:NMOD]; flv_sub = flv[:NMOD]
        for _ in range(8):
            perm = rng.permutation(m)
            a, b = perm[: m // 2], perm[m // 2:]
            t1.append(mmd2(kern, shuffle(O[a], olv[a], rng), O[b]) - mmd2(kern, O[a], O[b]))
            ga, gb = coef(kern, fsub, O[a]), coef(kern, fsub, O[b])
            rel.append(np.corrcoef(ga, gb)[0, 1] if ga.std() > 0 and gb.std() > 0 else np.nan)
            ca = ga - coef(kern, fsub, shuffle(O[a], olv[a], rng))
            cb = gb - coef(kern, fsub, shuffle(O[b], olv[b], rng))
            crel.append(np.corrcoef(ca, cb)[0, 1] if ca.std() > 0 and cb.std() > 0 else np.nan)
        # model subsets
        full = [mmd2(kern, F[i * NMOD:(i + 1) * NMOD], O) for i in range(4)]
        shuf = [mmd2(kern, shuffle(F[i * NMOD:(i + 1) * NMOD], flv[i * NMOD:(i + 1) * NMOD], rng), O)
                for i in range(4)]
        mfull = [mmd2(kern, M[i * NMOD:(i + 1) * NMOD], O) for i in range(4)]
        rows.append(dict(
            region=rid, kernel=kname, k=len(cres), m=m,
            t1=np.mean(t1), t2=np.mean(shuf) - np.mean(full), t2_single=shuf[0] - full[0],
            t3=np.mean(mfull) - np.mean(full), t3_single=mfull[0] - full[0],
            mmd_flow=np.mean(full), mmd_masked=np.mean(mfull), mmd_flow_shuf=np.mean(shuf),
            noise_sd=np.std(full, ddof=1), coef_rel=np.nanmean(rel), coef_coupling=np.nanmean(crel),
            kxx_scale=np.abs(kern(O, O)).mean(),
        ))
    return rows


def load(path):
    f = h5py.File(path, "r")
    out = {}
    for name, r in f["regions"].items():
        rid = r.attrs["region_id"]; rid = rid.decode() if isinstance(rid, bytes) else rid
        out[rid] = r
    return f, out


def tasks(pairs, fpath, mpath, limit=None):
    elems = pd.concat([pairs[["chrom", "p"]].rename(columns={"p": "c"}),
                       pairs[["chrom", "q"]].rename(columns={"q": "c"})]).drop_duplicates()
    by_chrom = {c: np.sort(t.c.values) for c, t in elems.groupby("chrom")}
    ff, fr = load(fpath); mf, mr = load(mpath)
    for i, (rid, r) in enumerate(fr.items()):
        if limit and i >= limit:
            break
        chrom, span = rid.split(":"); s = int(span.split("-")[0])
        g0 = s - 1 + int(r.attrs["window_start"]); length = int(r["dna"].shape[0])
        c = by_chrom.get(chrom, np.array([])) - g0
        c = c[(c - HALF >= 0) & (c + HALF <= length)]
        if len(c) < 2:
            continue
        m = mr[rid]
        yield (rid, c, (r["predicted/smf"][()], r["predicted/positions"][()]),
               (m["predicted/smf"][()], m["predicted/positions"][()]),
               (r["observed/smf"][()], r["observed/positions"][()]), i)


def summarize(df):
    lines = []
    hdr = (f"{'kernel':16s} {'T1 z':>7s} {'T2 z':>7s} {'T2 1-run z':>10s} {'T3 z':>7s} {'T3 1-run z':>10s} "
           f"{'T2/noise':>8s} {'T1/noise':>8s} {'coef_rel':>8s} {'coef_cpl':>8s} {'flow<masked':>11s}")
    lines.append(hdr)
    for kname, t in df.groupby("kernel", sort=False):
        z = lambda v: v.mean() / (v.std(ddof=1) / np.sqrt(len(v)))
        lines.append(
            f"{kname:16s} {z(t.t1):7.2f} {z(t.t2):7.2f} {z(t.t2_single):10.2f} {z(t.t3):7.2f} "
            f"{z(t.t3_single):10.2f} {t.t2.mean() / t.noise_sd.mean():8.3f} {t.t1.mean() / t.noise_sd.mean():8.3f} "
            f"{t.coef_rel.mean():8.3f} {t.coef_coupling.mean():8.3f} {(t.t3 > 0).mean():11.3f}")
    return "\n".join(lines)


if __name__ == "__main__":
    out, pairs_path, fpath, mpath, *rest = sys.argv[1:]
    workers = int(rest[0]) if rest else 4
    limit = int(rest[1]) if len(rest) > 1 else None
    pairs = pd.read_csv(pairs_path, sep="\t")
    with Pool(workers) as pool:
        rows = [r for rr in pool.imap(region_rows, tasks(pairs, fpath, mpath, limit), chunksize=4) for r in rr]
    df = pd.DataFrame(rows)
    df.to_csv(out + ".tsv", sep="\t", index=False)
    k = df.drop_duplicates("region").k
    s = (f"windows {df.region.nunique()}, CREs per window median {k.median():.0f} (range {k.min()}-{k.max()}), "
         f"observed reads median {df.drop_duplicates('region').m.median():.0f}\n" + summarize(df))
    print(s)
    open(out + ".txt", "w").write(s + "\n")
