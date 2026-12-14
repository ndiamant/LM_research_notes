"""Is a binarised (2x2) CRE co-accessibility statistic less noisy than the partial r of shares?

Pair-dense val windows; pairs = val pair-table pairs with both elements in the window (first window
holding the pair). Per read set (window's observed reads; flow e25 seeds 0-3, 512 reads):
  pr     partial r of the two elements' +-100 bp accessible shares given the read level (current)
  phi    the same partial r on binarised elements (open = share > THR)
  mh     Mantel-Haenszel log odds ratio of open/open across read-level tertiles (+0.5 per cell)
Reliability: observed split halves (Spearman over pairs, Spearman-Brown; 8 random splits averaged),
model between-seed rank agreement (6 seed pairs). Score: Spearman of each seed with the observed
full-window statistic, and of the 4-seed mean.
Usage: python binary_pairs.py PAIRS.tsv THR SEED0.h5 SEED1.h5 SEED2.h5 SEED3.h5
"""
import itertools, sys
import h5py, numpy as np, pandas as pd
from scipy import stats
from mmd_diag import features, load, HALF

pairs = pd.read_csv(sys.argv[1], sep="\t"); THR = float(sys.argv[2]); paths = sys.argv[3:]
files = [load(p) for p in paths]


def partial(x, y, z):
    d = np.column_stack([np.ones(len(x)), z])
    rx = x - d @ np.linalg.lstsq(d, x, rcond=None)[0]; ry = y - d @ np.linalg.lstsq(d, y, rcond=None)[0]
    return np.corrcoef(rx, ry)[0, 1] if rx.std() > 0 and ry.std() > 0 else np.nan


def mh(x, y, z):
    q = np.quantile(z, [1 / 3, 2 / 3]); s = np.searchsorted(q, z)
    num = den = 0.0
    for g in range(3):
        k = s == g
        if k.sum() < 4:
            continue
        a = np.sum(x[k] & y[k]) + .5; b = np.sum(x[k] & ~y[k]) + .5; c = np.sum(~x[k] & y[k]) + .5; d = np.sum(~x[k] & ~y[k]) + .5
        n = a + b + c + d; num += a * d / n; den += b * c / n
    return np.log(num / den) if den > 0 else np.nan


def stats_for(raw, lv, i, j):
    ok = np.isfinite(raw[:, i]) & np.isfinite(raw[:, j]) & np.isfinite(lv)
    x, y, z = raw[ok, i], raw[ok, j], lv[ok]
    if len(x) < 10:
        return [np.nan] * 4
    bx, by = x > THR, y > THR
    # null: y's open calls permuted within level tertiles (no coupling, same margins and level link)
    q = np.quantile(z, [1 / 3, 2 / 3]); st = np.searchsorted(q, z); byn = by.copy()
    for g in range(3):
        k = np.flatnonzero(st == g); byn[k] = by[NULL_RNG.permutation(k)]
    return [partial(x, y, z), partial(bx.astype(float), by.astype(float), z), mh(bx, by, z), mh(bx, byn, z)]


by_chrom = {c: t for c, t in pairs.groupby("chrom")}
rng = np.random.default_rng(0)
NULL_RNG = np.random.default_rng(1)
rows, shares_obs, shares_mod, done = [], [], [], set()
for rid, r0 in files[0][1].items():
    chrom, span = rid.split(":"); s = int(span.split("-")[0]); g0 = s - 1 + int(r0.attrs["window_start"])
    L = int(r0["dna"].shape[0]); t = by_chrom.get(chrom)
    if t is None:
        continue
    t = t[(t.p - g0 - HALF >= 0) & (t.q - g0 + HALF <= L)]
    t = t[[k not in done for k in t.index]]
    if not len(t):
        continue
    done.update(t.index)
    cres = np.unique(np.concatenate([t.p.values, t.q.values])) - g0
    ci = {c: n for n, c in enumerate(cres)}
    o_raw, o_lv = features(r0["observed/smf"][()], r0["observed/positions"][()], cres)
    m_feats = [features(f[1][rid]["predicted/smf"][()], f[1][rid]["predicted/positions"][()], cres) for f in files]
    shares_obs.append(o_raw[np.isfinite(o_raw)]); shares_mod.append(m_feats[0][0].ravel())
    splits = [rng.permutation(len(o_lv)) for _ in range(8)]
    for key, row in t.iterrows():
        i, j = ci[row.p - g0], ci[row.q - g0]
        rec = dict(pair=key, n_mol=row.n_molecules)
        for name, v in zip(["pr", "phi", "mh", "mhnull"], stats_for(o_raw, o_lv, i, j)):
            rec[f"obs_{name}"] = v
        for sp_i, sp in enumerate(splits):
            h = len(sp) // 2
            for half, idx in (("a", sp[:h]), ("b", sp[h:])):
                for name, v in zip(["pr", "phi", "mh", "mhnull"], stats_for(o_raw[idx], o_lv[idx], i, j)):
                    rec[f"h{sp_i}{half}_{name}"] = v
        for sd, (raw, lv) in enumerate(m_feats):
            for name, v in zip(["pr", "phi", "mh", "mhnull"], stats_for(raw, lv, i, j)):
                rec[f"s{sd}_{name}"] = v
        rows.append(rec)
df = pd.DataFrame(rows)
print("corr (Spearman) of observed MH with its null:", round(stats.spearmanr(df.obs_mh, df.obs_mhnull, nan_policy="omit")[0], 3),
      "; with partial r:", round(stats.spearmanr(df.obs_mh, df.obs_pr, nan_policy="omit")[0], 3))
so, sm = np.concatenate(shares_obs), np.concatenate(shares_mod)
hist = lambda v: np.histogram(v, bins=[0, .05, .1, .2, .3, .4, .5, .6, .7, .8, 1.0001])[0] / len(v)
print(f"pairs {len(df)}; per-read element share histogram (bins 0,.05,.1,.2,...,.8,1):")
print("  observed " + " ".join(f"{x:.3f}" for x in hist(so)))
print("  sampled  " + " ".join(f"{x:.3f}" for x in hist(sm)))
print(f"  fraction open (share > {THR}): observed {np.mean(so > THR):.3f}, sampled {np.mean(sm > THR):.3f}")
sb = lambda r: 2 * r / (1 + r)
print(f"{'stat':5s} {'obs split-half rel (SB)':>24s} {'model seed rel':>15s} {'score per seed':>28s} {'score 4-seed mean':>18s} {'disattenuated':>13s}")
for name in ["pr", "phi", "mh", "mhnull"]:
    hs = [stats.spearmanr(df[f"h{k}a_{name}"], df[f"h{k}b_{name}"], nan_policy="omit")[0] for k in range(8)]
    ro = sb(np.mean(hs))
    rm = np.mean([stats.spearmanr(df[f"s{a}_{name}"], df[f"s{b}_{name}"], nan_policy="omit")[0] for a, b in itertools.combinations(range(4), 2)])
    sc = [stats.spearmanr(df[f"s{k}_{name}"], df[f"obs_{name}"], nan_policy="omit")[0] for k in range(4)]
    avg = df[[f"s{k}_{name}" for k in range(4)]].mean(1)
    sa = stats.spearmanr(avg, df[f"obs_{name}"], nan_policy="omit")[0]
    print(f"{name:5s} {ro:24.3f} {rm:15.3f} {' '.join(f'{x:.3f}' for x in sc):>28s} {sa:18.3f} {np.mean(sc) / np.sqrt(max(ro, 1e-6) * rm):13.3f}")
