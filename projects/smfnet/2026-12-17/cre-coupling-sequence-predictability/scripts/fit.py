"""Is CRE-pair coupling predictable from sequence? (2026-12-17)
Supervised pair predictors trained on training-chromosome pair tables (observed partial r given level +
efficiency, Fisher z, weight n_molecules - 5) and scored on the val pairs (chr8, chr20), against the
split-half ceiling and the generative flow e25 model's own pair signal (mean of 4 sampling seeds on the
pair-dense windows). Feature sets: distance + pair kind + cCRE classes ("basic"), + observed element
accessibility ("marginal", not sequence), + frozen AlphaGenome element embeddings ("ag", PCA), + SMFNet's
trained DNA projection ("smf"). Ridge and gradient boosting. The tail is read by prediction decile; no
selection on observed coupling.
Usage: python fit.py emb.npz VAL.tsv TRAIN.tsv [TRAIN.tsv ...]"""

import sys

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.decomposition import PCA
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler

emb_path, val_path, train_paths = sys.argv[1], sys.argv[2], sys.argv[3:]
R = "/scratch/users/diamant/smfnet_figwig"
rng = np.random.default_rng(0)

# cCRE classes of the elements (candidates.bed: 2,114 bp windows centred on each element)
cand = pd.read_csv("/scratch/groups/btrippe/ndiamant/fiberseq/GM12878/candidates.bed", sep="\t", header=None,
                   usecols=[0, 1, 2, 7], names=["chrom", "start", "end", "cls"])
cand["centre"] = (cand.start + cand.end) // 2
CLASSES = ["PLS", "pELS", "dELS", "CA-CTCF", "CA-H3K4me3", "CA-TF", "CA-only", "TF-only", "CTCF-only"]
cls_of = {f"{c}:{p}": s for c, p, s in zip(cand.chrom, cand.centre, cand.cls)}


def classes(key):
    s = cls_of.get(key, "")
    first = s.split(",")[0]
    return np.array([first == c for c in CLASSES] + ["CTCF-bound" in s], dtype=float)


def load(paths):
    t = pd.concat([pd.read_csv(p, sep="\t") for p in paths], ignore_index=True)
    t = t[t.partial_r.notna() & (t.n_molecules > 10)].reset_index(drop=True)
    t["kp"] = t.chrom + ":" + t.p.astype(str)
    t["kq"] = t.chrom + ":" + t.q.astype(str)
    return t


val, train = load([val_path]), load(train_paths)
assert not set(train.chrom) & {"chr1", "chr3", "chr6", "chr8", "chr20"}
match = np.mean([k in cls_of for k in val.kp])
print(f"train pairs {len(train)} on {sorted(set(train.chrom))}; val pairs {len(val)}; class match {match:.3f}")

z = np.load(emb_path, allow_pickle=True)
index = {k: i for i, k in enumerate(z["keys"])}
train_elems = sorted(set(train.kp) | set(train.kq))


def element_pca(names, k=64):
    X = np.concatenate([z[n].astype(np.float32) for n in names], axis=1)
    rows = [index[e] for e in train_elems]
    sc = StandardScaler().fit(X[rows])
    pca = PCA(k, random_state=0).fit(sc.transform(X[rows]))
    E = pca.transform(sc.transform(X))
    return E / E[rows].std(0)


def basic(t):
    d = np.log(t.distance.values)
    kind = np.stack([(t.kind == k).values for k in ("CTCF-other", "CTCF-CTCF")], 1).astype(float)
    cp = np.stack([classes(k) for k in t.kp])
    cq = np.stack([classes(k) for k in t.kq])
    return np.column_stack([d, d**2, kind, cp + cq, cp * cq])


def marginal(t):
    a = np.sort(np.column_stack([t.accessible_p, t.accessible_q]), 1)
    return np.column_stack([a, a[:, 0] * a[:, 1], np.log(t.n_molecules)])


def pairwise(t, E):
    ep = E[[index[k] for k in t.kp]]
    eq = E[[index[k] for k in t.kq]]
    return np.column_stack([ep + eq, ep * eq, np.abs(ep - eq)])


E_ag = element_pca(["ag1", "ag16", "ag64"])
E_smf = element_pca(["smf"], 32)
sets = {
    "basic": lambda t: basic(t),
    "basic+marginal": lambda t: np.column_stack([basic(t), marginal(t)]),
    "basic+ag": lambda t: np.column_stack([basic(t), pairwise(t, E_ag)]),
    "basic+smf": lambda t: np.column_stack([basic(t), pairwise(t, E_smf)]),
    "basic+marginal+ag": lambda t: np.column_stack([basic(t), marginal(t), pairwise(t, E_ag)]),
    # sequence only: no ENCODE cCRE classes or CTCF labels (epigenomic), no observed accessibility
    "dist+ag": lambda t: np.column_stack([np.log(t.distance), np.log(t.distance) ** 2, pairwise(t, E_ag)]),
}
y = np.arctanh(np.clip(train.partial_r.values, -0.99, 0.99))
w = np.clip(train.n_molecules.values - 5, 1, None)
obs = val.partial_r.values


def spearman_ci(a, b, n=1000):
    s = stats.spearmanr(a, b)[0]
    boot = [stats.spearmanr(a[i], b[i])[0] for i in (rng.integers(0, len(a), len(a)) for _ in range(n))]
    return s, *np.percentile(boot, [2.5, 97.5])


# ceiling on these val pairs: split halves, Spearman-Brown, sqrt (as pairs_compare.py)
h = val.partial_r_half1.notna() & val.partial_r_half2.notna()
rh = stats.spearmanr(val.partial_r_half1[h], val.partial_r_half2[h])[0]
print(f"val noise-free ceiling {np.sqrt(max(2 * rh / (1 + rh), 0)):.3f} (split-half Spearman {rh:.3f})")

# generative model's pair signal: mean over 4 sampling seeds
seeds = [f"{R}/eval16_pairs/long16_pairs_pairs_flow_e25.tsv"] + [
    f"{R}/kcgm/seeds/long16_seed{s}_pairs_flow_e25_seed{s}.tsv" for s in (1, 2, 3)]
gen = []
for p in seeds:
    g = pd.read_csv(p, sep="\t", index_col=0)
    g["key"] = g.chrom + ":" + g.p.astype(str) + ":" + g.q.astype(str)
    gen.append(g.set_index("key").sampled_partial_r)
gen = pd.concat(gen, axis=1).mean(1)
vkey = val.chrom + ":" + val.p.astype(str) + ":" + val.q.astype(str)
model_r = gen.reindex(vkey).values
ok = ~np.isnan(model_r)
s, lo, hi = spearman_ci(model_r[ok], obs[ok])
print(f"generative flow e25, mean of 4 seeds: Spearman {s:.3f} [{lo:.3f}, {hi:.3f}] (n {ok.sum()})\n")

preds = {}
print(f"{'features':22s} {'model':6s} {'val Spearman [95%]':26s} {'partial | gen':>13s} {'top-10% obs r':>13s}")
for name, f in sets.items():
    Xtr, Xva = f(train), f(val)
    sc = StandardScaler().fit(Xtr)
    for kind, est in (("ridge", Ridge(alpha=float(len(train)) / 10)),
                      ("gbm", HistGradientBoostingRegressor(max_iter=300, learning_rate=0.05, max_leaf_nodes=15,
                                                           min_samples_leaf=200, l2_regularization=1.0,
                                                           random_state=0))):
        est.fit(sc.transform(Xtr), y, sample_weight=w)
        pred = est.predict(sc.transform(Xva))
        preds[(name, kind)] = pred
        s, lo, hi = spearman_ci(pred, obs)
        # partial Spearman of pred with observed given the generative model's pair signal
        rp, ro, rg = (stats.rankdata(v) for v in (pred[ok], obs[ok], model_r[ok]))
        res_p = rp - np.polyval(np.polyfit(rg, rp, 1), rg)
        res_o = ro - np.polyval(np.polyfit(rg, ro, 1), rg)
        part = np.corrcoef(res_p, res_o)[0, 1]
        top = obs[pred >= np.quantile(pred, 0.9)].mean()
        print(f"{name:22s} {kind:6s} {s:.3f} [{lo:.3f}, {hi:.3f}]{'':8s} {part:+13.3f} {top:13.3f}")

print(f"\nall val pairs: mean observed r {obs.mean():.3f}")
for name in ("dist+ag", "basic+marginal+ag"):
    for kind in ("ridge",):
        pred = preds[(name, kind)]
        q = pd.qcut(pred, 10, labels=False)
        tab = pd.DataFrame({"decile": q + 1, "obs": obs, "half2": val.partial_r_half2.values,
                            "gen": model_r}).groupby("decile").mean()
        print(f"\n{name} {kind}: by predicted decile (observed full / half 2 / generative model)")
        print(tab.round(3).T.to_string())

# Combined with the generative model's pair signal (rank average), and the top-decile coupling gap
# (observed - generative) with a bootstrap over pairs.
print("\ncombined (rank average with the generative model's 4-seed signal), and top predicted decile")
ro = obs[ok]
for name, kind in (("dist+ag", "ridge"), ("basic+ag", "ridge"), ("basic+marginal+ag", "gbm")):
    pred = preds[(name, kind)][ok]
    comb = stats.rankdata(pred) + stats.rankdata(model_r[ok])
    s, lo, hi = spearman_ci(comb, ro)
    top = pred >= np.quantile(pred, 0.9)
    gap = []
    for _ in range(1000):
        i = rng.integers(0, len(ro), len(ro))
        tt = top[i]
        gap.append(ro[i][tt].mean() - model_r[ok][i][tt].mean())
    glo, ghi = np.percentile(gap, [2.5, 97.5])
    print(f"  {name:20s} {kind:5s} combined Spearman {s:.3f} [{lo:.3f}, {hi:.3f}]; top decile observed "
          f"{ro[top].mean():.3f} vs generative {model_r[ok][top].mean():.3f}, gap {ro[top].mean() - model_r[ok][top].mean():+.3f} "
          f"[{glo:+.3f}, {ghi:+.3f}]; ratio {model_r[ok][top].mean() / ro[top].mean():.2f}")
