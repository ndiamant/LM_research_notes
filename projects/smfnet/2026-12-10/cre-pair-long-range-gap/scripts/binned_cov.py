"""Binned pairwise co-accessibility: does binning give power at long range, and do the models get it?

Each read's calls are binned into BIN bp bins (accessible share of its called sites; a bin with no
call is missing). For every bin pair, the correlation across reads (pairwise-complete, >= 10 joint
reads): raw, and partial given the read's level (accessible share over all its calls in the window).
"_dt": each sample's own mean pair correlation per separation (in bins) removed. Per region and
distance band: corr-of-corr (Pearson over bin pairs, all model reads vs all observed reads), the
observed and model mean pair r, and ceilings from a split of the observed reads in two:
- ceilsh: Pearson of the halves' pair correlations, Spearman-Brown stepped up, square-rooted;
- ceilm: sqrt(1 - noise / variance) on the scored pairs, the noise variance measured as
  (a - b)^2 per pair rescaled from the halves' joint reads to the full sample's.

Usage: python binned_cov.py OUT.tsv BIN LABEL=SAMPLES.h5 [...]
"""

import sys

import h5py
import numpy as np
import pandas as pd
import torch

BANDS = {"le500": (0, 500), "500_2k": (500, 2000), "2k_5k": (2000, 5000), "5k_10k": (5000, 10000),
         "gt10k": (10000, 10**9), "gt2k": (2000, 10**9)}
MIN_JOINT = 10
dev = "cuda" if torch.cuda.is_available() else "cpu"


def binned(smf: np.ndarray, pos: np.ndarray, width: int) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
    """(values, valid) [reads, bins] and the read level [reads, 1]."""
    s = torch.as_tensor(smf, device=dev)
    called = (s != -1).float()
    acc = (s == 0).float() * called
    b = torch.as_tensor((pos - pos.min()) // width, device=dev)
    nb = int(b.max()) + 1
    num = torch.zeros(s.shape[0], nb, device=dev).index_add_(1, b, acc)
    den = torch.zeros(s.shape[0], nb, device=dev).index_add_(1, b, called)
    level = (acc.sum(1) / called.sum(1).clamp_min(1))[:, None]
    V = (den > 0).float()
    return num / den.clamp_min(1), V, level


def pair_corr(X, V, L, partial: bool, min_joint: int = MIN_JOINT):
    if partial:
        n = V.sum(0).clamp_min(1)
        mL, mX = (V * L).sum(0) / n, (V * X).sum(0) / n
        cov = (V * X * L).sum(0) / n - mX * mL
        var = (V * L.square()).sum(0) / n - mL.square()
        b = torch.where(var > 1e-8, cov / var.clamp_min(1e-8), 0)
        E = (X - mX - b * (L - mL)) * V
    else:
        E = X * V
    J = V.T @ V
    Jc = J.clamp_min(1)
    Sx, Sxx = E.T @ V, E.square().T @ V
    mi, mj = Sx / Jc, Sx.T / Jc
    cov = (E.T @ E) / Jc - mi * mj
    vi, vj = Sxx / Jc - mi.square(), Sxx.T / Jc - mj.square()
    scale = (vi.clamp_min(0) * vj.clamp_min(0)).sqrt()
    return torch.where((J >= min_joint) & (scale > 1e-6), cov / scale.clamp_min(1e-6), torch.nan), J


def pearson(x, y) -> float:
    if x.numel() < 10:
        return float("nan")
    x, y = x - x.mean(), y - y.mean()
    d = (x.square().sum() * y.square().sum()).sqrt()
    return float((x * y).sum() / d) if d > 0 else float("nan")


def detrend(x, lag, ok):
    sums = torch.zeros(int(lag.max()) + 1, device=dev).scatter_add_(0, lag[ok], x[ok])
    cnt = torch.zeros_like(sums).scatter_add_(0, lag[ok], torch.ones_like(x[ok]))
    return x - (sums / cnt.clamp_min(1))[lag]


def score(path: str, width: int) -> pd.DataFrame:
    g = h5py.File(path, "r")["regions"]
    rng = np.random.default_rng(0)
    rows = []
    for name in g:
        r = g[name]
        rid = r.attrs["region_id"]
        rid = rid.decode() if isinstance(rid, bytes) else rid
        pp, op = r["predicted/positions"][()], r["observed/positions"][()]
        shared, pi, oi = np.intersect1d(pp, op, return_indices=True)
        pred, obs = r["predicted/smf"][()][:, pi], r["observed/smf"][()][:, oi]
        half = rng.permutation(obs.shape[0]) < obs.shape[0] // 2
        Xm, Vm, Lm = binned(pred, shared, width)
        Xo, Vo, Lo = binned(obs, shared, width)
        nb = Xm.shape[1]
        iu = torch.triu_indices(nb, nb, 1, device=dev)
        lag = iu[1] - iu[0]
        sep = lag * width
        row = {"region": rid, "obs_reads": obs.shape[0]}
        for kind in ("raw", "partial"):
            part = kind == "partial"
            m, _ = pair_corr(Xm, Vm, Lm, part)
            o, jo = pair_corr(Xo, Vo, Lo, part)
            h = torch.as_tensor(half, device=dev)
            a, ja = pair_corr(Xo[h], Vo[h], Lo[h], part, MIN_JOINT // 2)
            b, jb = pair_corr(Xo[~h], Vo[~h], Lo[~h], part, MIN_JOINT // 2)
            m, o, jo, a, ja, b, jb = (x[iu[0], iu[1]] for x in (m, o, jo, a, ja, b, jb))
            ok = torch.isfinite(m) & torch.isfinite(o)
            hok = ok & torch.isfinite(a) & torch.isfinite(b)
            w = (1 / ja.clamp_min(1) + 1 / jb.clamp_min(1)) / (1 / jo.clamp_min(1))
            for dt in ("", "_dt"):
                if dt:
                    m, o = detrend(m, lag, ok), detrend(o, lag, ok)
                    a, b = detrend(a, lag, hok), detrend(b, lag, hok)
                for band, (lo, hi) in BANDS.items():
                    inb = (sep > lo) & (sep <= hi)
                    k, kh = ok & inb, hok & inb
                    key = f"{kind}{dt}_{band}"
                    row[key] = pearson(m[k], o[k])
                    if not dt:
                        row[f"obs_r_{kind}_{band}"] = float(o[k].mean()) if k.any() else np.nan
                        row[f"model_r_{kind}_{band}"] = float(m[k].mean()) if k.any() else np.nan
                        if kind == "raw":
                            row[f"n_{band}"] = int(k.sum())
                    rh = pearson(a[kh], b[kh])
                    row[f"ceilsh_{key}"] = max(2 * rh / (1 + rh), 0) ** 0.5 if np.isfinite(rh) else np.nan
                    if kh.sum() >= 10:
                        noise = float(((a[kh] - b[kh]).square() / w[kh]).mean())
                        row[f"ceilm_{key}"] = max(1 - noise / float(o[k].var()), 0) ** 0.5
        rows.append(row)
    return pd.DataFrame(rows).set_index("region")


if __name__ == "__main__":
    out, width, *specs = sys.argv[1:]
    tables = []
    for spec in specs:
        label, path = spec.split("=", 1)
        t = score(path, int(width))
        t.columns = pd.MultiIndex.from_product([[label], t.columns])
        tables.append(t)
        print(label, "done", flush=True)
        pd.concat(tables, axis=1).to_csv(out, sep="\t")
