"""Corr-of-corr with the molecule-wide level removed, by distance band.

For each region, every site pair's correlation across reads is computed twice: raw (as metrics.py's
covariation_corr_of_corr_pearson_all_reads, all model reads vs all observed reads, pairs with >= 10
joint reads in both) and as a partial correlation given the read's level, its accessible share
(calls == 0) over all its called sites in the window. Partial: each site's calls are regressed on the
level across the reads that call it; the residuals are then correlated pairwise-complete. Corr-of-corr
(Pearson over pairs, model vs observed) is reported per region for pairs 0-500 bp, 0.5-2 kb, > 2 kb
and all; "_dt" columns first remove each sample's own mean pair correlation per separation bin
(10 bp to 2 kb, 100 bp beyond), leaving region- and position-specific coupling.

Ceilings (what a perfect model reaches, given the observed reads' sampling noise):
- ceil_*: sqrt(reliability of the observed pair correlations), reliability = 1 - mean noise variance /
  variance over pairs, noise variance (1 - r^2)^2 / (n_joint - 1 - covariates) per pair;
- ceil512_*: the same, also with the sampling noise of a perfect model scored from this file's reads;
- ceilsh_*: split-half check: observed reads split in two (joint-read threshold halved), Pearson of the
  halves' pair correlations stepped up with Spearman-Brown, square-rooted.

Usage: python partial_cov.py OUT.tsv LABEL=SAMPLES.h5 [...] [--max-reads N]
"""

import sys

import h5py
import numpy as np
import pandas as pd
import torch

BANDS = {"le500": (0, 500), "500_2k": (500, 2000), "gt2k": (2000, 10**9), "all": (0, 10**9)}
MIN_JOINT = 10
dev = "cuda" if torch.cuda.is_available() else "cpu"


def pair_corr(smf: np.ndarray, partial: bool, min_joint: int = MIN_JOINT) -> tuple[torch.Tensor, torch.Tensor]:
    s = torch.as_tensor(smf, device=dev)
    V = (s != -1).float()
    X = ((s == 0) & (s != -1)).float()  # accessible = 1
    if partial:
        L = (X.sum(1) / V.sum(1).clamp_min(1))[:, None]
        n = V.sum(0).clamp_min(1)
        mL, mX = (V * L).sum(0) / n, X.sum(0) / n
        cov = (X * L).sum(0) / n - mX * mL
        var = (V * L.square()).sum(0) / n - mL.square()
        b = torch.where(var > 1e-8, cov / var.clamp_min(1e-8), 0)
        E = (X - mX - b * (L - mL)) * V
    else:
        E = X
    J = V.T @ V
    Jc = J.clamp_min(1)
    Sx = E.T @ V  # [i, j]: sum of e_i over reads calling i and j
    Sxx = E.square().T @ V
    mi, mj = Sx / Jc, Sx.T / Jc
    cov = (E.T @ E) / Jc - mi * mj
    vi, vj = Sxx / Jc - mi.square(), Sxx.T / Jc - mj.square()
    scale = (vi.clamp_min(0) * vj.clamp_min(0)).sqrt()
    r = torch.where((J >= min_joint) & (scale > 1e-6), cov / scale.clamp_min(1e-6), torch.nan)
    return r, J


def pearson(x: torch.Tensor, y: torch.Tensor) -> float:
    if x.numel() < 10:
        return float("nan")
    x, y = x - x.mean(), y - y.mean()
    return float((x * y).sum() / (x.square().sum() * y.square().sum()).sqrt())


def detrend(x: torch.Tensor, sb: torch.Tensor, ok: torch.Tensor) -> torch.Tensor:
    sums = torch.zeros(int(sb.max()) + 1, device=dev).scatter_add_(0, sb[ok], x[ok])
    cnt = torch.zeros_like(sums).scatter_add_(0, sb[ok], torch.ones_like(x[ok]))
    return x - (sums / cnt.clamp_min(1))[sb]


def ceilings(o, o_raw, jo, jm, ha, hb, k, kh, q) -> tuple[float, float, float]:
    """(noise-free, 512-read, split-half) ceilings over pairs k; o_raw sets the noise variance."""
    r2 = o_raw[k].clamp(-1, 1).square()
    noise_o = ((1 - r2).square() / (jo[k] - 1 - q).clamp_min(1)).mean()
    noise_m = ((1 - r2).square() / (jm[k] - 1 - q).clamp_min(1)).mean()
    var_o = o[k].var()
    signal = (var_o - noise_o).clamp_min(0)
    rel = float(signal / var_o)
    c512 = (rel * float(signal / (signal + noise_m))) ** 0.5 if signal > 0 else 0.0
    rh = pearson(ha[kh], hb[kh])
    csh = max(2 * rh / (1 + rh), 0) ** 0.5 if np.isfinite(rh) else float("nan")
    return rel**0.5, c512, csh


def score(path: str, max_reads: int | None, rng: np.random.Generator) -> pd.DataFrame:
    g = h5py.File(path, "r")["regions"]
    rows = []
    for name in g:
        r = g[name]
        rid = r.attrs["region_id"]
        rid = rid.decode() if isinstance(rid, bytes) else rid
        pp, op = r["predicted/positions"][()], r["observed/positions"][()]
        shared, pi, oi = np.intersect1d(pp, op, return_indices=True)
        pred, obs = r["predicted/smf"][()][:, pi], r["observed/smf"][()][:, oi]
        if max_reads and pred.shape[0] > max_reads:
            pred = pred[np.sort(rng.choice(pred.shape[0], max_reads, replace=False))]
        pos = torch.as_tensor(shared.astype(np.int64), device=dev)
        iu = torch.triu_indices(len(pos), len(pos), 1, device=dev)
        sep = (pos[iu[1]] - pos[iu[0]]).abs()
        row = {"region": rid}
        sb = torch.where(sep <= 2000, sep // 10, 200 + sep // 100)
        half = rng.permutation(obs.shape[0]) < obs.shape[0] // 2
        for kind in ("raw", "partial"):
            part, q = kind == "partial", int(kind == "partial")
            m, jm = pair_corr(pred, part)
            o, jo = pair_corr(obs, part)
            ha, _ = pair_corr(obs[half], part, MIN_JOINT // 2)
            hb, _ = pair_corr(obs[~half], part, MIN_JOINT // 2)
            m, o, jm, jo, ha, hb = (x[iu[0], iu[1]] for x in (m, o, jm, jo, ha, hb))
            ok = torch.isfinite(m) & torch.isfinite(o)
            hok = ok & torch.isfinite(ha) & torch.isfinite(hb)
            row[f"{kind}_mean_obs_r_le500"] = float(o[ok & (sep <= 500)].mean())
            row[f"{kind}_mean_model_r_le500"] = float(m[ok & (sep <= 500)].mean())
            o_raw = o
            for dt in ("", "_dt"):
                if dt:
                    m, o, ha, hb = detrend(m, sb, ok), detrend(o_raw, sb, ok), detrend(ha, sb, hok), detrend(hb, sb, hok)
                for band, (lo, hi) in BANDS.items():
                    inb = (sep > lo) & (sep <= hi)
                    k, kh = ok & inb, hok & inb
                    row[f"{kind}{dt}_{band}"] = pearson(m[k], o[k])
                    if kind == "raw" and not dt:
                        row[f"n_{band}"] = int(k.sum())
                    if k.sum() >= 10:
                        c = ceilings(o, o_raw, jo, jm, ha, hb, k, kh, q)
                        for name, v in zip(("ceil", "ceil512", "ceilsh"), c):
                            row[f"{name}_{kind}{dt}_{band}"] = v
        rows.append(row)
    return pd.DataFrame(rows).set_index("region")


if __name__ == "__main__":
    args = sys.argv[1:]
    max_reads = None
    if "--max-reads" in args:
        i = args.index("--max-reads")
        max_reads = int(args[i + 1])
        del args[i : i + 2]
    out, *specs = args
    tables = []
    for spec in specs:
        label, path = spec.split("=", 1)
        t = score(path, max_reads, np.random.default_rng(0))
        t.columns = pd.MultiIndex.from_product([[label], t.columns])
        tables.append(t)
        print(label, "medians:", t.median().round(4).to_dict(), flush=True)
        pd.concat(tables, axis=1).to_csv(out, sep="\t")
