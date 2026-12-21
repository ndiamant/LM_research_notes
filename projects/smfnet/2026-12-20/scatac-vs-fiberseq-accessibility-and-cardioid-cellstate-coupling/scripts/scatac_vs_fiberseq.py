"""Analyze the relationship between GM12878 scATAC accessibility and Fiber-seq accessibility
(element-level and pair-level), with and without removing per-molecule labelling efficiency b_m.

Uses validation chromosomes only (chr8, chr20) so test chromosomes (chr1, chr3, chr6) stay untouched.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import optimize, sparse, special, stats

from smf_net.figwig_data import MoleculeLanes

OUT_DIR = Path("/home/users/diamant/.gemini/antigravity-cli/brain/2894ea4b-b31f-4e49-8915-a562f8659c48/scratch/scatac_fs_out")
OUT_DIR.mkdir(parents=True, exist_ok=True)

CANDIDATES_BED = Path("/scratch/groups/btrippe/ndiamant/fiberseq/GM12878/candidates.bed")
FIGWIG_DIR = Path("/scratch/users/diamant/fiberseq/GM12878/figwig")
EFF_DIR = Path("/scratch/users/diamant/fiberseq/GM12878/efficiency")
PILEUP_ROOT = Path("/scratch/users/diamant/smfnet_figwig/long_range/scatac/pileup_hw250")
SCATAC_PAIRS_TSV = Path("/scratch/users/diamant/smfnet_figwig/long_range/scatac/pairs_fs250_pileup_hw250_7runs_raw50/scatac_pairs.tsv")

VAL_CHROMS = ("chr8", "chr20")
HALF_WIDTH = 250


def load_candidates(bed_path: Path, chroms: tuple[str, ...]) -> pd.DataFrame:
    rows = []
    idx = 0
    with open(bed_path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 5 or f[4] != "active":
                continue
            chrom = f[0]
            centre = (int(f[1]) + int(f[2])) // 2
            gc = float(f[5]) if len(f) > 5 else np.nan
            ccre_id = f[6] if len(f) > 6 else ""
            annot = f[7] if len(f) > 7 else ""
            base_class = annot.split(",")[0] if annot else "unknown"
            ctcf = "CTCF-bound" in annot
            rows.append(
                {
                    "elem_idx": idx,
                    "chrom": chrom,
                    "centre": centre,
                    "gc": gc,
                    "ccre_id": ccre_id,
                    "annot": annot,
                    "ccre_class": base_class,
                    "ctcf_bound": ctcf,
                }
            )
            idx += 1
    df = pd.DataFrame(rows)
    return df[df["chrom"].isin(chroms)].reset_index(drop=True)


def load_scatac_marginals(pileup_root: Path, elems: pd.DataFrame) -> pd.DataFrame:
    runs = sorted(p for p in pileup_root.iterdir() if p.is_dir() and (p / "counts.npz").exists())
    print(f"Found {len(runs)} scATAC pileup runs at {pileup_root}")

    # Align elems to the first run's elements.tsv by (chrom, centre)
    ref_el = pd.read_csv(runs[0] / "elements.tsv", sep="\t")
    ref_el["col_idx"] = np.arange(len(ref_el))
    elems = elems.drop_duplicates(subset=["chrom", "centre"]).merge(
        ref_el[["chrom", "centre", "col_idx"]], on=["chrom", "centre"], how="inner"
    )
    col_idx = elems["col_idx"].to_numpy()
    n_elems = len(col_idx)
    print(f"Matched {n_elems:,} active cCREs on {VAL_CHROMS} to scATAC pileup columns")

    total_cuts_all = np.zeros(n_elems, dtype=np.float64)
    total_sq_all = np.zeros(n_elems, dtype=np.float64)
    total_nz_all = np.zeros(n_elems, dtype=np.float64)
    valid_cells_all = np.zeros(n_elems, dtype=np.float64)

    total_cuts_hg38 = np.zeros(n_elems, dtype=np.float64)
    total_nz_hg38 = np.zeros(n_elems, dtype=np.float64)
    valid_cells_hg38 = np.zeros(n_elems, dtype=np.float64)

    half1_cuts = np.zeros(n_elems, dtype=np.float64)
    half2_cuts = np.zeros(n_elems, dtype=np.float64)
    half1_cells = np.zeros(n_elems, dtype=np.float64)
    half2_cells = np.zeros(n_elems, dtype=np.float64)

    rng = np.random.default_rng(0)
    for run in runs:
        meta = json.loads((run / "pileup.json").read_text())
        n_cells = int(meta["cells"])
        is_hg38 = not run.name.startswith("atac_v1_")
        el_df = pd.read_csv(run / "elements.tsv", sep="\t").iloc[col_idx]
        assert (el_df["chrom"].to_numpy() == elems["chrom"].to_numpy()).all()
        assert (el_df["centre"].to_numpy() == elems["centre"].to_numpy()).all()
        if "missing" in el_df.columns:
            ok_col = ~el_df["missing"].to_numpy(dtype=bool)
        else:
            ok_col = np.ones(n_elems, dtype=bool)

        mat = sparse.load_npz(run / "counts.npz").tocsc()[:, col_idx]
        assert mat.shape == (n_cells, n_elems), f"{run.name}: {mat.shape} vs {(n_cells, n_elems)}"

        col_sum = np.asarray(mat.sum(axis=0)).ravel().astype(np.float64)
        col_sq = np.asarray(mat.power(2).sum(axis=0)).ravel().astype(np.float64)
        col_nz = np.diff(mat.indptr).astype(np.float64)

        total_cuts_all += np.where(ok_col, col_sum, 0.0)
        total_sq_all += np.where(ok_col, col_sq, 0.0)
        total_nz_all += np.where(ok_col, col_nz, 0.0)
        valid_cells_all += np.where(ok_col, n_cells, 0.0)

        if is_hg38:
            total_cuts_hg38 += np.where(ok_col, col_sum, 0.0)
            total_nz_hg38 += np.where(ok_col, col_nz, 0.0)
            valid_cells_hg38 += np.where(ok_col, n_cells, 0.0)

        # Random 50/50 split of cells within each run
        perm = rng.permutation(n_cells)
        h1 = perm[: n_cells // 2]
        h2 = perm[n_cells // 2 :]
        mat_csr = mat.tocsr()
        c1 = np.asarray(mat_csr[h1].sum(axis=0)).ravel().astype(np.float64)
        c2 = np.asarray(mat_csr[h2].sum(axis=0)).ravel().astype(np.float64)
        half1_cuts += np.where(ok_col, c1, 0.0)
        half2_cuts += np.where(ok_col, c2, 0.0)
        half1_cells += np.where(ok_col, len(h1), 0.0)
        half2_cells += np.where(ok_col, len(h2), 0.0)

    out = elems.copy()
    out["scatac_cells"] = valid_cells_all
    out["scatac_cuts"] = total_cuts_all
    out["scatac_mean"] = total_cuts_all / np.maximum(valid_cells_all, 1.0)
    out["scatac_frac_nz"] = total_nz_all / np.maximum(valid_cells_all, 1.0)
    mean_sq = total_sq_all / np.maximum(valid_cells_all, 1.0)
    var = np.maximum(mean_sq - out["scatac_mean"] ** 2, 0.0)
    out["scatac_fano"] = np.where(out["scatac_mean"] > 0, var / out["scatac_mean"], np.nan)
    out["scatac_mean_hg38"] = total_cuts_hg38 / np.maximum(valid_cells_hg38, 1.0)
    out["scatac_frac_nz_hg38"] = total_nz_hg38 / np.maximum(valid_cells_hg38, 1.0)
    out["scatac_h1"] = half1_cuts / np.maximum(half1_cells, 1.0)
    out["scatac_h2"] = half2_cuts / np.maximum(half2_cells, 1.0)
    return out


def fit_binomial_intercept(k: np.ndarray, n: np.ndarray, b: np.ndarray) -> float:
    """MLE of a in logit(p_m) = a + b_m for k_m ~ Binomial(n_m, p_m). Newton-Raphson."""
    tot_k = float(k.sum())
    tot_n = float(n.sum())
    if tot_n == 0:
        return math.nan
    # Regularize slightly at 0 or 1 to keep finite
    p0 = np.clip((tot_k + 0.5) / (tot_n + 1.0), 1e-6, 1 - 1e-6)
    a = float(special.logit(p0) - np.average(b, weights=n))
    for _ in range(15):
        p = special.expit(a + b)
        grad = float(np.sum(k - n * p))
        hess = float(np.sum(n * p * (1.0 - p)))
        if hess < 1e-12:
            break
        step = np.clip(grad / hess, -2.0, 2.0)
        a += step
        if abs(step) < 1e-7:
            break
    return a


def fit_binomial_slope_intercept(k: np.ndarray, n: np.ndarray, b: np.ndarray) -> tuple[float, float]:
    """MLE of (a, beta) in logit(p_m) = a + beta * b_m."""
    tot_k = float(k.sum())
    tot_n = float(n.sum())
    if tot_n == 0 or np.std(b) < 1e-6:
        return math.nan, math.nan
    p0 = np.clip((tot_k + 0.5) / (tot_n + 1.0), 1e-6, 1 - 1e-6)
    a, beta = float(special.logit(p0)), 1.0
    for _ in range(20):
        eta = np.clip(a + beta * b, -20.0, 20.0)
        p = special.expit(eta)
        w = n * p * (1.0 - p)
        g0 = float(np.sum(k - n * p))
        g1 = float(np.sum((k - n * p) * b))
        h00 = float(np.sum(w)) + 1e-6
        h01 = float(np.sum(w * b))
        h11 = float(np.sum(w * b * b)) + 1e-4
        det = h00 * h11 - h01 * h01
        if det <= 1e-12:
            break
        da = (h11 * g0 - h01 * g1) / det
        db = (-h01 * g0 + h00 * g1) / det
        da = float(np.clip(da, -2.0, 2.0))
        db = float(np.clip(db, -2.0, 2.0))
        a += da
        beta += db
        if abs(da) < 1e-6 and abs(db) < 1e-6:
            break
    return a, beta


def fit_two_component_mixture_pi(
    k: np.ndarray,
    n: np.ndarray,
    b: np.ndarray,
    a_closed: float,
    a_open: float,
) -> float:
    """EM for open-molecule fraction pi in:
    P(k_m | n_m, b_m) = pi * Bin(k_m; n_m, expit(a_open + b_m))
                      + (1 - pi) * Bin(k_m; n_m, expit(a_closed + b_m)).
    """
    p_cl = np.clip(special.expit(a_closed + b), 1e-6, 1 - 1e-6)
    p_op = np.clip(special.expit(a_open + b), 1e-6, 1 - 1e-6)
    ll_cl = k * np.log(p_cl) + (n - k) * np.log(1.0 - p_cl)
    ll_op = k * np.log(p_op) + (n - k) * np.log(1.0 - p_op)
    # Shift by max per molecule for stability
    mx = np.maximum(ll_cl, ll_op)
    l_cl = np.exp(ll_cl - mx)
    l_op = np.exp(ll_op - mx)
    pi = 0.2
    for _ in range(30):
        num = pi * l_op
        den = num + (1.0 - pi) * l_cl
        r = num / np.maximum(den, 1e-300)
        pi_new = float(r.mean())
        if abs(pi_new - pi) < 1e-6:
            pi = pi_new
            break
        pi = pi_new
    return pi


def analyze_elements(df: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, MoleculeLanes]]:
    lanes_by_chrom: dict[str, MoleculeLanes] = {}
    for chrom in VAL_CHROMS:
        lanes = MoleculeLanes(FIGWIG_DIR / f"{chrom}.fw")
        lanes.attach_efficiency(EFF_DIR)
        lanes_by_chrom[chrom] = lanes
        valid_b = lanes.efficiency[~np.isnan(lanes.efficiency)]
        valid_bg = lanes.background_rate[~np.isnan(lanes.background_rate)]
        print(
            f"{chrom}: {len(lanes):,} molecules, valid b_m={len(valid_b):,} "
            f"(median={np.median(valid_b):.3f}, mean={np.mean(valid_b):.3f}, sd={np.std(valid_b):.3f}), "
            f"bg_rate median={np.median(valid_bg):.4f}"
        )

    # First estimate global a_closed from background_rate at b_m=0:
    # Since background_rate_m ~= expit(a_bg + b_m), logit(bg_rate) - b_m gives a_closed.
    bg_a_samples = []
    for lanes in lanes_by_chrom.values():
        ok = (~np.isnan(lanes.efficiency)) & (lanes.background_rate > 1e-4) & (lanes.background_rate < 0.99)
        bg_a_samples.append(special.logit(lanes.background_rate[ok]) - lanes.efficiency[ok])
    a_closed_global = float(np.median(np.concatenate(bg_a_samples)))
    p_closed_b0 = float(special.expit(a_closed_global))
    # For open state, typical m6A on accessible DNA at b_m=0 is ~0.55 (a_open ~= +0.2)
    # We'll also check sensitivity to a_open in {0.0 (50%), 0.4 (60%), -0.4 (40%)}.
    print(f"Global background intercept at b_m=0: a_closed={a_closed_global:.3f} (p={p_closed_b0:.4f})")

    rows = []
    rng = np.random.default_rng(42)

    for chrom, sub in df.groupby("chrom", sort=False):
        lanes = lanes_by_chrom[chrom]
        for row in sub.itertuples(index=False):
            c = int(row.centre)
            lo = c - HALF_WIDTH
            hi = c + HALF_WIDTH
            if lo < 0 or hi > lanes.chrom_length:
                continue
            mols = lanes.overlapping(lo, hi, 2 * HALF_WIDTH)
            if len(mols) < 20:
                continue
            b = lanes.efficiency[mols].astype(np.float64)
            bg_rate = lanes.background_rate[mols].astype(np.float64)
            ok_b = (~np.isnan(b)) & (~np.isnan(bg_rate))
            mols = mols[ok_b]
            b = b[ok_b]
            bg_rate = bg_rate[ok_b]
            if len(mols) < 20:
                continue

            calls = lanes.calls(mols, lo, 2 * HALF_WIDTH).numpy()
            called = (calls != -1).sum(axis=1).astype(np.float64)
            acc = (calls == 0).sum(axis=1).astype(np.float64)
            ok = called >= 20
            if ok.sum() < 20:
                continue
            called = called[ok]
            acc = acc[ok]
            b = b[ok]
            bg_rate = bg_rate[ok]
            y = acc / called

            # Also +/- 100 bp core
            core_calls = calls[ok, HALF_WIDTH - 100 : HALF_WIDTH + 100]
            n_core = (core_calls != -1).sum(axis=1).astype(np.float64)
            k_core = (core_calls == 0).sum(axis=1).astype(np.float64)
            ok_c = n_core >= 10
            y_core = np.where(ok_c, k_core / np.maximum(n_core, 1.0), np.nan)

            n_mols = len(y)
            fs_mean = float(y.mean())
            fs_mean_core = float(np.nanmean(y_core)) if ok_c.sum() >= 10 else math.nan
            fs_excess_bg = float((y - bg_rate).mean())
            mean_b = float(b.mean())

            # 1) b_m-removed logistic intercept (slope=1 fixed) -> p at b_m=0
            a_fix1 = fit_binomial_intercept(acc, called, b)
            p_b0_fix1 = float(special.expit(a_fix1))

            # 2) Free-slope logistic fit: logit(p_m) = a + beta * b_m
            a_free, beta_b = fit_binomial_slope_intercept(acc, called, b)
            p_b0_free = float(special.expit(a_free)) if not math.isnan(a_free) else math.nan

            # 3) Linear & quadratic OLS prediction of y at b_m = 0
            X1 = np.column_stack([np.ones(n_mols), b])
            coef1 = np.linalg.lstsq(X1, y, rcond=None)[0]
            p_ols_b0 = float(coef1[0])
            y_hat_lin = X1 @ coef1
            r2_b_lin = float(1.0 - np.var(y - y_hat_lin) / max(np.var(y), 1e-12))

            X2 = np.column_stack([np.ones(n_mols), b, b * b])
            coef2 = np.linalg.lstsq(X2, y, rcond=None)[0]
            p_ols2_b0 = float(coef2[0])
            y_hat_quad = X2 @ coef2
            r2_b_quad = float(1.0 - np.var(y - y_hat_quad) / max(np.var(y), 1e-12))

            # 4) Within-element biological heterogeneity beyond b_m + binomial noise:
            # Expected binomial variance given p_m = expit(a_fix1 + b_m)
            p_hat_m = special.expit(a_fix1 + b)
            resid_log = y - p_hat_m
            var_total = float(np.var(y))
            var_resid = float(np.var(resid_log))
            var_binom = float(np.mean(p_hat_m * (1.0 - p_hat_m) / called))
            var_bio = max(var_resid - var_binom, 0.0)

            # 5) Open-molecule fraction: raw vs b_m-adjusted threshold vs 2-component mixture
            open_raw_25 = float((y > 0.25).mean())
            open_raw_35 = float((y > 0.35).mean())
            # b_m-adjusted threshold: threshold shifts with b_m around logit(0.25) and logit(0.35)
            thr_25 = special.expit(special.logit(0.25) + b)
            thr_35 = special.expit(special.logit(0.35) + b)
            open_bm_25 = float((y > thr_25).mean())
            open_bm_35 = float((y > thr_35).mean())
            # 2-component mixture (closed = a_closed_global + b_m, open = a_open + b_m)
            pi_mix_50 = fit_two_component_mixture_pi(acc, called, b, a_closed_global, 0.0)
            pi_mix_40 = fit_two_component_mixture_pi(acc, called, b, a_closed_global, float(special.logit(0.40)))
            pi_mix_60 = fit_two_component_mixture_pi(acc, called, b, a_closed_global, float(special.logit(0.60)))
            # Also core +/- 100 bp 2-component mixture (narrower core may have higher open m6A ~0.55)
            if ok_c.sum() >= 20:
                pi_core_50 = fit_two_component_mixture_pi(
                    k_core[ok_c], n_core[ok_c], b[ok_c], a_closed_global, 0.0
                )
                a_core = fit_binomial_intercept(k_core[ok_c], n_core[ok_c], b[ok_c])
                p_core_b0 = float(special.expit(a_core))
            else:
                pi_core_50 = math.nan
                p_core_b0 = math.nan

            # 6) Split-half reliability of Fiber-seq element accessibility (raw vs b_m-adjusted)
            perm = rng.permutation(n_mols)
            h1, h2 = perm[: n_mols // 2], perm[n_mols // 2 :]
            fs_raw_h1, fs_raw_h2 = float(y[h1].mean()), float(y[h2].mean())
            fs_b0_h1 = float(special.expit(fit_binomial_intercept(acc[h1], called[h1], b[h1])))
            fs_b0_h2 = float(special.expit(fit_binomial_intercept(acc[h2], called[h2], b[h2])))
            pi_h1 = fit_two_component_mixture_pi(acc[h1], called[h1], b[h1], a_closed_global, 0.0)
            pi_h2 = fit_two_component_mixture_pi(acc[h2], called[h2], b[h2], a_closed_global, 0.0)

            rows.append(
                {
                    "elem_idx": row.elem_idx,
                    "chrom": chrom,
                    "centre": c,
                    "gc": row.gc,
                    "ccre_class": row.ccre_class,
                    "ctcf_bound": row.ctcf_bound,
                    "scatac_mean": row.scatac_mean,
                    "scatac_frac_nz": row.scatac_frac_nz,
                    "scatac_fano": row.scatac_fano,
                    "scatac_mean_hg38": row.scatac_mean_hg38,
                    "scatac_h1": row.scatac_h1,
                    "scatac_h2": row.scatac_h2,
                    "n_mols": n_mols,
                    "mean_called_at": float(called.mean()),
                    "mean_b": mean_b,
                    "fs_mean": fs_mean,
                    "fs_mean_core": fs_mean_core,
                    "fs_excess_bg": fs_excess_bg,
                    "a_fix1": a_fix1,
                    "p_b0_fix1": p_b0_fix1,
                    "a_free": a_free,
                    "beta_b": beta_b,
                    "p_b0_free": p_b0_free,
                    "p_ols_b0": p_ols_b0,
                    "p_ols2_b0": p_ols2_b0,
                    "r2_b_lin": r2_b_lin,
                    "r2_b_quad": r2_b_quad,
                    "var_total": var_total,
                    "var_resid": var_resid,
                    "var_binom": var_binom,
                    "var_bio": var_bio,
                    "open_raw_25": open_raw_25,
                    "open_raw_35": open_raw_35,
                    "open_bm_25": open_bm_25,
                    "open_bm_35": open_bm_35,
                    "pi_mix_40": pi_mix_40,
                    "pi_mix_50": pi_mix_50,
                    "pi_mix_60": pi_mix_60,
                    "pi_core_50": pi_core_50,
                    "p_core_b0": p_core_b0,
                    "fs_raw_h1": fs_raw_h1,
                    "fs_raw_h2": fs_raw_h2,
                    "fs_b0_h1": fs_b0_h1,
                    "fs_b0_h2": fs_b0_h2,
                    "pi_h1": pi_h1,
                    "pi_h2": pi_h2,
                }
            )

    res = pd.DataFrame(rows)
    res.to_csv(OUT_DIR / "elements_chr8_chr20_hw250.tsv", sep="\t", index=False)
    return res, lanes_by_chrom


def spearman_brown(r_half: float) -> float:
    return (2.0 * r_half) / (1.0 + r_half) if r_half > 0 else 0.0


def partial_corr_design(x: np.ndarray, y: np.ndarray, X: np.ndarray) -> float:
    rx = x - X @ np.linalg.lstsq(X, x, rcond=None)[0]
    ry = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
    if rx.std() < 1e-12 or ry.std() < 1e-12:
        return math.nan
    return float(np.corrcoef(rx, ry)[0, 1])


def analyze_pairs_nonlinear_bm(lanes_by_chrom: dict[str, MoleculeLanes]) -> pd.DataFrame:
    """Recompute Fiber-seq pair co-accessibility on the exact 3,366 val pairs (hw=250)
    with linear vs non-linear b_m removal and compare against scATAC r.
    """
    pairs = pd.read_csv(SCATAC_PAIRS_TSV, sep="\t")
    pairs = pairs.dropna(subset=["scatac_r"]).reset_index(drop=True)
    print(f"\nAnalyzing {len(pairs)} val pairs with non-linear b_m removal...")

    pad = 4000
    exclude = 300
    h = HALF_WIDTH

    out_rows = []
    rng = np.random.default_rng(0)

    for row in pairs.itertuples(index=False):
        chrom = row.chrom
        p, q = int(row.p), int(row.q)
        lanes = lanes_by_chrom[chrom]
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

        rest = calls.copy()
        for c in (p - start, q - start):
            rest[:, max(c - exclude, 0) : c + exclude] = -1
        nl = (rest != -1).sum(1).astype(np.float64)
        kl = (rest == 0).sum(1).astype(np.float64)

        b = lanes.efficiency[mols].astype(np.float64)
        ok = (np_ >= 10) & (nq_ >= 10) & (nl >= 500) & (~np.isnan(b))
        if ok.sum() < 50:
            continue
        np_, nq_, kp, kq, nl, kl, b = np_[ok], nq_[ok], kp[ok], kq[ok], nl[ok], kl[ok], b[ok]
        xp = kp / np_
        xq = kq / nq_
        lvl = kl / nl
        n = len(xp)
        ones = np.ones(n)

        # Logistic residuals: y_m - expit(a_e + b_m) and free-slope y_m - expit(a_e + beta_e * b_m)
        ap = fit_binomial_intercept(kp, np_, b)
        aq = fit_binomial_intercept(kq, nq_, b)
        rp_log1 = xp - special.expit(ap + b)
        rq_log1 = xq - special.expit(aq + b)

        ap2, bp2 = fit_binomial_slope_intercept(kp, np_, b)
        aq2, bq2 = fit_binomial_slope_intercept(kq, nq_, b)
        rp_log2 = xp - special.expit(ap2 + bp2 * b)
        rq_log2 = xq - special.expit(aq2 + bq2 * b)

        # Design matrices for partial correlations
        X_b_lin = np.column_stack([ones, b])
        X_b_poly3 = np.column_stack([ones, b, b**2, b**3])
        X_lb_lin = np.column_stack([ones, lvl, b])
        X_lb_poly3 = np.column_stack([ones, lvl, lvl**2, b, b**2, b**3, lvl * b])

        # Compute each correlation + split-half
        perm = rng.permutation(n)
        h1, h2 = perm[: n // 2], perm[n // 2 :]

        def corr_and_halves(u: np.ndarray, v: np.ndarray, X: np.ndarray | None) -> tuple[float, float, float]:
            if X is None:
                r = float(np.corrcoef(u, v)[0, 1]) if u.std() > 0 and v.std() > 0 else math.nan
                r1 = float(np.corrcoef(u[h1], v[h1])[0, 1]) if u[h1].std() > 0 and v[h1].std() > 0 else math.nan
                r2 = float(np.corrcoef(u[h2], v[h2])[0, 1]) if u[h2].std() > 0 and v[h2].std() > 0 else math.nan
                return r, r1, r2
            return (
                partial_corr_design(u, v, X),
                partial_corr_design(u[h1], v[h1], X[h1]),
                partial_corr_design(u[h2], v[h2], X[h2]),
            )

        rec = {
            "chrom": chrom,
            "p": p,
            "q": q,
            "distance": int(row.distance),
            "kind": row.kind,
            "n_molecules": n,
            "scatac_r": float(row.scatac_r),
            "scatac_r_h1": float(row.scatac_r_half1),
            "scatac_r_h2": float(row.scatac_r_half2),
            "scatac_counts_p": float(row.scatac_counts_p),
            "scatac_counts_q": float(row.scatac_counts_q),
            "scatac_cells": int(row.scatac_cells),
            "orig_raw_r": float(row.raw_r),
            "orig_partial_r": float(row.partial_r),
        }

        specs = {
            "raw": (xp, xq, None),
            "b_lin": (xp, xq, X_b_lin),
            "b_poly3": (xp, xq, X_b_poly3),
            "b_logit1": (rp_log1, rq_log1, None),
            "b_logit_free": (rp_log2, rq_log2, None),
            "lb_lin": (xp, xq, X_lb_lin),
            "lb_poly3": (xp, xq, X_lb_poly3),
            "logit1_plus_lvl": (rp_log1, rq_log1, np.column_stack([ones, lvl, lvl**2])),
        }
        for name, (u, v, X) in specs.items():
            r, r1, r2 = corr_and_halves(u, v, X)
            rec[f"r_{name}"] = r
            rec[f"r1_{name}"] = r1
            rec[f"r2_{name}"] = r2
        out_rows.append(rec)

    pdf = pd.DataFrame(out_rows)
    pdf.to_csv(OUT_DIR / "pairs_chr8_chr20_bm_comparison.tsv", sep="\t", index=False)
    return pdf


def summarize_and_plot(el: pd.DataFrame, pdf: pd.DataFrame) -> None:
    print("\n================ ELEMENT-LEVEL ACCESSIBILITY (chr8 + chr20, +-250 bp) ================")
    print(f"Elements analyzed: {len(el):,} (median Fiber-seq molecules/elem: {el['n_mols'].median():.0f}, median A/T calls/mol: {el['mean_called_at'].median():.0f})")
    print(f"Median within-element R^2 of b_m on y_m: linear={el['r2_b_lin'].median():.3f} (mean={el['r2_b_lin'].mean():.3f}), quad={el['r2_b_quad'].median():.3f}")
    print(
        f"Free-slope logit(p_m) = a + beta*b_m across elements: "
        f"median beta={el['beta_b'].median():.3f}, IQR=[{el['beta_b'].quantile(0.25):.3f}, {el['beta_b'].quantile(0.75):.3f}]"
    )
    # Check how beta_b varies with element openness!
    el["open_q"] = pd.qcut(el["scatac_mean"], 5, labels=["Q1(low)", "Q2", "Q3", "Q4", "Q5(high)"])
    print("\nSlope beta_b, variance decomposition, and mean accessibility by scATAC quintile:")
    qtab = el.groupby("open_q", observed=True).agg(
        n=("elem_idx", "count"),
        scatac_mean=("scatac_mean", "median"),
        scatac_nz=("scatac_frac_nz", "median"),
        fs_mean=("fs_mean", "median"),
        p_b0=("p_b0_fix1", "median"),
        pi_mix50=("pi_mix_50", "median"),
        beta_b=("beta_b", "median"),
        r2_b=("r2_b_lin", "median"),
        sd_bio=("var_bio", lambda s: float(np.sqrt(np.median(s)))),
        sd_binom=("var_binom", lambda s: float(np.sqrt(np.median(s)))),
    )
    print(qtab.to_string(float_format=lambda x: f"{x:.4f}"))

    # Split-half reliabilities of element marginals
    def rel(a: pd.Series, b: pd.Series) -> tuple[float, float]:
        ok = a.notna() & b.notna()
        r_p = float(stats.pearsonr(a[ok], b[ok]).statistic)
        r_s = float(stats.spearmanr(a[ok], b[ok]).statistic)
        return spearman_brown(r_p), spearman_brown(r_s)

    rel_sc_p, rel_sc_s = rel(el["scatac_h1"], el["scatac_h2"])
    rel_fs_raw_p, rel_fs_raw_s = rel(el["fs_raw_h1"], el["fs_raw_h2"])
    rel_fs_b0_p, rel_fs_b0_s = rel(el["fs_b0_h1"], el["fs_b0_h2"])
    rel_pi_p, rel_pi_s = rel(el["pi_h1"], el["pi_h2"])
    print("\nElement-level split-half reliabilities (Spearman-Brown, Pearson / Spearman):")
    print(f"  scATAC mean cuts/cell : {rel_sc_p:.4f} / {rel_sc_s:.4f}")
    print(f"  Fiber-seq raw mean    : {rel_fs_raw_p:.4f} / {rel_fs_raw_s:.4f}")
    print(f"  Fiber-seq p(b_m=0)    : {rel_fs_b0_p:.4f} / {rel_fs_b0_s:.4f}")
    print(f"  Fiber-seq pi_mix(0.5) : {rel_pi_p:.4f} / {rel_pi_s:.4f}")

    # Correlations of every Fiber-seq accessibility metric with scATAC
    sc_lin = el["scatac_mean"]
    sc_log = np.log1p(el["scatac_mean"] * 100.0)  # log(1 + cuts per 100 cells)
    sc_log_raw = np.log(el["scatac_mean"] + 1e-4)
    sc_nz = el["scatac_frac_nz"]

    fs_metrics = [
        ("fs_mean (raw +-250)", "fs_mean"),
        ("fs_excess_bg (y - bg_rate)", "fs_excess_bg"),
        ("p_b0_fix1 (logit a, b=0)", "p_b0_fix1"),
        ("a_fix1 (logit scale, b=0)", "a_fix1"),
        ("p_b0_free (free beta, b=0)", "p_b0_free"),
        ("p_ols_b0 (linear OLS, b=0)", "p_ols_b0"),
        ("open_raw_25 (y>0.25)", "open_raw_25"),
        ("open_bm_25 (b-adj y>0.25)", "open_bm_25"),
        ("open_bm_35 (b-adj y>0.35)", "open_bm_35"),
        ("pi_mix_40 (2-comp, op=0.4)", "pi_mix_40"),
        ("pi_mix_50 (2-comp, op=0.5)", "pi_mix_50"),
        ("pi_mix_60 (2-comp, op=0.6)", "pi_mix_60"),
        ("fs_mean_core (raw +-100)", "fs_mean_core"),
        ("p_core_b0 (+-100, b=0)", "p_core_b0"),
        ("pi_core_50 (+-100 mix)", "pi_core_50"),
    ]

    print("\nElement-level correlations with scATAC (+-250 bp, all chr8+chr20 active cCREs):")
    print(f"{'Fiber-seq metric':<30s} {'Spearman':>9s} {'Pearson(lin)':>13s} {'Pearson(log)':>13s} {'Pearson(nz)':>12s} {'Disatt. Sp':>11s}")
    for label, col in fs_metrics:
        s = el[col]
        ok = s.notna() & np.isfinite(s) & sc_lin.notna()
        sp = float(stats.spearmanr(s[ok], sc_lin[ok]).statistic)
        pr_lin = float(stats.pearsonr(s[ok], sc_lin[ok]).statistic)
        pr_log = float(stats.pearsonr(s[ok], sc_log_raw[ok]).statistic)
        pr_nz = float(stats.pearsonr(s[ok], sc_nz[ok]).statistic)
        # Disattenuate Spearman using p_b0 reliability as approx
        denom = math.sqrt(rel_sc_s * (rel_fs_raw_s if "raw" in col or col == "fs_mean" else rel_fs_b0_s))
        print(f"{label:<30s} {sp:9.4f} {pr_lin:13.4f} {pr_log:13.4f} {pr_nz:12.4f} {sp/denom:11.4f}")

    # Power-law / functional form between scATAC mean and Fiber-seq p(b=0) / pi_mix_50
    ok_pos = (el["scatac_mean"] > 0.005) & (el["pi_mix_50"] > 0.01) & (el["p_b0_fix1"] > 0.01)
    slope_pi, intercept_pi, r_pi, _, _ = stats.linregress(
        np.log10(el.loc[ok_pos, "pi_mix_50"]), np.log10(el.loc[ok_pos, "scatac_mean"])
    )
    slope_p, intercept_p, r_p, _, _ = stats.linregress(
        np.log10(el.loc[ok_pos, "p_b0_fix1"]), np.log10(el.loc[ok_pos, "scatac_mean"])
    )
    # Excess above background p_b0_fix1 - 0.055
    el["p_b0_excess"] = el["p_b0_fix1"] - float(el["p_b0_fix1"].quantile(0.01))
    ok_ex = (el["scatac_mean"] > 0.005) & (el["p_b0_excess"] > 0.01)
    slope_ex, _, r_ex, _, _ = stats.linregress(
        np.log10(el.loc[ok_ex, "p_b0_excess"]), np.log10(el.loc[ok_ex, "scatac_mean"])
    )
    print(f"\nLog-log power-law fits (scATAC_mean ~ FS^alpha):")
    print(f"  vs pi_mix_50 : alpha = {slope_pi:.3f}, r = {r_pi:.4f} (R^2 = {r_pi**2:.4f})")
    print(f"  vs p_b0_fix1 : alpha = {slope_p:.3f}, r = {r_p:.4f} (R^2 = {r_p**2:.4f})")
    print(f"  vs p_b0_ex   : alpha = {slope_ex:.3f}, r = {r_ex:.4f} (R^2 = {r_ex**2:.4f})")

    # Breakdown by ENCODE cCRE class!
    print("\nBreakdown by ENCODE cCRE class (medians & within-class correlations):")
    rows_cls = []
    for cls, g in el.groupby("ccre_class"):
        if len(g) < 30:
            continue
        sp_raw = float(stats.spearmanr(g["fs_mean"], g["scatac_mean"]).statistic)
        sp_b0 = float(stats.spearmanr(g["p_b0_fix1"], g["scatac_mean"]).statistic)
        sp_pi = float(stats.spearmanr(g["pi_mix_50"], g["scatac_mean"]).statistic)
        # Ratio of scATAC mean to Fiber-seq open-molecule fraction (Tn5 cuts per open chromosome!)
        ratio = np.median(g["scatac_mean"] / np.maximum(g["pi_mix_50"], 0.02))
        rows_cls.append(
            {
                "ccre_class": cls,
                "n": len(g),
                "med_gc": g["gc"].median(),
                "med_scatac": g["scatac_mean"].median(),
                "med_fs_raw": g["fs_mean"].median(),
                "med_p_b0": g["p_b0_fix1"].median(),
                "med_pi50": g["pi_mix_50"].median(),
                "scatac/pi50": ratio,
                "Sp(raw)": sp_raw,
                "Sp(p_b0)": sp_b0,
                "Sp(pi50)": sp_pi,
            }
        )
    print(pd.DataFrame(rows_cls).sort_values("n", ascending=False).to_string(index=False, float_format=lambda x: f"{x:.4f}"))

    # Check what explains the residuals between log(scATAC) and log(p_b0) / pi_mix_50!
    ok = (el["scatac_mean"] > 0.002) & (el["pi_mix_50"] > 0.005)
    sub = el.loc[ok].copy()
    sub["log_sc"] = np.log(sub["scatac_mean"])
    sub["log_pi"] = np.log(sub["pi_mix_50"])
    sub["log_pb0"] = np.log(sub["p_b0_fix1"])
    s_, i_, _, _, _ = stats.linregress(sub["log_pb0"], sub["log_sc"])
    sub["resid_sc_given_fs"] = sub["log_sc"] - (i_ + s_ * sub["log_pb0"])
    print("\nCorrelates of residual log(scATAC) given log(Fiber-seq p_b0):")
    for col in ["gc", "mean_called_at", "mean_b", "beta_b", "scatac_fano", "var_bio"]:
        r = float(stats.spearmanr(sub["resid_sc_given_fs"], sub[col], nan_policy="omit").statistic)
        print(f"  Spearman(resid, {col:<16s}) = {r:+.4f}")
    print("  Mean residual log(scATAC | FS p_b0) by cCRE class (positive = relatively more scATAC than Fiber-seq):")
    for cls, g in sub.groupby("ccre_class"):
        if len(g) >= 30:
            print(f"    {cls:<18s} (n={len(g):4d}): {g['resid_sc_given_fs'].mean():+.4f} (exp={math.exp(g['resid_sc_given_fs'].mean()):.2f}x)")
    print(f"    CTCF-bound=True    (n={sub['ctcf_bound'].sum():4d}): {sub.loc[sub['ctcf_bound'], 'resid_sc_given_fs'].mean():+.4f}")
    print(f"    CTCF-bound=False   (n={(~sub['ctcf_bound']).sum():4d}): {sub.loc[~sub['ctcf_bound'], 'resid_sc_given_fs'].mean():+.4f}")

    # Pair-level analysis
    print("\n================ PAIR-LEVEL CO-ACCESSIBILITY (chr8 + chr20, +-250 bp, n=" + str(len(pdf)) + ") ================")
    sc_r = pdf["scatac_r"]
    sc_sh = float(stats.spearmanr(pdf["scatac_r_h1"], pdf["scatac_r_h2"], nan_policy="omit").statistic)
    sc_rel = spearman_brown(sc_sh)
    print(f"scATAC pair r: mean={sc_r.mean():.5f}, sd={sc_r.std():.5f}, split-half Sp={sc_sh:.4f}, reliability={sc_rel:.4f}, ceiling={math.sqrt(sc_rel):.4f}")

    print(f"\n{'Fiber-seq pair r variant':<22s} {'Mean r':>8s} {'SD r':>8s} {'SH Sp':>8s} {'Reliab':>8s} {'Sp(scATAC)':>11s} {'Pr(scATAC)':>11s} {'Disatt Sp':>10s}")
    for name in ["raw", "b_lin", "b_poly3", "b_logit1", "b_logit_free", "lb_lin", "lb_poly3", "logit1_plus_lvl"]:
        r = pdf[f"r_{name}"]
        r1 = pdf[f"r1_{name}"]
        r2 = pdf[f"r2_{name}"]
        ok = r.notna() & r1.notna() & r2.notna() & sc_r.notna()
        sh = float(stats.spearmanr(r1[ok], r2[ok]).statistic)
        rl = spearman_brown(sh)
        sp = float(stats.spearmanr(r[ok], sc_r[ok]).statistic)
        pr = float(stats.pearsonr(r[ok], sc_r[ok]).statistic)
        dis = sp / math.sqrt(max(sc_rel * rl, 1e-6)) if rl > 0 else math.nan
        print(f"{name:<22s} {r[ok].mean():8.4f} {r[ok].std():8.4f} {sh:8.4f} {rl:8.4f} {sp:11.4f} {pr:11.4f} {dis:10.4f}")

    # Compare the scaling of scATAC r vs Fiber-seq r using capture rate sqrt(d_p * d_q)
    # Note: d_p = scatac_counts_p / scatac_cells = mean insertions per cell
    d_p = pdf["scatac_counts_p"] / pdf["scatac_cells"]
    d_q = pdf["scatac_counts_q"] / pdf["scatac_cells"]
    pdf["sqrt_dpdq"] = np.sqrt(d_p * d_q)
    # Bin pairs by Fiber-seq lb_lin partial r deciles and see scATAC r & scaled scATAC r
    print("\nMean scATAC r by Fiber-seq (lb_lin) decile (and expected attenuation scale):")
    pdf["fs_dec"] = pd.qcut(pdf["r_lb_lin"], 10, labels=False) + 1
    dtab = pdf.groupby("fs_dec").agg(
        n=("p", "count"),
        fs_lb_lin=("r_lb_lin", "mean"),
        fs_b_logit1=("r_b_logit1", "mean"),
        scatac_r=("scatac_r", "mean"),
        med_sqrt_dd=("sqrt_dpdq", "median"),
    )
    print(dtab.to_string(float_format=lambda x: f"{x:.5f}"))

    # Check if scaling Fiber-seq r by sqrt(d_p * d_q) improves correlation with scATAC r!
    ok = pdf["r_lb_lin"].notna() & pdf["scatac_r"].notna()
    for name in ["b_logit1", "b_poly3", "lb_lin", "lb_poly3"]:
        raw_sp = float(stats.spearmanr(pdf.loc[ok, f"r_{name}"], pdf.loc[ok, "scatac_r"]).statistic)
        scaled = pdf.loc[ok, f"r_{name}"] * pdf.loc[ok, "sqrt_dpdq"]
        sc_sp = float(stats.spearmanr(scaled, pdf.loc[ok, "scatac_r"]).statistic)
        sc_pr = float(stats.pearsonr(scaled, pdf.loc[ok, "scatac_r"]).statistic)
        raw_pr = float(stats.pearsonr(pdf.loc[ok, f"r_{name}"], pdf.loc[ok, "scatac_r"]).statistic)
        # Slope of scatac_r on (r_fs * sqrt_dpdq)
        slope = float(np.cov(pdf.loc[ok, "scatac_r"], scaled)[0, 1] / np.var(scaled))
        print(f"  {name:<14s}: unscaled Sp={raw_sp:.4f} Pr={raw_pr:.4f} | *sqrt(d_p d_q): Sp={sc_sp:.4f} Pr={sc_pr:.4f}, OLS slope={slope:.3f}")

    # Plot key diagnostic figure (2x2)
    fig, axes = plt.subplots(2, 2, figsize=(11, 9.5), dpi=130)

    # Panel A: Fiber-seq p(b_m=0) vs scATAC mean cuts/cell (hexbin / scatter colored by class)
    ax = axes[0, 0]
    cls_colors = {
        "PLS": "#d62728",
        "pELS": "#ff7f0e",
        "dELS": "#1f77b4",
        "CTCF-only": "#2ca02c",
        "DNase-H3K4me3": "#9467bd",
        "Low-DNase": "#7f7f7f",
    }
    for cls in ["Low-DNase", "dELS", "pELS", "CTCF-only", "DNase-H3K4me3", "PLS"]:
        g = el[el["ccre_class"] == cls]
        if len(g) == 0:
            continue
        ax.scatter(
            g["p_b0_fix1"],
            g["scatac_mean"] + 1e-4,
            s=6,
            alpha=0.35,
            c=cls_colors.get(cls, "#333333"),
            label=f"{cls} (n={len(g)})",
            rasterized=True,
        )
    ax.set_yscale("log")
    ax.set_xlabel("Fiber-seq m6A rate at $b_m=0$ ($\\sigma(a_e)$, ±250 bp)")
    ax.set_ylabel("scATAC mean insertions / cell (±250 bp)")
    ax.set_title(f"Element accessibility (Spearman={stats.spearmanr(el['p_b0_fix1'], el['scatac_mean']).statistic:.3f})")
    ax.legend(fontsize=7.5, markerscale=2.2, frameon=True, loc="lower right")
    ax.grid(alpha=0.25)

    # Panel B: 2-component b_m-adjusted open-molecule fraction vs scATAC mean (log-log)
    ax = axes[0, 1]
    for cls in ["Low-DNase", "dELS", "pELS", "CTCF-only", "DNase-H3K4me3", "PLS"]:
        g = el[el["ccre_class"] == cls]
        if len(g) == 0:
            continue
        ax.scatter(
            g["pi_mix_50"] + 1e-3,
            g["scatac_mean"] + 1e-4,
            s=6,
            alpha=0.35,
            c=cls_colors.get(cls, "#333333"),
            rasterized=True,
        )
    xs = np.logspace(-2, 0, 100)
    ax.plot(xs, 10 ** (intercept_pi + slope_pi * np.log10(xs)), "k--", lw=1.5, label=f"Power law $\\alpha={slope_pi:.2f}$")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Fiber-seq $b_m$-adjusted open-molecule fraction $\\pi_e$")
    ax.set_ylabel("scATAC mean insertions / cell")
    ax.set_title(f"Open-molecule fraction vs scATAC (log-log r={r_pi:.3f})")
    ax.legend(fontsize=8, frameon=True)
    ax.grid(alpha=0.25)

    # Panel C: Residual log(scATAC | FS p_b0) by cCRE class & GC
    ax = axes[1, 0]
    order_cls = ["PLS", "pELS", "dELS", "DNase-H3K4me3", "CTCF-only", "Low-DNase"]
    box_data = [sub.loc[sub["ccre_class"] == c, "resid_sc_given_fs"].to_numpy() for c in order_cls if (sub["ccre_class"] == c).sum() >= 30]
    box_labels = [c for c in order_cls if (sub["ccre_class"] == c).sum() >= 30]
    bp = ax.boxplot(box_data, labels=box_labels, showfliers=False, patch_artist=True)
    for patch, c in zip(bp["boxes"], box_labels):
        patch.set_facecolor(cls_colors.get(c, "#cccccc"))
        patch.set_alpha(0.6)
    ax.axhline(0, color="k", ls="--", lw=1)
    ax.set_ylabel("Residual log(scATAC) given Fiber-seq $p(b_m=0)$")
    ax.set_title("Assay divergence by ENCODE cCRE class")
    ax.tick_params(axis="x", rotation=20)
    ax.grid(alpha=0.25, axis="y")

    # Panel D: Pair-level decile relationship (Fiber-seq vs scATAC r)
    ax = axes[1, 1]
    dtab_b = pdf.groupby(pd.qcut(pdf["r_b_logit1"], 10, labels=False)).agg(
        x=("r_b_logit1", "mean"), y=("scatac_r", "mean"), se=("scatac_r", lambda s: s.std() / math.sqrt(len(s)))
    )
    dtab_lb = pdf.groupby(pd.qcut(pdf["r_lb_lin"], 10, labels=False)).agg(
        x=("r_lb_lin", "mean"), y=("scatac_r", "mean"), se=("scatac_r", lambda s: s.std() / math.sqrt(len(s)))
    )
    ax.errorbar(dtab_lb["x"], dtab_lb["y"] * 1000, yerr=1.96 * dtab_lb["se"] * 1000, fmt="o-", label="Partial r (level + $b_m$)")
    ax.errorbar(dtab_b["x"], dtab_b["y"] * 1000, yerr=1.96 * dtab_b["se"] * 1000, fmt="s--", label="Logit $b_m$-only residual r")
    ax.axhline(0, color="gray", ls=":", lw=1)
    ax.axvline(0, color="gray", ls=":", lw=1)
    ax.set_xlabel("Fiber-seq CRE-pair correlation (decile mean)")
    ax.set_ylabel("scATAC CRE-pair $r \\times 10^3$ (mean ± 95% CI)")
    ax.set_title("Pair-level co-accessibility: Fiber-seq vs scATAC")
    ax.legend(fontsize=8, frameon=True)
    ax.grid(alpha=0.25)

    plt.tight_layout()
    fig.savefig(OUT_DIR / "scatac_vs_fiberseq_summary.png")
    plt.close(fig)
    print(f"\nSaved figure to {OUT_DIR / 'scatac_vs_fiberseq_summary.png'}")


def main() -> None:
    elems = load_candidates(CANDIDATES_BED, VAL_CHROMS)
    print(f"Loaded {len(elems):,} active cCREs on {VAL_CHROMS}")
    elems = load_scatac_marginals(PILEUP_ROOT, elems)
    el, lanes_by_chrom = analyze_elements(elems)
    pdf = analyze_pairs_nonlinear_bm(lanes_by_chrom)
    summarize_and_plot(el, pdf)


if __name__ == "__main__":
    main()
