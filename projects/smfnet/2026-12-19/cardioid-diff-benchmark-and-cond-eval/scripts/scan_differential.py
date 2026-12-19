"""Comprehensive enzyme-efficiency-controlled differential Fiber-seq scan (father 002_3 vs proband 002_1).

For every window in kept_windows.bed on the given chromosomes, evaluates the exact 1,024 bp
SMF window scored by the 2 kb model (centre +/- 512 bp, inside the 2,114 bp region) across
four complementary axes after controlling for pooled-reference per-molecule efficiency b_m:

  A. Mean accessibility (1,024 bp window & +/-150 bp core):
     - 1:1 greedy nearest-b_m matched molecule pairs (|db| <= 0.15)
     - All-molecule OLS adjusted for b_m + b_m^2
  B. Binary open-molecule fraction on b_m-matched pairs (core > 0.35, any 128 bp bin > 0.50)
  C. Spatial / footprint shape on b_m-matched pairs:
     - 8 x 128 bp bin paired z-scores (max |z| across bins)
     - Mean-centred bin shape (bin - mol_win_mean), max |z| across bins
     - Cross-validated per-site log-likelihood gain vs label-permuted null
  D. Molecule heterogeneity & accessible run lengths on b_m-matched pairs:
     - Brown-Forsythe dispersion test on |win_frac - med| and |core_frac - med|
     - Per-molecule max contiguous accessible A/T run length (bp)
  + Haplotype diagnostic: within-sample HP1 vs HP2 z-score (controlling for b_m) to detect
    cis-SNP / allele-specific accessibility effects.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from pyfaidx import Fasta
from scipy import stats
from smf_net.figwig_data import MoleculeLanes


def match_by_b(b0: np.ndarray, b1: np.ndarray, caliper: float = 0.15) -> tuple[np.ndarray, np.ndarray]:
    """Optimal 1:1 sorted matching on scalar b_m within |b0 - b1| <= caliper."""
    o0 = np.argsort(b0)
    o1 = np.argsort(b1)
    i = j = 0
    m0, m1 = [], []
    n0, n1 = len(o0), len(o1)
    while i < n0 and j < n1:
        diff = b0[o0[i]] - b1[o1[j]]
        if abs(diff) <= caliper:
            m0.append(o0[i])
            m1.append(o1[j])
            i += 1
            j += 1
        elif diff < 0:
            i += 1
        else:
            j += 1
    return np.array(m0, dtype=np.int64), np.array(m1, dtype=np.int64)


def ols_cond_test(y: np.ndarray, cond: np.ndarray, b: np.ndarray) -> tuple[float, float, float]:
    """OLS y ~ 1 + cond + b + b^2; returns (beta_cond, t_stat, p_val)."""
    n = len(y)
    if n < 10 or cond.sum() < 4 or (n - cond.sum()) < 4:
        return np.nan, np.nan, np.nan
    bc = b - b.mean()
    X = np.column_stack([np.ones(n), cond, bc, bc * bc])
    coef, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ coef
    dof = n - X.shape[1]
    if dof <= 1:
        return np.nan, np.nan, np.nan
    s2 = float((resid @ resid) / dof)
    try:
        cov = s2 * np.linalg.inv(X.T @ X)
    except np.linalg.LinAlgError:
        return np.nan, np.nan, np.nan
    se = np.sqrt(max(cov[1, 1], 0.0))
    if se <= 1e-12:
        return float(coef[1]), 0.0, 1.0
    t = float(coef[1] / se)
    p = float(2.0 * stats.t.sf(abs(t), df=dof))
    return float(coef[1]), t, p


def paired_test(x0: np.ndarray, x1: np.ndarray) -> tuple[float, float, float]:
    """Paired t-test on x1 - x0; returns (mean_diff, t_stat, p_val)."""
    ok = np.isfinite(x0) & np.isfinite(x1)
    d = x1[ok] - x0[ok]
    n = len(d)
    if n < 6:
        return np.nan, np.nan, np.nan
    mean = float(d.mean())
    sd = float(d.std(ddof=1))
    if sd <= 1e-12:
        return mean, 0.0, 1.0
    t = mean / (sd / np.sqrt(n))
    p = float(2.0 * stats.t.sf(abs(t), df=n - 1))
    return mean, float(t), p


def max_accessible_run_bp(calls_at: np.ndarray, at_pos: np.ndarray) -> np.ndarray:
    """Per-molecule longest contiguous run of accessible (1) A/T calls, measured in genomic bp.

    A run continues across non-A/T bases and no-calls (-1) are treated as breaking the run,
    measuring the genomic span (bp) from first to last accessible A/T in the longest run.
    """
    n_mols, n_sites = calls_at.shape
    out = np.zeros(n_mols, dtype=np.float32)
    if n_sites == 0:
        return out
    for m in range(n_mols):
        row = calls_at[m]
        best = 0
        start_pos = -1
        for k in range(n_sites):
            if row[k] == 1:
                if start_pos < 0:
                    start_pos = int(at_pos[k])
                span = int(at_pos[k]) - start_pos + 1
                if span > best:
                    best = span
            else:
                start_pos = -1
        out[m] = best
    return out


def cv_gain(c0: np.ndarray, c1: np.ndarray, rng: np.random.Generator) -> tuple[float, int]:
    """Cross-validated per-site log-likelihood gain (nats) of condition-specific over pooled rates."""
    halves = []
    for calls in (c0, c1):
        order = rng.permutation(len(calls))
        halves.append((calls[order[::2]], calls[order[1::2]]))
    gain, scored = 0.0, 0
    for fit, test in ((0, 1), (1, 0)):
        cnt = [((h[fit] == 1).sum(0), (h[fit] != -1).sum(0)) for h in halves]
        pooled = (cnt[0][0] + cnt[1][0] + 0.5) / (cnt[0][1] + cnt[1][1] + 1.0)
        for c in range(2):
            p = (cnt[c][0] + 0.5) / (cnt[c][1] + 1.0)
            x = halves[c][test]
            acc, obs = (x == 1).sum(0), (x != -1).sum(0)
            gain += float(
                (acc * (np.log(p) - np.log(pooled)) + (obs - acc) * (np.log1p(-p) - np.log1p(-pooled))).sum()
            )
            scored += int(obs.sum())
    return gain, scored


HEADER = [
    "chrom", "start", "end", "name", "cls", "gc",
    "n0", "n1", "n_pairs", "mean_db",
    "mean_win0", "mean_win1", "d_win_match", "t_win_match", "p_win_match",
    "d_win_ols", "t_win_ols", "p_win_ols",
    "mean_core0", "mean_core1", "d_core_match", "t_core_match", "p_core_match",
    "d_core_ols", "t_core_ols", "p_core_ols",
    "open_core0", "open_core1", "d_open_core", "t_open_core", "p_open_core",
    "open_any0", "open_any1", "d_open_any", "t_open_any", "p_open_any",
    "max_bin_idx", "max_bin_d", "max_bin_t", "p_max_bin",
    "max_shape_idx", "max_shape_d", "max_shape_t", "p_max_shape",
    "cv_gain_mnats", "perm_cv_gain_mnats",
    "sd_win0", "sd_win1", "t_var_win", "p_var_win",
    "sd_core0", "sd_core1", "t_var_core", "p_var_core",
    "run_bp0", "run_bp1", "d_run_bp", "t_run_bp", "p_run_bp",
    "hp_t0", "hp_p0", "hp_t1", "hp_p1",
]


def scan_chrom(job):
    chrom, windows, figwig_dirs, eff_dirs, fasta_path, caliper, seed = job
    lanes = [MoleculeLanes(Path(d) / f"{chrom}.fw") for d in figwig_dirs]
    effs = [np.load(Path(d) / f"{chrom}.efficiency.npz")["efficiency"] for d in eff_dirs]
    hps = [np.load(Path(d) / f"{chrom}.molecules.npz")["haplotype"] for d in figwig_dirs]
    seq = str(Fasta(fasta_path, as_raw=True)[chrom][:]).upper()
    rng = np.random.default_rng([seed, int.from_bytes(chrom.encode(), "little") % 2**31])

    smf_len = 1024
    half_smf = smf_len // 2
    n_bins = 8
    bin_w = smf_len // n_bins  # 128 bp

    out_rows = []
    for w in windows:
        mid = (w["start"] + w["end"]) // 2
        smf_lo, smf_hi = mid - half_smf, mid + half_smf
        if smf_lo < 0 or smf_hi > lanes[0].chrom_length:
            continue

        s_arr = np.frombuffer(seq[smf_lo:smf_hi].encode(), dtype=np.uint8)
        at_mask = (s_arr == ord("A")) | (s_arr == ord("T"))
        at_pos = np.flatnonzero(at_mask)
        if len(at_pos) < 50:
            continue
        core_rel = (at_pos >= half_smf - 150) & (at_pos <= half_smf + 150)
        bin_idx = at_pos // bin_w  # 0..7

        per_cond = []
        for c in range(2):
            ln = lanes[c]
            mols = ln.overlapping(w["start"], w["end"], w["end"] - w["start"])
            b = effs[c][mols]
            ok = np.isfinite(b)
            mols, b = mols[ok], b[ok]
            hp = hps[c][mols]
            if len(mols) < 8:
                break
            calls = ln.calls(mols, smf_lo, smf_len).numpy()[:, at_pos]  # 1 prot, 0 acc, -1 none
            calls = np.where(calls == -1, -1, 1 - calls).astype(np.int8)  # 1 acc, 0 prot, -1 none
            obs = (calls != -1).sum(1)
            keep = obs >= 50
            if keep.sum() < 8:
                break
            calls, b, hp = calls[keep], b[keep], hp[keep]
            per_cond.append((calls, b, hp))
        if len(per_cond) < 2:
            continue

        c0, b0, hp0 = per_cond[0]
        c1, b1, hp1 = per_cond[1]

        def summarize(calls):
            obs = (calls != -1).sum(1)
            win = (calls == 1).sum(1) / obs
            cc = calls[:, core_rel]
            cobs = (cc != -1).sum(1)
            core = np.where(cobs >= 10, (cc == 1).sum(1) / np.maximum(cobs, 1), np.nan)
            bins = np.full((len(calls), n_bins), np.nan, dtype=np.float64)
            for k in range(n_bins):
                bk = calls[:, bin_idx == k]
                bobs = (bk != -1).sum(1)
                bins[:, k] = np.where(bobs >= 8, (bk == 1).sum(1) / np.maximum(bobs, 1), np.nan)
            return win, core, bins

        win0, core0, bins0 = summarize(c0)
        win1, core1, bins1 = summarize(c1)

        # All-molecule OLS adjusted for b + b^2
        y_win = np.concatenate([win0, win1])
        cond_all = np.concatenate([np.zeros(len(win0)), np.ones(len(win1))])
        b_all = np.concatenate([b0, b1])
        d_win_ols, t_win_ols, p_win_ols = ols_cond_test(y_win, cond_all, b_all)

        y_core = np.concatenate([core0, core1])
        ok_c = np.isfinite(y_core)
        d_core_ols, t_core_ols, p_core_ols = ols_cond_test(y_core[ok_c], cond_all[ok_c], b_all[ok_c])

        # Within-sample haplotype test (HP=1 vs HP=2) on 1,024 bp window controlling for b_m
        hp_res = []
        for win_s, b_s, hp_s in ((win0, b0, hp0), (win1, b1, hp1)):
            tagged = (hp_s == 1) | (hp_s == 2)
            if tagged.sum() >= 12 and (hp_s == 1).sum() >= 4 and (hp_s == 2).sum() >= 4:
                _, ht, hp_p = ols_cond_test(win_s[tagged], (hp_s[tagged] == 2).astype(float), b_s[tagged])
            else:
                ht, hp_p = np.nan, np.nan
            hp_res.extend([ht, hp_p])

        # 1:1 b_m matching
        m0, m1 = match_by_b(b0, b1, caliper=caliper)
        n_pairs = len(m0)
        if n_pairs < 8:
            continue
        mean_db = float((b1[m1] - b0[m0]).mean())

        w0m, w1m = win0[m0], win1[m1]
        k0m, k1m = core0[m0], core1[m1]
        b0m, b1m = bins0[m0], bins1[m1]

        d_win_m, t_win_m, p_win_m = paired_test(w0m, w1m)
        d_core_m, t_core_m, p_core_m = paired_test(k0m, k1m)

        # Binary openness on matched molecules
        oc0 = (k0m > 0.35).astype(float)
        oc1 = (k1m > 0.35).astype(float)
        oc0[~np.isfinite(k0m)] = np.nan
        oc1[~np.isfinite(k1m)] = np.nan
        d_oc, t_oc, p_oc = paired_test(oc0, oc1)

        oa0 = (np.nanmax(b0m, axis=1) > 0.50).astype(float)
        oa1 = (np.nanmax(b1m, axis=1) > 0.50).astype(float)
        d_oa, t_oa, p_oa = paired_test(oa0, oa1)

        # 8 x 128 bp bins: raw matched difference & mean-centred shape difference
        best_bi, best_bd, best_bt, best_bp = -1, np.nan, 0.0, 1.0
        best_si, best_sd, best_st, best_sp = -1, np.nan, 0.0, 1.0
        s0m = b0m - w0m[:, None]
        s1m = b1m - w1m[:, None]
        for k in range(n_bins):
            bd, bt, bp = paired_test(b0m[:, k], b1m[:, k])
            if np.isfinite(bt) and abs(bt) > abs(best_bt):
                best_bi, best_bd, best_bt, best_bp = k, bd, bt, bp
            sd, st, sp = paired_test(s0m[:, k], s1m[:, k])
            if np.isfinite(st) and abs(st) > abs(best_st):
                best_si, best_sd, best_st, best_sp = k, sd, st, sp
        p_max_bin = min(1.0, best_bp * n_bins)
        p_max_shape = min(1.0, best_sp * n_bins)

        # Cross-validated per-site LL gain on b_m-matched molecules + permuted null
        c0m, c1m = c0[m0], c1[m1]
        g_raw, g_n = cv_gain(c0m, c1m, rng)
        pooled_m = np.concatenate([c0m, c1m], axis=0)
        perm = rng.permutation(len(pooled_m))
        g_perm, _ = cv_gain(pooled_m[perm[:n_pairs]], pooled_m[perm[n_pairs:]], rng)
        cv_mnats = 1000.0 * g_raw / max(g_n, 1)
        perm_mnats = 1000.0 * g_perm / max(g_n, 1)

        # Dispersion (Brown-Forsythe on matched molecules)
        dev_w0 = np.abs(w0m - np.median(w0m))
        dev_w1 = np.abs(w1m - np.median(w1m))
        _, t_vw, p_vw = paired_test(dev_w0, dev_w1)

        ok_km = np.isfinite(k0m) & np.isfinite(k1m)
        if ok_km.sum() >= 6:
            dev_k0 = np.abs(k0m[ok_km] - np.median(k0m[ok_km]))
            dev_k1 = np.abs(k1m[ok_km] - np.median(k1m[ok_km]))
            _, t_vk, p_vk = paired_test(dev_k0, dev_k1)
            sdk0, sdk1 = float(k0m[ok_km].std(ddof=1)), float(k1m[ok_km].std(ddof=1))
        else:
            t_vk, p_vk, sdk0, sdk1 = np.nan, np.nan, np.nan, np.nan

        # Accessible run length (bp) on matched molecules
        run0 = max_accessible_run_bp(c0m, at_pos)
        run1 = max_accessible_run_bp(c1m, at_pos)
        d_run, t_run, p_run = paired_test(run0, run1)

        out_rows.append([
            chrom, w["start"], w["end"], w["name"], w["cls"], w["gc"],
            len(win0), len(win1), n_pairs, mean_db,
            float(w0m.mean()), float(w1m.mean()), d_win_m, t_win_m, p_win_m,
            d_win_ols, t_win_ols, p_win_ols,
            float(np.nanmean(k0m)), float(np.nanmean(k1m)), d_core_m, t_core_m, p_core_m,
            d_core_ols, t_core_ols, p_core_ols,
            float(np.nanmean(oc0)), float(np.nanmean(oc1)), d_oc, t_oc, p_oc,
            float(oa0.mean()), float(oa1.mean()), d_oa, t_oa, p_oa,
            best_bi, best_bd, best_bt, p_max_bin,
            best_si, best_sd, best_st, p_max_shape,
            cv_mnats, perm_mnats,
            float(w0m.std(ddof=1)), float(w1m.std(ddof=1)), t_vw, p_vw,
            sdk0, sdk1, t_vk, p_vk,
            float(run0.mean()), float(run1.mean()), d_run, t_run, p_run,
            hp_res[0], hp_res[1], hp_res[2], hp_res[3],
        ])
    print(f"{chrom}: scanned {len(out_rows)} windows", flush=True)
    return out_rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--regions", required=True, help="kept_windows.bed")
    ap.add_argument("--figwig-dirs", nargs=2, required=True)
    ap.add_argument("--eff-dirs", nargs=2, required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--chroms", nargs="+", required=True)
    ap.add_argument("--caliper", type=float, default=0.15)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    by_chrom = {c: [] for c in args.chroms}
    with open(args.regions) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] in by_chrom:
                by_chrom[f[0]].append({
                    "chrom": f[0], "start": int(f[1]), "end": int(f[2]),
                    "name": f[3], "cls": f[4], "gc": float(f[5]),
                })

    jobs = [
        (c, by_chrom[c], args.figwig_dirs, args.eff_dirs, args.fasta, args.caliper, args.seed)
        for c in args.chroms
        if by_chrom[c]
    ]
    with ProcessPoolExecutor(min(args.workers, len(jobs))) as pool, open(args.out, "w") as out:
        out.write("\t".join(HEADER) + "\n")
        for rows in pool.map(scan_chrom, jobs):
            for r in rows:
                out.write("\t".join(f"{v:.6g}" if isinstance(v, float) else str(v) for v in r) + "\n")


if __name__ == "__main__":
    main()
