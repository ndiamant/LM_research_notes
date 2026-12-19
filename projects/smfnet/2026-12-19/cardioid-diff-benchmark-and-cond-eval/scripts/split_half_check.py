"""Exact disjoint-molecule split-half reproducibility & spatial/cluster decomposition on val chroms.

Splits each sample's molecules in two disjoint halves (A, B), performs 1:1 b_m matching
independently inside half A and half B, and computes corr(d_A, d_B) for:
  - win_match (1,024 bp window mean)
  - core_match (+/-150 bp core mean)
  - core_minus_win (pure localized peak excess over its own 1 kb window!)
  - open_core (core > 0.35)
Also checks permutation null (randomly flipping pair signs) to verify exact t^2 calibration.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from pyfaidx import Fasta
from scipy.stats import pearsonr, spearmanr
from smf_net.figwig_data import MoleculeLanes


def match_by_b(b0: np.ndarray, b1: np.ndarray, caliper: float = 0.15):
    o0, o1 = np.argsort(b0), np.argsort(b1)
    i = j = 0
    m0, m1 = [], []
    while i < len(o0) and j < len(o1):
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


def run_chrom(job):
    chrom, windows, figwig_dirs, eff_dirs, fasta_path, caliper, seed = job
    lanes = [MoleculeLanes(Path(d) / f"{chrom}.fw") for d in figwig_dirs]
    effs = [np.load(Path(d) / f"{chrom}.efficiency.npz")["efficiency"] for d in eff_dirs]
    seq = str(Fasta(fasta_path, as_raw=True)[chrom][:]).upper()
    rng = np.random.default_rng([seed, int.from_bytes(chrom.encode(), "little") % 2**31])

    # Assign every molecule permanently to half 0 or half 1 (so adjacent windows share the same split!)
    halves_id = [rng.integers(0, 2, size=len(ln)) for ln in lanes]

    rows = []
    for w in windows:
        mid = (w["start"] + w["end"]) // 2
        smf_lo, smf_hi = mid - 512, mid + 512
        if smf_lo < 0 or smf_hi > lanes[0].chrom_length:
            continue
        s_arr = np.frombuffer(seq[smf_lo:smf_hi].encode(), dtype=np.uint8)
        at_pos = np.flatnonzero((s_arr == ord("A")) | (s_arr == ord("T")))
        if len(at_pos) < 50:
            continue
        core_rel = (at_pos >= 512 - 150) & (at_pos <= 512 + 150)

        data = []
        for c in range(2):
            ln = lanes[c]
            mols = ln.overlapping(w["start"], w["end"], w["end"] - w["start"])
            b = effs[c][mols]
            ok = np.isfinite(b)
            mols, b = mols[ok], b[ok]
            h = halves_id[c][mols]
            if len(mols) < 12:
                break
            calls = ln.calls(mols, smf_lo, 1024).numpy()[:, at_pos]
            calls = np.where(calls == -1, -1, 1 - calls).astype(np.int8)
            obs = (calls != -1).sum(1)
            keep = obs >= 50
            if keep.sum() < 12:
                break
            calls, b, h = calls[keep], b[keep], h[keep]
            win = (calls == 1).sum(1) / obs[keep]
            cc = calls[:, core_rel]
            cobs = (cc != -1).sum(1)
            core = np.where(cobs >= 10, (cc == 1).sum(1) / np.maximum(cobs, 1), np.nan)
            data.append((win, core, b, h))
        if len(data) < 2:
            continue

        (w0, k0, b0, h0), (w1, k1, b1, h1) = data
        vals = {}
        ok_both = True
        for hid in (0, 1):
            i0 = np.flatnonzero(h0 == hid)
            i1 = np.flatnonzero(h1 == hid)
            m0, m1 = match_by_b(b0[i0], b1[i1], caliper=caliper)
            if len(m0) < 5:
                ok_both = False
                break
            j0, j1 = i0[m0], i1[m1]
            vals[f"dw{hid}"] = float((w1[j1] - w0[j0]).mean())
            ok_k = np.isfinite(k0[j0]) & np.isfinite(k1[j1])
            if ok_k.sum() < 5:
                ok_both = False
                break
            dk = k1[j1][ok_k] - k0[j0][ok_k]
            dex = (k1[j1][ok_k] - w1[j1][ok_k]) - (k0[j0][ok_k] - w0[j0][ok_k])
            vals[f"dk{hid}"] = float(dk.mean())
            vals[f"dex{hid}"] = float(dex.mean())
            vals[f"mean_k{hid}"] = float(0.5 * (k0[j0][ok_k].mean() + k1[j1][ok_k].mean()))
            vals[f"np{hid}"] = len(m0)
        if not ok_both:
            continue
        # Permuted pair-sign t^2 on full matched pairs to check exact null t^2
        m0f, m1f = match_by_b(b0, b1, caliper=caliper)
        if len(m0f) < 8:
            continue
        dw_pair = w1[m1f] - w0[m0f]
        signs = rng.choice([-1.0, 1.0], size=len(dw_pair))
        dw_p = dw_pair * signs
        sd_p = dw_p.std(ddof=1)
        t_perm = float(dw_p.mean() / (sd_p / np.sqrt(len(dw_p)))) if sd_p > 1e-12 else 0.0
        sd_r = dw_pair.std(ddof=1)
        t_real = float(dw_pair.mean() / (sd_r / np.sqrt(len(dw_pair)))) if sd_r > 1e-12 else 0.0
        rows.append((
            chrom, w["start"], w["cls"],
            vals["dw0"], vals["dw1"], vals["dk0"], vals["dk1"],
            vals["dex0"], vals["dex1"], 0.5 * (vals["mean_k0"] + vals["mean_k1"]),
            t_real, t_perm,
        ))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--regions", required=True)
    ap.add_argument("--figwig-dirs", nargs=2, required=True)
    ap.add_argument("--eff-dirs", nargs=2, required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--chroms", nargs="+", required=True)
    args = ap.parse_args()

    by_chrom = {c: [] for c in args.chroms}
    with open(args.regions) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] in by_chrom:
                by_chrom[f[0]].append({"chrom": f[0], "start": int(f[1]), "end": int(f[2]), "cls": f[4]})

    jobs = [(c, by_chrom[c], args.figwig_dirs, args.eff_dirs, args.fasta, 0.15, 42) for c in args.chroms]
    rows = []
    with ProcessPoolExecutor(len(jobs)) as pool:
        for r in pool.map(run_chrom, jobs):
            rows.extend(r)

    df = pd.DataFrame(rows, columns=[
        "chrom", "start", "cls", "dw0", "dw1", "dk0", "dk1", "dex0", "dex1", "mean_k", "t_real", "t_perm"
    ])
    in_dom = (
        ((df.chrom == "chr20") & (df.start >= 59_700_000) & (df.start <= 61_300_000))
        | ((df.chrom == "chr8") & (df.start >= 141_700_000) & (df.start <= 142_300_000))
    )
    print(f"Total split-half windows: {len(df)}")
    for label, sub in [
        ("BACKGROUND (all)", df[df.cls == "background"]),
        ("ACTIVE (all)", df[df.cls == "active"]),
        ("ACTIVE (excl 20q/8q domains)", df[(df.cls == "active") & (~in_dom)]),
        ("ACTIVE (top 20% open core, excl domains)", df[(df.cls == "active") & (~in_dom) & (df.mean_k >= df[df.cls == "active"].mean_k.quantile(0.8))]),
    ]:
        print(f"\n=== {label} (n={len(sub)}) ===")
        print(f"  mean(t_real^2)={((sub.t_real)**2).mean():.3f}  vs  pair-sign-permuted mean(t_perm^2)={((sub.t_perm)**2).mean():.3f}")
        for metric, c0, c1 in [("1kb window d", "dw0", "dw1"), ("300bp core d", "dk0", "dk1"), ("core - 1kb excess d", "dex0", "dex1")]:
            rp, _ = pearsonr(sub[c0], sub[c1])
            rs, _ = spearmanr(sub[c0], sub[c1])
            # Spearman-Brown full-depth reliability = 2r / (1 + r)
            sb = 2 * rp / (1 + rp) if rp > 0 else 0.0
            print(f"  {metric:22s}: split-half Pearson={rp:+.4f}  Spearman={rs:+.4f}  (full-depth ceiling r={np.sqrt(sb):.3f})")


if __name__ == "__main__":
    main()
