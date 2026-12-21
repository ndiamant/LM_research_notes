"""Measure cell-type (c_cell) co-accessibility and read-level cell-state identifiability
in day-3.5 cardioid Fiber-seq (002_3 father & 002_1 proband) using ONLY the 28 Ci_*
control cluster peak BEDs + pooled-scale b_m across all 19 non-test autosomes
(train + val; test chromosomes chr1, chr3, chr6 strictly held out).

Outputs saved to $SCRATCH/smfnet_condition/cardioid_cellstate_eval/.
"""

from __future__ import annotations

import math
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import optimize, special, stats

from smf_net.figwig_data import MoleculeLanes

PEAKS_DIR = Path("/scratch/users/diamant/cardioid_peaks/peaks")
CONSENSUS_BED = Path("/scratch/users/diamant/smfnet_condition/cardioid/ci_consensus_500bp.bed")
FIGWIG_ROOT = Path("/scratch/users/diamant/fiberseq")
EFF_ROOT = Path("/scratch/users/diamant/fiberseq/cardioid_pooled_eff")
OUT_DIR = Path("/scratch/users/diamant/smfnet_condition/cardioid_cellstate_eval")
OUT_DIR.mkdir(parents=True, exist_ok=True)

TEST_CHROMS = {"chr1", "chr3", "chr6"}
VAL_CHROMS = ("chr8", "chr20")
TRAIN_CHROMS = (
    "chr2", "chr4", "chr5", "chr7", "chr9", "chr10", "chr11", "chr12",
    "chr13", "chr14", "chr15", "chr16", "chr17", "chr18", "chr19", "chr21", "chr22",
)
ALL_CHROMS = TRAIN_CHROMS + VAL_CHROMS
assert not (set(ALL_CHROMS) & TEST_CHROMS), "Test chromosomes must stay strictly held out!"

# Inferred broad lineage groups from 2026-12-18 note (for interpretability alongside label-free 28-cluster Jaccard)
LINEAGE_GROUPS = {
    "pluripotent": {"Ci_0", "Ci_2", "Ci_3", "Ci_4", "Ci_8", "Ci_11", "Ci_12"},
    "mesendoderm": {"Ci_13", "Ci_14", "Ci_17", "Ci_27"},
    "pre_cardiac_meso": {"Ci_1", "Ci_5", "Ci_6", "Ci_22"},
    "vCM": {"Ci_7", "Ci_24"},
    "pacemaker_CM": {"Ci_10", "Ci_29"},
    "endothelial": {"Ci_18"},
    "endoderm": {"Ci_19", "Ci_21", "Ci_26"},
    "epicardial_mesench": {"Ci_16", "Ci_20", "Ci_25"},
    "ectoderm": {"Ci_28"},
}

HALF_WIDTH = 250  # matches 500 bp consensus bins
CORE_HALF_WIDTH = 150  # +-150 bp core for sharp open-molecule calling (as in 2026-12-19 notes)
CHUNK = 1 << 18  # 262,144 bp sequential chunks
MIN_CALLS = 15
MIN_MOLS_ELEM = 20
MIN_MOLS_PAIR = 30
OPEN_LOGIT_THR = float(special.logit(0.35))


def load_ci_peak_summits(peaks_dir: Path) -> tuple[list[str], dict[str, dict[str, np.ndarray]]]:
    """Load sorted summits for each of the 28 Ci_* peak sets (skipping corrupt Ci_2 line)."""
    files = sorted(peaks_dir.glob("Ci_*_peaks_bpnet.narrowPeak"))
    cluster_names = [f.name.replace("_peaks_bpnet.narrowPeak", "") for f in files]
    assert len(cluster_names) == 28, f"Expected 28 Ci_* peak sets, got {len(cluster_names)}"
    by_chrom: dict[str, dict[str, list[int]]] = {c: {k: [] for k in cluster_names} for c in ALL_CHROMS}
    for name, path in zip(cluster_names, files):
        with open(path) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 10 or f[0] not in by_chrom:
                    continue
                try:
                    start = int(f[1])
                    off = int(f[9])
                except ValueError:
                    continue
                if off < 0:
                    off = (int(f[2]) - start) // 2
                by_chrom[f[0]][name].append(start + off)
    out: dict[str, dict[str, np.ndarray]] = {}
    for chrom in ALL_CHROMS:
        out[chrom] = {k: np.sort(np.array(v, dtype=np.int64)) for k, v in by_chrom[chrom].items()}
    return cluster_names, out


def load_consensus_with_membership(
    consensus_bed: Path,
    cluster_names: list[str],
    summits_by_chrom: dict[str, dict[str, np.ndarray]],
) -> dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]]:
    """Return per chrom: (centres[E], n_sets[E], bitmask28[E] uint32)."""
    centres_raw: dict[str, list[int]] = {c: [] for c in ALL_CHROMS}
    nsets_bed: dict[str, list[int]] = {c: [] for c in ALL_CHROMS}
    with open(consensus_bed) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] not in centres_raw:
                continue
            centres_raw[f[0]].append((int(f[1]) + int(f[2])) // 2)
            nsets_bed[f[0]].append(int(f[4]))

    res = {}
    for chrom in ALL_CHROMS:
        c = np.array(centres_raw[chrom], dtype=np.int64)
        order = np.argsort(c)
        c = c[order]
        mask = np.zeros(len(c), dtype=np.uint32)
        for k, name in enumerate(cluster_names):
            s = summits_by_chrom[chrom][name]
            if len(s) == 0:
                continue
            lo = np.searchsorted(s, c - 250, side="left")
            hi = np.searchsorted(s, c + 250, side="right")
            has = hi > lo
            mask |= has.astype(np.uint32) << np.uint32(k)
        # Popcount
        n_sets = np.zeros(len(c), dtype=np.int16)
        for k in range(28):
            n_sets += ((mask >> np.uint32(k)) & np.uint32(1)).astype(np.int16)
        res[chrom] = (c, n_sets, mask)
    return res


def fit_binomial_intercept(k: np.ndarray, n: np.ndarray, b: np.ndarray) -> float:
    tot_n = float(n.sum())
    if tot_n == 0:
        return math.nan
    p0 = np.clip((float(k.sum()) + 0.5) / (tot_n + 1.0), 1e-6, 1 - 1e-6)
    a = float(special.logit(p0) - np.average(b, weights=n))
    for _ in range(12):
        p = special.expit(a + b)
        grad = float(np.sum(k - n * p))
        hess = float(np.sum(n * p * (1.0 - p)))
        if hess < 1e-12:
            break
        step = float(np.clip(grad / hess, -2.0, 2.0))
        a += step
        if abs(step) < 1e-6:
            break
    return a


def fit_two_component_pi(k: np.ndarray, n: np.ndarray, b: np.ndarray, a_closed: float, a_open: float = 0.0) -> float:
    p_cl = np.clip(special.expit(a_closed + b), 1e-6, 1 - 1e-6)
    p_op = np.clip(special.expit(a_open + b), 1e-6, 1 - 1e-6)
    ll_cl = k * np.log(p_cl) + (n - k) * np.log(1.0 - p_cl)
    ll_op = k * np.log(p_op) + (n - k) * np.log(1.0 - p_op)
    mx = np.maximum(ll_cl, ll_op)
    l_cl = np.exp(ll_cl - mx)
    l_op = np.exp(ll_op - mx)
    pi = 0.15
    for _ in range(25):
        num = pi * l_op
        r = num / np.maximum(num + (1.0 - pi) * l_cl, 1e-300)
        pi_new = float(r.mean())
        if abs(pi_new - pi) < 1e-5:
            return pi_new
        pi = pi_new
    return pi


def partial_corr_cubic_b(x: np.ndarray, y: np.ndarray, b: np.ndarray) -> float:
    n = len(x)
    X = np.column_stack([np.ones(n), b, b * b, b * b * b])
    rx = x - X @ np.linalg.lstsq(X, x, rcond=None)[0]
    ry = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
    if rx.std() < 1e-12 or ry.std() < 1e-12:
        return math.nan
    return float(np.corrcoef(rx, ry)[0, 1])


def process_chromosome(args: tuple) -> dict:
    """Single-pass chunked extraction per chromosome for both 002_3 and 002_1."""
    chrom, centres, n_sets, bitmask = args
    t0 = time.time()
    n_elems = len(centres)

    # Identify which elements participate in pairs (lineage-specific 1..8, or constitutive >=20)
    is_lin = (n_sets >= 1) & (n_sets <= 8)
    is_const = n_sets >= 20

    # Pre-build candidate pairs within 1-12 kb (both lineage-specific, OR both constitutive)
    pair_i_list, pair_j_list, pair_type_list = [], [], []
    # 1) Both lineage-specific (1 <= n_sets <= 8)
    lin_idx = np.flatnonzero(is_lin)
    lin_c = centres[lin_idx]
    for pos_a in range(len(lin_idx)):
        ca = lin_c[pos_a]
        lo = np.searchsorted(lin_c, ca + 1000, side="left")
        hi = np.searchsorted(lin_c, ca + 12000, side="right")
        for pos_b in range(max(lo, pos_a + 1), hi):
            pair_i_list.append(int(lin_idx[pos_a]))
            pair_j_list.append(int(lin_idx[pos_b]))
            pair_type_list.append(0)  # lineage-lineage

    # 2) Both constitutive (n_sets >= 20), capped/subsampled if huge (actually ~15-20% of elements)
    con_idx = np.flatnonzero(is_const)
    con_c = centres[con_idx]
    for pos_a in range(len(con_idx)):
        ca = con_c[pos_a]
        lo = np.searchsorted(con_c, ca + 1000, side="left")
        hi = np.searchsorted(con_c, ca + 12000, side="right")
        for pos_b in range(max(lo, pos_a + 1), hi):
            pair_i_list.append(int(con_idx[pos_a]))
            pair_j_list.append(int(con_idx[pos_b]))
            pair_type_list.append(1)  # constitutive-constitutive

    # 3) Mixed: one lineage-specific (1..8) + one constitutive (>=20) as another control!
    for pos_a in range(len(lin_idx)):
        ca = lin_c[pos_a]
        lo = np.searchsorted(con_c, ca + 1000, side="left")
        hi = np.searchsorted(con_c, ca + 12000, side="right")
        for pos_b in range(lo, hi):
            pair_i_list.append(int(lin_idx[pos_a]))
            pair_j_list.append(int(con_idx[pos_b]))
            pair_type_list.append(2)  # lineage-constitutive

    # Only keep elements needed for element summary (subsample or all!) + pair evaluation
    # Actually we compute element summary for ALL consensus elements on the chrom!
    pair_elems_set = set(pair_i_list) | set(pair_j_list)

    elem_records = []
    pair_records = []
    read_audit = {}
    val_read_obs = []  # for val chroms (chr8, chr20), save molecule-level obs for leave-one-out test

    for sample in ("002_3", "002_1"):
        lanes = MoleculeLanes(FIGWIG_ROOT / sample / "figwig" / f"{chrom}.fw")
        lanes.attach_efficiency(EFF_ROOT / sample)
        L = lanes.chrom_length
        n_lanes = int(lanes.lane.max()) + 1
        eff = lanes.efficiency.astype(np.float64)
        bg_rate = lanes.background_rate.astype(np.float64)

        # Estimate global a_closed on this chrom/sample
        ok_bg = (~np.isnan(eff)) & (bg_rate > 1e-4) & (bg_rate < 0.99)
        a_closed = float(np.median(special.logit(bg_rate[ok_bg]) - eff[ok_bg]))

        # Store per-element molecule observations ONLY for elements participating in pairs (memory-light!)
        # dict elem_idx -> (mols, y_core, open_bm)
        elem_mol_data: dict[int, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}

        # Per-element summary arrays
        e_nmols = np.zeros(n_elems, dtype=np.int32)
        e_mean = np.full(n_elems, np.nan, dtype=np.float32)
        e_pb0 = np.full(n_elems, np.nan, dtype=np.float32)
        e_open35 = np.full(n_elems, np.nan, dtype=np.float32)
        e_pi50 = np.full(n_elems, np.nan, dtype=np.float32)

        # Read-level audit counters (only for molecules >= 8 kb with valid b_m)
        mol_len = lanes.end - lanes.start
        valid_long = (mol_len >= 8000) & (~np.isnan(eff))
        n_long_mols = int(valid_long.sum())
        # Count how many lineage-specific (1..8 and 2..8) peaks each molecule covers & has open
        cov_lin18 = np.zeros(len(lanes), dtype=np.int16)
        open_lin18 = np.zeros(len(lanes), dtype=np.int16)
        cov_lin28 = np.zeros(len(lanes), dtype=np.int16)
        open_lin28 = np.zeros(len(lanes), dtype=np.int16)
        cov_con20 = np.zeros(len(lanes), dtype=np.int16)
        open_con20 = np.zeros(len(lanes), dtype=np.int16)

        verified_fast = False

        # Sequential chunk pass over chromosome
        e_ptr = 0
        for c0 in range(0, L, CHUNK):
            c1 = min(c0 + CHUNK, L)
            # Advance to first element whose centre >= c0
            while e_ptr < n_elems and centres[e_ptr] < c0:
                e_ptr += 1
            e_end = e_ptr
            while e_end < n_elems and centres[e_end] < c1:
                e_end += 1
            if e_end == e_ptr:
                continue

            # Pad chunk read by CORE_HALF_WIDTH on both sides so edge elements fit cleanly
            r0 = max(c0 - CORE_HALF_WIDTH, 0)
            r1 = min(c1 + CORE_HALF_WIDTH, L)
            w = r1 - r0
            v = lanes.reader.read(chrom, [r0], w, tracks=list(range(n_lanes)), n_jobs=1)[0]  # [n_lanes, w]

            for ei in range(e_ptr, e_end):
                c = int(centres[ei])
                lo = c - CORE_HALF_WIDTH
                hi = c + CORE_HALF_WIDTH
                if lo < r0 or hi > r1:
                    continue
                # Spanning molecules covering [lo, hi)
                mlo = np.searchsorted(lanes.start, lo - lanes.max_length)
                mhi = np.searchsorted(lanes.start, lo, side="right")
                if mhi <= mlo:
                    continue
                cand = np.arange(mlo, mhi)
                spans = lanes.end[cand] >= hi
                mols = cand[spans]
                if len(mols) == 0:
                    continue
                b = eff[mols]
                ok_b = ~np.isnan(b)
                mols = mols[ok_b]
                b = b[ok_b]
                if len(mols) < MIN_MOLS_ELEM:
                    continue

                ve = v[:, lo - r0 : hi - r0]
                acc_lane = (ve == 1).sum(axis=1)
                cal_lane = acc_lane + (ve == 2).sum(axis=1)
                ml = lanes.lane[mols]
                acc = acc_lane[ml].astype(np.float64)
                cal = cal_lane[ml].astype(np.float64)

                # One-time verification that fast lane lookup matches MoleculeLanes.calls exactly
                if not verified_fast and len(mols) >= 25:
                    ref_calls = lanes.calls(mols[:10], lo, 2 * CORE_HALF_WIDTH).numpy()
                    ref_acc = (ref_calls == 0).sum(axis=1)
                    ref_cal = (ref_calls != -1).sum(axis=1)
                    assert np.array_equal(ref_acc, acc[:10]), "Fast lane acc mismatch!"
                    assert np.array_equal(ref_cal, cal[:10]), "Fast lane cal mismatch!"
                    verified_fast = True

                ok_c = cal >= MIN_CALLS
                if ok_c.sum() < MIN_MOLS_ELEM:
                    continue
                mols = mols[ok_c]
                b = b[ok_c]
                acc = acc[ok_c]
                cal = cal[ok_c]
                y = acc / cal
                thr = special.expit(OPEN_LOGIT_THR + b)
                is_open = y > thr

                e_nmols[ei] = len(y)
                e_mean[ei] = float(y.mean())
                a_hat = fit_binomial_intercept(acc, cal, b)
                e_pb0[ei] = float(special.expit(a_hat))
                e_open35[ei] = float(is_open.mean())
                # Compute 2-component pi on val chroms + a 25% stride on train (or all? it's tiny, <1ms, do all!)
                e_pi50[ei] = float(fit_two_component_pi(acc, cal, b, a_closed, 0.0))

                ns = int(n_sets[ei])
                if 1 <= ns <= 8:
                    cov_lin18[mols] += 1
                    open_lin18[mols[is_open]] += 1
                    if ns >= 2:
                        cov_lin28[mols] += 1
                        open_lin28[mols[is_open]] += 1
                elif ns >= 20:
                    cov_con20[mols] += 1
                    open_con20[mols[is_open]] += 1

                if ei in pair_elems_set:
                    elem_mol_data[ei] = (mols.astype(np.int32), y.astype(np.float32), is_open)

        # Save element stats for this sample & chrom
        elem_records.append(
            pd.DataFrame(
                {
                    "chrom": chrom,
                    "sample": sample,
                    "elem_idx": np.arange(n_elems, dtype=np.int32),
                    "centre": centres,
                    "n_sets": n_sets,
                    "bitmask": bitmask,
                    "n_mols": e_nmols,
                    "fs_mean": e_mean,
                    "p_b0": e_pb0,
                    "open_bm_35": e_open35,
                    "pi_mix_50": e_pi50,
                }
            )
        )

        # Read-level coverage audit summary for molecules >= 8 kb
        if n_long_mols > 0:
            vl = valid_long
            read_audit[sample] = {
                "chrom": chrom,
                "n_long_mols": n_long_mols,
                "cov_lin18_ge1": int((cov_lin18[vl] >= 1).sum()),
                "cov_lin18_ge2": int((cov_lin18[vl] >= 2).sum()),
                "open_lin18_ge1": int((open_lin18[vl] >= 1).sum()),
                "open_lin18_ge2": int((open_lin18[vl] >= 2).sum()),
                "cov_lin28_ge1": int((cov_lin28[vl] >= 1).sum()),
                "cov_lin28_ge2": int((cov_lin28[vl] >= 2).sum()),
                "open_lin28_ge1": int((open_lin28[vl] >= 1).sum()),
                "open_lin28_ge2": int((open_lin28[vl] >= 2).sum()),
                "cov_con20_ge1": int((cov_con20[vl] >= 1).sum()),
                "open_con20_ge1": int((open_con20[vl] >= 1).sum()),
            }

        # Evaluate all candidate pairs on this chromosome & sample
        rng = np.random.default_rng(hash((chrom, sample)) & 0xFFFFFFFF)
        for ei, ej, ptype in zip(pair_i_list, pair_j_list, pair_type_list):
            if ei not in elem_mol_data or ej not in elem_mol_data:
                continue
            mi, yi, oi = elem_mol_data[ei]
            mj, yj, oj = elem_mol_data[ej]
            # Fast sorted intersection (both mi and mj are strictly increasing molecule indices!)
            common, idx_i, idx_j = np.intersect1d(mi, mj, assume_unique=True, return_indices=True)
            n_shared = len(common)
            if n_shared < MIN_MOLS_PAIR:
                continue
            xi = yi[idx_i].astype(np.float64)
            xj = yj[idx_j].astype(np.float64)
            bi = eff[common]
            oi_s = oi[idx_i]
            oj_s = oj[idx_j]

            r_raw = float(np.corrcoef(xi, xj)[0, 1]) if xi.std() > 0 and xj.std() > 0 else math.nan
            r_b3 = partial_corr_cubic_b(xi, xj, bi)
            r_open_b3 = partial_corr_cubic_b(oi_s.astype(np.float64), oj_s.astype(np.float64), bi)

            # Split-half of r_b3
            perm = rng.permutation(n_shared)
            h1, h2 = perm[: n_shared // 2], perm[n_shared // 2 :]
            r1_b3 = partial_corr_cubic_b(xi[h1], xj[h1], bi[h1])
            r2_b3 = partial_corr_cubic_b(xi[h2], xj[h2], bi[h2])

            n11 = int((oi_s & oj_s).sum())
            n10 = int((oi_s & (~oj_s)).sum())
            n01 = int(((~oi_s) & oj_s).sum())
            n00 = int(((~oi_s) & (~oj_s)).sum())

            mi_mask = int(bitmask[ei])
            mj_mask = int(bitmask[ej])
            inter_bits = (mi_mask & mj_mask).bit_count()
            union_bits = (mi_mask | mj_mask).bit_count()
            jacc = inter_bits / union_bits if union_bits > 0 else 0.0

            pair_records.append(
                {
                    "chrom": chrom,
                    "sample": sample,
                    "is_val": chrom in VAL_CHROMS,
                    "ptype": ptype,
                    "p": int(centres[ei]),
                    "q": int(centres[ej]),
                    "distance": int(centres[ej] - centres[ei]),
                    "n_sets_p": int(n_sets[ei]),
                    "n_sets_q": int(n_sets[ej]),
                    "mask_p": mi_mask,
                    "mask_q": mj_mask,
                    "n_shared_clusters": inter_bits,
                    "jaccard": jacc,
                    "n_mols": n_shared,
                    "p_b0_p": float(e_pb0[ei]),
                    "p_b0_q": float(e_pb0[ej]),
                    "pi_p": float(e_pi50[ei]),
                    "pi_q": float(e_pi50[ej]),
                    "r_raw": r_raw,
                    "r_b3": r_b3,
                    "r_open_b3": r_open_b3,
                    "r1_b3": r1_b3,
                    "r2_b3": r2_b3,
                    "n11": n11,
                    "n10": n10,
                    "n01": n01,
                    "n00": n00,
                }
            )

            # For validation chromosomes, also save individual molecule-pair binary outcomes for lineage-lineage >=2kb pairs
            if chrom in VAL_CHROMS and ptype == 0 and (centres[ej] - centres[ei]) >= 2000:
                val_read_obs.append(
                    (
                        sample,
                        int(mi_mask),
                        int(mj_mask),
                        float(e_open35[ei]),
                        float(e_open35[ej]),
                        n11,
                        n10,
                        n01,
                        n00,
                    )
                )

    dt = time.time() - t0
    print(f"  Finished {chrom}: {n_elems:,} elems, {len(pair_records):,} sample-pairs in {dt:.1f}s", flush=True)
    return {
        "chrom": chrom,
        "elems": pd.concat(elem_records, ignore_index=True),
        "pairs": pd.DataFrame(pair_records),
        "read_audit": read_audit,
        "val_read_obs": val_read_obs,
    }


def main() -> None:
    t_start = time.time()
    print(f"Running on {len(ALL_CHROMS)} non-test autosomes (holding out {sorted(TEST_CHROMS)})...")
    cluster_names, summits_by_chrom = load_ci_peak_summits(PEAKS_DIR)
    consensus = load_consensus_with_membership(CONSENSUS_BED, cluster_names, summits_by_chrom)
    total_el = sum(len(v[0]) for v in consensus.values())
    print(f"Loaded {total_el:,} consensus elements across 28 Ci_* clusters on 19 autosomes.")

    elems_pkl = OUT_DIR / "elements_19autosomes.pkl"
    pairs_pkl = OUT_DIR / "pairs_19autosomes.pkl"
    audit_tsv = OUT_DIR / "read_audit_19autosomes.tsv"

    if elems_pkl.exists() and pairs_pkl.exists() and audit_tsv.exists():
        print("Loading cached 19-autosome tables...")
        elems_all = pd.read_pickle(elems_pkl)
        pairs_all = pd.read_pickle(pairs_pkl)
        audit_df = pd.read_csv(audit_tsv, sep="\t")
    else:
        tasks = [(chrom, *consensus[chrom]) for chrom in ALL_CHROMS]
        results = []
        with ProcessPoolExecutor(max_workers=6) as pool:
            for res in pool.map(process_chromosome, tasks):
                results.append(res)

        elems_all = pd.concat([r["elems"] for r in results], ignore_index=True)
        pairs_all = pd.concat([r["pairs"] for r in results], ignore_index=True)
        audit_rows = []
        for r in results:
            for sample, d in r["read_audit"].items():
                audit_rows.append({"sample": sample, **d})
        audit_df = pd.DataFrame(audit_rows)

        elems_all.to_pickle(elems_pkl)
        pairs_all.to_pickle(pairs_pkl)
        audit_df.to_csv(audit_tsv, sep="\t", index=False)
        print(f"\nTotal extraction time: {time.time() - t_start:.1f}s")
        print(f"Saved {len(elems_all):,} element-sample rows and {len(pairs_all):,} pair-sample rows to {OUT_DIR}")

    # =========================================================================
    # MEASUREMENT 3: Day-3.5 cell-state composition (NNLS over 28 Ci_* clusters)
    # =========================================================================
    print("\n================ MEASUREMENT 3: DAY-3.5 LINEAGE COMPOSITION (NNLS ON pi_mix_50) ================")
    cluster_to_lineage = {}
    for lin, s in LINEAGE_GROUPS.items():
        for k in s:
            cluster_to_lineage[k] = lin

    nnls_weights = {}
    for sample in ("002_3", "002_1"):
        sub_e = elems_all[(elems_all["sample"] == sample) & elems_all["pi_mix_50"].notna()].copy()
        is_val = sub_e["chrom"].isin(VAL_CHROMS).to_numpy()
        bm = sub_e["bitmask"].to_numpy(dtype=np.uint32)
        X = np.column_stack([((bm >> np.uint32(k)) & np.uint32(1)).astype(np.float64) for k in range(28)])
        # Add intercept column for baseline non-peak open rate
        X_int = np.column_stack([np.ones(len(sub_e)), X])
        y_pi = sub_e["pi_mix_50"].to_numpy(dtype=np.float64)
        w_trn, _ = optimize.nnls(X_int[~is_val], y_pi[~is_val])
        pred_val = X_int[is_val] @ w_trn
        r2_val = 1.0 - np.var(y_pi[is_val] - pred_val) / np.var(y_pi[is_val])
        sp_val = stats.spearmanr(y_pi[is_val], pred_val).statistic
        w_cl = w_trn[1:]
        w_norm = w_cl / max(w_cl.sum(), 1e-12)
        nnls_weights[sample] = w_cl
        print(f"\nSample {sample}: intercept={w_trn[0]:.4f}, sum(w_clusters)={w_cl.sum():.4f}, Val (chr8+20) R^2={r2_val:.4f}, Spearman={sp_val:.4f}")
        top_idx = np.argsort(w_cl)[::-1]
        print("  Top 12 Ci_* clusters by NNLS weight (normalized share):")
        for k in top_idx[:12]:
            cname = cluster_names[k]
            print(f"    {cname:<6s} ({cluster_to_lineage.get(cname, 'other'):<18s}): w={w_cl[k]:.4f} ({100*w_norm[k]:5.1f}%)")
        # Sum by inferred lineage group
        lin_shares = {}
        for k, cname in enumerate(cluster_names):
            lg = cluster_to_lineage.get(cname, "other")
            lin_shares[lg] = lin_shares.get(lg, 0.0) + float(w_norm[k])
        print("  Aggregated inferred lineage shares:")
        for lg, sh in sorted(lin_shares.items(), key=lambda kv: -kv[1]):
            print(f"    {lg:<20s}: {100*sh:5.1f}%")

    # =========================================================================
    # MEASUREMENT 1: Same-cluster vs Opposite-cluster CRE-pair co-accessibility
    # =========================================================================
    print("\n================ MEASUREMENT 1: SAME-CLUSTER vs OPPOSITE-CLUSTER CO-ACCESSIBILITY ================")
    for sample in ("002_3", "002_1"):
        ps = pairs_all[(pairs_all["sample"] == sample) & pairs_all["r_b3"].notna()].copy()
        print(f"\n--- Sample {sample} (total pairs 1-12 kb: {len(ps):,}) ---")
        # Restrict to 2-10 kb first (clean long-range band)
        p210 = ps[(ps["distance"] >= 2000) & (ps["distance"] <= 10000)].copy()

        def summarize_subset(df_sub: pd.DataFrame, label: str) -> None:
            if len(df_sub) < 10:
                return
            r = df_sub["r_b3"].to_numpy()
            ro = df_sub["r_open_b3"].to_numpy()
            se = float(np.nanstd(r) / math.sqrt(len(r)))
            sh = float(stats.spearmanr(df_sub["r1_b3"], df_sub["r2_b3"], nan_policy="omit").statistic)
            n11 = df_sub["n11"].sum()
            n10 = df_sub["n10"].sum()
            n01 = df_sub["n01"].sum()
            n00 = df_sub["n00"].sum()
            # Pooled conditional open probability lift: P(q open | p open) / P(q open)
            p_q_given_p1 = n11 / max(n11 + n10, 1)
            p_q_given_p0 = n01 / max(n01 + n00, 1)
            p_q_all = (n11 + n01) / max(n11 + n10 + n01 + n00, 1)
            lift = p_q_given_p1 / max(p_q_all, 1e-9)
            or_val = (n11 * n00) / max(n10 * n01, 1)
            print(
                f"  {label:<32s} n={len(df_sub):6d} | mean r_b3={np.nanmean(r):+.4f}±{1.96*se:.4f} | "
                f"r_open={np.nanmean(ro):+.4f} | SH={sh:+.3f} | P(q|p)={p_q_given_p1:.3f} vs {p_q_given_p0:.3f} "
                f"(lift={lift:.2f}x, OR={or_val:.2f}) | med pi={0.5*(df_sub['pi_p']+df_sub['pi_q']).median():.3f}"
            )

        ll = p210[p210["ptype"] == 0]  # both lineage-specific (1..8)
        cc = p210[p210["ptype"] == 1]  # both constitutive (>=20)
        lc = p210[p210["ptype"] == 2]  # one lineage + one constitutive
        summarize_subset(ll[ll["jaccard"] == 0], "Lin-Lin: Jaccard = 0 (disjoint)")
        summarize_subset(ll[(ll["jaccard"] > 0) & (ll["jaccard"] < 0.35)], "Lin-Lin: 0 < Jaccard < 0.35")
        summarize_subset(ll[(ll["jaccard"] >= 0.35) & (ll["jaccard"] < 0.70)], "Lin-Lin: 0.35 <= Jaccard < 0.70")
        summarize_subset(ll[ll["jaccard"] >= 0.70], "Lin-Lin: Jaccard >= 0.70 (same)")
        summarize_subset(ll[ll["jaccard"] == 1.0], "Lin-Lin: Jaccard = 1.0 (exact)")
        summarize_subset(lc, "Lin-Const (1..8 vs >=20)")
        summarize_subset(cc, "Const-Const (>=20 vs >=20)")

        # Strictly matched test on Lin-Lin (2-10 kb): regress r_b3 on jaccard + distance + openness controls!
        ll_ok = ll.dropna(subset=["r_b3", "p_b0_p", "p_b0_q", "pi_p", "pi_q"]).copy()
        X_ctrl = np.column_stack([
            np.ones(len(ll_ok)),
            np.log(ll_ok["distance"]),
            ll_ok["p_b0_p"], ll_ok["p_b0_q"], ll_ok["p_b0_p"] * ll_ok["p_b0_q"],
            ll_ok["pi_p"], ll_ok["pi_q"], ll_ok["pi_p"] * ll_ok["pi_q"],
            ll_ok["n_sets_p"], ll_ok["n_sets_q"],
        ])
        y_r = ll_ok["r_b3"].to_numpy()
        j_v = ll_ok["jaccard"].to_numpy()
        y_res = y_r - X_ctrl @ np.linalg.lstsq(X_ctrl, y_r, rcond=None)[0]
        j_res = j_v - X_ctrl @ np.linalg.lstsq(X_ctrl, j_v, rcond=None)[0]
        slope_j = float(np.dot(j_res, y_res) / np.dot(j_res, j_res))
        pr_j, p_j = stats.pearsonr(j_res, y_res)
        print(
            f"  --> Matched OLS on Lin-Lin (2-10 kb, controlling dist + p_b0 + pi + n_sets): "
            f"delta r_b3 per +1.0 Jaccard = {slope_j:+.4f} (partial r={pr_j:+.4f}, p={p_j:.2e})"
        )

        # Same check restricted to ACTIVE day-3.5 lineage peaks (both pi >= 0.08, i.e., actually open in >=8% of day-3.5 cells!)
        ll_act = ll_ok[(ll_ok["pi_p"] >= 0.08) & (ll_ok["pi_q"] >= 0.08)]
        print(f"  --> Active day-3.5 Lin-Lin subset (both pi >= 0.08, n={len(ll_act):,}):")
        summarize_subset(ll_act[ll_act["jaccard"] == 0], "  Active Lin-Lin: Jaccard = 0")
        summarize_subset(ll_act[(ll_act["jaccard"] > 0) & (ll_act["jaccard"] < 0.5)], "  Active Lin-Lin: 0 < J < 0.5")
        summarize_subset(ll_act[ll_act["jaccard"] >= 0.5], "  Active Lin-Lin: J >= 0.5")
        summarize_subset(ll_act[ll_act["jaccard"] == 1.0], "  Active Lin-Lin: J = 1.0")

        # Distance bands (1-2 kb, 2-5 kb, 5-10 kb, 10-12 kb): does (r_same - r_diff) stay FLAT with distance?
        print(f"  --> Distance decay of Same (J>=0.5) vs Disjoint (J=0) Lin-Lin pairs (both pi >= 0.05):")
        ll_p5 = ps[(ps["ptype"] == 0) & (ps["pi_p"] >= 0.05) & (ps["pi_q"] >= 0.05)]
        for d0, d1 in [(1000, 2000), (2000, 5000), (5000, 10000), (10000, 12000)]:
            g = ll_p5[(ll_p5["distance"] >= d0) & (ll_p5["distance"] < d1)]
            g_same = g[g["jaccard"] >= 0.5]["r_b3"]
            g_diff = g[g["jaccard"] == 0]["r_b3"]
            g_con = ps[(ps["ptype"] == 1) & (ps["distance"] >= d0) & (ps["distance"] < d1)]["r_b3"]
            if len(g_same) >= 20 and len(g_diff) >= 20:
                diff = g_same.mean() - g_diff.mean()
                se_d = math.sqrt(g_same.var() / len(g_same) + g_diff.var() / len(g_diff))
                t_stat, p_val = stats.ttest_ind(g_same, g_diff, equal_var=False)
                print(
                    f"    {d0//1000:2d}-{d1//1000:2d} kb: Same={g_same.mean():+.4f} (n={len(g_same):4d}), "
                    f"Disjoint={g_diff.mean():+.4f} (n={len(g_diff):4d}), "
                    f"Gap={diff:+.4f}±{1.96*se_d:.4f} (p={p_val:.2e}) | Const-Const={g_con.mean():+.4f}"
                )

    # =========================================================================
    # MEASUREMENT 2: Read-level lineage-CRE coverage & leave-one-CRE-out prediction
    # =========================================================================
    print("\n================ MEASUREMENT 2: READ-LEVEL IDENTIFIABILITY & LEAVE-ONE-OUT PREDICTION ================")
    for sample in ("002_3", "002_1"):
        a = audit_df[audit_df["sample"] == sample].sum(numeric_only=True)
        n_m = a["n_long_mols"]
        print(f"\nSample {sample} (>=8 kb molecules across 19 autosomes, N = {int(n_m):,}):")
        print(f"  Overlaps >=1 / >=2 lineage peaks (n_sets 1..8) : {100*a['cov_lin18_ge1']/n_m:5.1f}% / {100*a['cov_lin18_ge2']/n_m:5.1f}%")
        print(f"  Has >=1 / >=2 OPEN lineage peaks (n_sets 1..8) : {100*a['open_lin18_ge1']/n_m:5.2f}% / {100*a['open_lin18_ge2']/n_m:5.2f}%")
        print(f"  Overlaps >=1 / >=2 lineage peaks (n_sets 2..8) : {100*a['cov_lin28_ge1']/n_m:5.1f}% / {100*a['cov_lin28_ge2']/n_m:5.1f}%")
        print(f"  Has >=1 / >=2 OPEN lineage peaks (n_sets 2..8) : {100*a['open_lin28_ge1']/n_m:5.2f}% / {100*a['open_lin28_ge2']/n_m:5.2f}%")
        print(f"  Overlaps >=1 / has >=1 OPEN constitutive (>=20): {100*a['cov_con20_ge1']/n_m:5.1f}% / {100*a['open_con20_ge1']/n_m:5.2f}%")

    # Leave-one-CRE-out cell-state prediction on VAL chromosomes (chr8 + chr20) using TRAIN NNLS cluster weights!
    print("\nLeave-one-CRE-out cell-state prediction on VAL chroms (chr8 + chr20, Lin-Lin pairs 2-10 kb):")
    for sample in ("002_3", "002_1"):
        w = nnls_weights[sample]
        w_prior = np.maximum(w, 1e-4)
        w_prior = w_prior / w_prior.sum()
        # Probability element with bitmask m is open in cluster k:
        # Approximate P(open | peak in k) = p_in (e.g. 0.45), P(open | not peak in k) = p_out (0.015)
        p_in, p_out = 0.45, 0.015

        val_ll = pairs_all[
            (pairs_all["sample"] == sample)
            & (pairs_all["is_val"])
            & (pairs_all["ptype"] == 0)
            & (pairs_all["distance"] >= 2000)
            & (pairs_all["distance"] <= 10000)
        ].copy()

        # For each pair (p -> q) and (q -> p), compute predicted P(q open | p open) and P(q open | p closed)
        # under the 28-cluster mixture model vs marginal P(q open)
        ll_base_tot, ll_model_tot, n_obs_tot = 0.0, 0.0, 0
        # Also track binned lift by model-predicted ratio P(q|p=1)/P(q|p=0)
        pred_ratios, obs_p1, obs_p0, weights_n1 = [], [], [], []

        for row in val_ll.itertuples(index=False):
            mp = np.array([(row.mask_p >> k) & 1 for k in range(28)], dtype=np.float64)
            mq = np.array([(row.mask_q >> k) & 1 for k in range(28)], dtype=np.float64)
            lik_p1 = np.where(mp > 0, p_in, p_out)
            lik_p0 = 1.0 - lik_p1
            lik_q1 = np.where(mq > 0, p_in, p_out)

            # Posterior over clusters given p=1 or p=0
            post_p1 = w_prior * lik_p1
            post_p1 /= post_p1.sum()
            post_p0 = w_prior * lik_p0
            post_p0 /= post_p0.sum()

            # Model-predicted relative odds / lift for q being open given p=1 vs p=0
            pq_model_1 = float(np.dot(post_p1, lik_q1))
            pq_model_0 = float(np.dot(post_p0, lik_q1))
            pq_model_marg = float(np.dot(w_prior, lik_q1))

            # Calibrate marginal to element's observed open rate (so baseline has ZERO marginal bias)
            n_tot = row.n11 + row.n10 + row.n01 + row.n00
            q_marg = np.clip((row.n11 + row.n01) / max(n_tot, 1), 1e-4, 1 - 1e-4)
            # Apply cluster-model odds shift relative to model marginal
            def shift_prob(base_p: float, p_cond: float, p_marg: float) -> float:
                lo_b = special.logit(base_p)
                lo_shift = special.logit(np.clip(p_cond, 1e-5, 1 - 1e-5)) - special.logit(np.clip(p_marg, 1e-5, 1 - 1e-5))
                return float(special.expit(np.clip(lo_b + lo_shift, -12, 12)))

            q_hat_1 = shift_prob(q_marg, pq_model_1, pq_model_marg)
            q_hat_0 = shift_prob(q_marg, pq_model_0, pq_model_marg)

            ll_base_tot += (row.n11 + row.n01) * math.log(q_marg) + (row.n10 + row.n00) * math.log(1 - q_marg)
            ll_model_tot += (
                row.n11 * math.log(q_hat_1)
                + row.n10 * math.log(1 - q_hat_1)
                + row.n01 * math.log(q_hat_0)
                + row.n00 * math.log(1 - q_hat_0)
            )
            n_obs_tot += n_tot

            if (row.n11 + row.n10) > 0 and (row.n01 + row.n00) > 0:
                pred_ratios.append(pq_model_1 / max(pq_model_0, 1e-6))
                obs_p1.append(row.n11 / (row.n11 + row.n10))
                obs_p0.append(row.n01 / (row.n01 + row.n00))
                weights_n1.append(row.n11 + row.n10)

        delta_mnats = 1000.0 * (ll_model_tot - ll_base_tot) / max(n_obs_tot, 1)
        pr_arr = np.array(pred_ratios)
        o1_arr = np.array(obs_p1)
        o0_arr = np.array(obs_p0)
        w1_arr = np.array(weights_n1)
        # Compare observed lift when model predicts SAME lineage (ratio > 2) vs OPPOSITE lineage (ratio < 0.8)
        hi_m = pr_arr > 2.0
        lo_m = pr_arr < 0.8
        print(f"  Sample {sample}: {len(val_ll):,} val pairs ({n_obs_tot:,} mol-pairs), delta LL = {delta_mnats:+.3f} mnats/mol")
        if hi_m.sum() > 10 and lo_m.sum() > 10:
            p1_hi = np.average(o1_arr[hi_m], weights=w1_arr[hi_m])
            p0_hi = np.average(o0_arr[hi_m], weights=w1_arr[hi_m])
            p1_lo = np.average(o1_arr[lo_m], weights=w1_arr[lo_m])
            p0_lo = np.average(o0_arr[lo_m], weights=w1_arr[lo_m])
            print(f"    Model predicts SAME state (ratio>2.0, n={hi_m.sum():4d}): P(q|p=1)={p1_hi:.3f} vs P(q|p=0)={p0_hi:.3f} ({p1_hi/max(p0_hi,1e-6):.2f}x)")
            print(f"    Model predicts DIFF state (ratio<0.8, n={lo_m.sum():4d}): P(q|p=1)={p1_lo:.3f} vs P(q|p=0)={p0_lo:.3f} ({p1_lo/max(p0_lo,1e-6):.2f}x)")

    # =========================================================================
    # SUMMARY FIGURE (2x2) saved to $SCRATCH/smfnet_condition/cardioid_cellstate_eval/
    # =========================================================================
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 9.6), dpi=150)
    fig.suptitle(
        "Cardioid Day-3.5 Fiber-seq: Cell-Type ($c_{cell}$) Co-Accessibility via 28 $Ci_*$ Cluster BEDs (19 Autosomes)",
        fontsize=12.2,
        fontweight="bold",
        y=0.985,
    )

    # Panel A: Mean cubic-b_m r across Jaccard bins (2-10 kb) for 002_3 and 002_1
    ax = axes[0, 0]
    bins_labels = ["Disjoint\n(J=0)", "Low\n(0<J<.35)", "Mid\n(.35≤J<.7)", "High\n(J≥.7)", "Exact\n(J=1)", "Const.\n(≥20)"]
    x_pos = np.arange(len(bins_labels))
    width = 0.36
    for s_idx, (sample, col) in enumerate([("002_3", "#1f77b4"), ("002_1", "#d62728")]):
        p210 = pairs_all[
            (pairs_all["sample"] == sample)
            & (pairs_all["distance"] >= 2000)
            & (pairs_all["distance"] <= 10000)
            & pairs_all["r_b3"].notna()
        ]
        ll = p210[p210["ptype"] == 0]
        cc = p210[p210["ptype"] == 1]
        groups = [
            ll[ll["jaccard"] == 0]["r_b3"],
            ll[(ll["jaccard"] > 0) & (ll["jaccard"] < 0.35)]["r_b3"],
            ll[(ll["jaccard"] >= 0.35) & (ll["jaccard"] < 0.70)]["r_b3"],
            ll[ll["jaccard"] >= 0.70]["r_b3"],
            ll[ll["jaccard"] == 1.0]["r_b3"],
            cc["r_b3"],
        ]
        means = [g.mean() for g in groups]
        cis = [1.96 * g.std() / math.sqrt(max(len(g), 1)) for g in groups]
        ax.bar(x_pos + (s_idx - 0.5) * width, means, width=width, yerr=cis, capsize=3, color=col, alpha=0.82, label=sample)
    ax.axhline(0, color="k", lw=0.8)
    ax.set_xticks(x_pos)
    ax.set_xticklabels(bins_labels, fontsize=8.5)
    ax.set_ylabel("Mean Fiber-seq pair $r$ (cubic $b_m$ removed)")
    ax.set_title("A. Co-accessibility (2–10 kb) by cluster overlap")
    ax.legend(fontsize=8.5)
    ax.grid(alpha=0.25, axis="y")

    # Panel B: Distance decay of Same (J>=0.5) vs Disjoint (J=0) vs Constitutive (active pi>=0.05)
    ax = axes[0, 1]
    bands = [(1000, 2000, 1.5), (2000, 5000, 3.5), (5000, 10000, 7.5), (10000, 12000, 11.0)]
    p_0023 = pairs_all[(pairs_all["sample"] == "002_3") & pairs_all["r_b3"].notna()]
    ll_p5 = p_0023[(p_0023["ptype"] == 0) & (p_0023["pi_p"] >= 0.05) & (p_0023["pi_q"] >= 0.05)]
    con_p = p_0023[p_0023["ptype"] == 1]
    for lbl, sub_df, fmt, col in [
        ("Same-lineage (J ≥ 0.5, π ≥ 0.05)", ll_p5[ll_p5["jaccard"] >= 0.5], "o-", "#d62728"),
        ("Constitutive (n_sets ≥ 20)", con_p, "s--", "#2ca02c"),
        ("Disjoint-lineage (J = 0, π ≥ 0.05)", ll_p5[ll_p5["jaccard"] == 0], "^-", "#1f77b4"),
    ]:
        xs, ys, errs = [], [], []
        for d0, d1, xm in bands:
            g = sub_df[(sub_df["distance"] >= d0) & (sub_df["distance"] < d1)]["r_b3"]
            if len(g) >= 15:
                xs.append(xm)
                ys.append(g.mean())
                errs.append(1.96 * g.std() / math.sqrt(len(g)))
        ax.errorbar(xs, ys, yerr=errs, fmt=fmt, color=col, lw=1.8, ms=5.5, capsize=3, label=lbl)
    ax.axhline(0, color="k", lw=0.8, ls=":")
    ax.set_xlabel("Genomic separation (kb)")
    ax.set_ylabel("Mean Fiber-seq pair $r$ (cubic $b_m$ removed, 002_3)")
    ax.set_title("B. Distance decay: cell-type gap vs cis decay")
    ax.legend(fontsize=8, loc="upper right")
    ax.grid(alpha=0.25)

    # Panel C: Day-3.5 NNLS cluster weights (top 14 clusters)
    ax = axes[1, 0]
    w3 = nnls_weights["002_3"] / max(nnls_weights["002_3"].sum(), 1e-12)
    w1 = nnls_weights["002_1"] / max(nnls_weights["002_1"].sum(), 1e-12)
    order_w = np.argsort(w3 + w1)[::-1][:14]
    y_pos = np.arange(len(order_w))
    ax.barh(y_pos - 0.18, 100 * w3[order_w], height=0.35, color="#1f77b4", alpha=0.85, label="002_3 (father)")
    ax.barh(y_pos + 0.18, 100 * w1[order_w], height=0.35, color="#d62728", alpha=0.85, label="002_1 (proband)")
    ax.set_yticks(y_pos)
    ax.set_yticklabels([f"{cluster_names[k]} ({cluster_to_lineage.get(cluster_names[k], '?')[:10]})" for k in order_w], fontsize=7.8)
    ax.invert_yaxis()
    ax.set_xlabel("Estimated NNLS weight share (%)")
    ax.set_title("C. Estimated day-3.5 cell-state composition (NNLS)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25, axis="x")

    # Panel D: Read-level lineage-CRE coverage & open fraction (>=8 kb molecules)
    ax = axes[1, 1]
    a3 = audit_df[audit_df["sample"] == "002_3"].sum(numeric_only=True)
    a1 = audit_df[audit_df["sample"] == "002_1"].sum(numeric_only=True)
    cats = ["Covers ≥1\nlin (1..8)", "Covers ≥2\nlin (1..8)", "Open ≥1\nlin (1..8)", "Open ≥2\nlin (1..8)", "Open ≥1\nconst (≥20)"]
    keys = ["cov_lin18_ge1", "cov_lin18_ge2", "open_lin18_ge1", "open_lin18_ge2", "open_con20_ge1"]
    v3 = [100 * a3[k] / a3["n_long_mols"] for k in keys]
    v1 = [100 * a1[k] / a1["n_long_mols"] for k in keys]
    xp = np.arange(len(cats))
    ax.bar(xp - 0.18, v3, width=0.36, color="#1f77b4", alpha=0.85, label="002_3 (father)")
    ax.bar(xp + 0.18, v1, width=0.36, color="#d62728", alpha=0.85, label="002_1 (proband)")
    for i, (x3, x1) in enumerate(zip(v3, v1)):
        ax.text(i - 0.18, x3 + 1.0, f"{x3:.1f}%", ha="center", va="bottom", fontsize=7.5)
        ax.text(i + 0.18, x1 + 1.0, f"{x1:.1f}%", ha="center", va="bottom", fontsize=7.5)
    ax.set_xticks(xp)
    ax.set_xticklabels(cats, fontsize=8.3)
    ax.set_ylim(0, max(max(v3), max(v1)) + 12)
    ax.set_ylabel("% of ≥8 kb Fiber-seq molecules")
    ax.set_title("D. Read-level lineage-CRE coverage & openness")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25, axis="y")

    plt.tight_layout(rect=[0, 0, 1, 0.965])
    out_png = OUT_DIR / "cardioid_cellstate_coaccessibility.png"
    out_pdf = OUT_DIR / "cardioid_cellstate_coaccessibility.pdf"
    fig.savefig(out_png)
    fig.savefig(out_pdf)
    plt.close(fig)
    print(f"\nSaved figure to {out_png} and {out_pdf}")


if __name__ == "__main__":
    main()
