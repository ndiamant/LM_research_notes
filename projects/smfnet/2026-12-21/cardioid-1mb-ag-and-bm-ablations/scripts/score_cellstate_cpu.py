"""CPU-only scoring of existing Exp 0 (2 kb) and Exp 1 (1 Mb AG) sampled outputs
using ideas from the 2026-12-20 scATAC/Fiber-seq & cardioid cell-state note:

1. Exact ground-truth diagnostic on val chroms (chr8 + chr20) from elements_19autosomes.pkl:
   How well is the real 002_1 - 002_3 lineage composition shift (NNLS on pi_mix_50)
   captured inside kept_n10 (n_sets >= 10) vs lineage-specific peaks (2 <= n_sets <= 8)?

2. On eval_val_2000 HDF5s (1,024 sampled reads/region for uncond, cond0_father, cond1_proband):
   - Infer each model's exact global Delta b_m = a_closed(cond1) - a_closed(cond0) from
     sampled background windows.
   - Compute 2-component open-molecule fraction pi_e and open_35 on sampled 300 bp cores
     (accounting for each condition's inferred global Delta b_m).
   - Compare sampled pi_e / open_35 / mean against real b_m-controlled pi_mix_50 and p_b0
     (Exp 0 vs Exp 1).
   - Compare deconvolved Delta pi_e = pi_e(cond1) - pi_e(cond0) against real b_m-controlled
     Delta pi_e, plus NNLS lineage composition weights w_k and shifts Delta w_k!

3. On sampled_diff_benchmark_2500 TSVs (2,500 val regions with BOTH w=1.0 and CFG w=3.0):
   - Join to real b_m-controlled pi_mix_50, p_b0, open_bm_35, and 28-bit Ci_* masks.
   - Remove the nonlinear openness-dependent global b_m artifact via cubic poly3(mean_core0)
     residualization (instead of assuming a constant shift).
   - Score per-region agreement with real Delta pi_e and Delta p_b0 (all & non-domain),
     28-cluster marginal shift correlation, and OLS/NNLS lineage-group shift agreement!
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, special, stats

from smf_net.evaluation.sample_io import read_samples_h5

EVAL_2KB_DIR = Path(
    "/scratch/users/diamant/smf_models/"
    "cardioid_002_cond_fiberseq_figwig_alphagenome_unet_attn_muon_ema_k9_dilated_ci_n10_scratch_floor85_100ep/"
    "eval_val_2000_e97"
)
EVAL_1MB_DIR = Path(
    "/scratch/users/diamant/smf_models/"
    "cardioid_002_cond_fiberseq_figwig_alphagenome_1mb_unet_attn_muon_ema_k9_dilated_ci_n10_scratch_floor85_100ep/"
    "eval_val_2000_e99"
)
BENCH_2KB_TSV = Path("/scratch/users/diamant/smfnet_condition/eval_v1/sampled_diff_benchmark_2500.tsv")
BENCH_1MB_TSV = Path("/scratch/users/diamant/smfnet_condition/eval_1mb_v1/sampled_diff_benchmark_2500_1mb.tsv")
KEPT_BED = Path("/scratch/users/diamant/smfnet_condition/regions_ci_v1/kept_n10/kept_windows.bed")
ELEMS_PKL = Path("/scratch/users/diamant/smfnet_condition/cardioid_cellstate_eval/elements_19autosomes.pkl")
PEAKS_DIR = Path("/scratch/users/diamant/cardioid_peaks/peaks")

VAL_CHROMS = {"chr8", "chr20"}
OPEN_LOGIT_THR = float(special.logit(0.35))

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
LINEAGE_ORDER = list(LINEAGE_GROUPS.keys())


def bitmask_to_matrix(bitmask: np.ndarray) -> np.ndarray:
    bm = bitmask.astype(np.uint32)
    return np.column_stack([((bm >> np.uint32(k)) & np.uint32(1)).astype(np.float64) for k in range(28)])


def fit_two_component_pi_const_b(
    k: np.ndarray, n: np.ndarray, a_closed: float, a_open: float
) -> float:
    p_cl = float(np.clip(special.expit(a_closed), 1e-6, 1 - 1e-6))
    p_op = float(np.clip(special.expit(a_open), 1e-6, 1 - 1e-6))
    ll_cl = k * math.log(p_cl) + (n - k) * math.log(1.0 - p_cl)
    ll_op = k * math.log(p_op) + (n - k) * math.log(1.0 - p_op)
    mx = np.maximum(ll_cl, ll_op)
    l_cl = np.exp(ll_cl - mx)
    l_op = np.exp(ll_op - mx)
    pi = 0.15
    for _ in range(30):
        num = pi * l_op
        r = num / np.maximum(num + (1.0 - pi) * l_cl, 1e-300)
        pi_new = float(r.mean())
        if abs(pi_new - pi) < 1e-5:
            return pi_new
        pi = pi_new
    return pi


def poly3_resid(y: np.ndarray, x: np.ndarray) -> np.ndarray:
    X = np.column_stack([np.ones(len(x)), x, x * x, x * x * x])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    return y - X @ beta


def aggregate_lineages(w28: np.ndarray, cluster_names: list[str]) -> dict[str, float]:
    out = {lg: 0.0 for lg in LINEAGE_ORDER}
    for k, cname in enumerate(cluster_names):
        for lg, cs in LINEAGE_GROUPS.items():
            if cname in cs:
                out[lg] += float(w28[k])
                break
    return out


def match_regions_to_elements(
    reg_df: pd.DataFrame, el_val: pd.DataFrame, max_dist: int = 150
) -> pd.DataFrame:
    """Attach nearest val element (within max_dist bp of window centre) to reg_df."""
    el_by_chrom = {}
    for chrom, g in el_val.groupby("chrom"):
        g = g.sort_values("centre").reset_index(drop=True)
        el_by_chrom[chrom] = (g["centre"].to_numpy(dtype=np.int64), g)

    matched_idx = np.full(len(reg_df), -1, dtype=np.int64)
    matched_dist = np.full(len(reg_df), 10**9, dtype=np.int64)
    matched_rows = []
    for i, row in enumerate(reg_df.itertuples(index=False)):
        chrom = row.chrom
        centre = (int(row.start) + int(row.end)) // 2
        if chrom not in el_by_chrom:
            matched_rows.append(None)
            continue
        cs, g = el_by_chrom[chrom]
        pos = int(np.searchsorted(cs, centre))
        best_j, best_d = -1, 10**9
        for cand in (pos - 1, pos):
            if 0 <= cand < len(cs):
                d = abs(int(cs[cand]) - centre)
                if d < best_d:
                    best_d = d
                    best_j = cand
        if best_d <= max_dist:
            matched_idx[i] = best_j
            matched_dist[i] = best_d
            matched_rows.append(g.iloc[best_j])
        else:
            matched_rows.append(None)

    cols = [
        "elem_idx", "centre", "n_sets", "bitmask",
        "pi_0", "pi_1", "d_pi",
        "pb0_0", "pb0_1", "d_pb0",
        "open35_0", "open35_1", "d_open35",
        "fs_0", "fs_1", "d_fs",
    ]
    data = {c: [] for c in cols}
    for r in matched_rows:
        if r is None:
            for c in cols:
                data[c].append(np.nan)
        else:
            for c in cols:
                data[c].append(r[c])
    out = reg_df.copy().reset_index(drop=True)
    for c in cols:
        out[c] = data[c]
    out["match_dist"] = matched_dist
    return out


def load_paired_val_elements(elems_all: pd.DataFrame) -> pd.DataFrame:
    ev = elems_all[elems_all["chrom"].isin(VAL_CHROMS)].copy()
    e0 = ev[ev["sample"] == "002_3"].set_index(["chrom", "elem_idx"])
    e1 = ev[ev["sample"] == "002_1"].set_index(["chrom", "elem_idx"])
    m = e0[["centre", "n_sets", "bitmask", "n_mols", "fs_mean", "p_b0", "open_bm_35", "pi_mix_50"]].join(
        e1[["n_mols", "fs_mean", "p_b0", "open_bm_35", "pi_mix_50"]],
        lsuffix="_0",
        rsuffix="_1",
        how="inner",
    ).reset_index()
    m = m.rename(columns={
        "pi_mix_50_0": "pi_0", "pi_mix_50_1": "pi_1",
        "p_b0_0": "pb0_0", "p_b0_1": "pb0_1",
        "open_bm_35_0": "open35_0", "open_bm_35_1": "open35_1",
        "fs_mean_0": "fs_0", "fs_mean_1": "fs_1",
    })
    m["d_pi"] = m["pi_1"] - m["pi_0"]
    m["d_pb0"] = m["pb0_1"] - m["pb0_0"]
    m["d_open35"] = m["open35_1"] - m["open35_0"]
    m["d_fs"] = m["fs_1"] - m["fs_0"]
    # Flag the two known val megabase domains (20q13.33 and 8q24.3)
    m["in_dom"] = (
        ((m["chrom"] == "chr20") & (m["centre"].between(59_700_000, 61_300_000)))
        | ((m["chrom"] == "chr8") & (m["centre"].between(141_700_000, 142_300_000)))
    )
    return m


def extract_h5_core_stats(
    h5_path: Path, cls_by_rid: dict[str, str]
) -> tuple[float, float, list]:
    """Read sampled molecules from samples.h5, estimate global a_closed on background windows,
    and collect per-region core and window m6A counts.

    Encoding in samples.h5:
      predicted_smf: (N_reads, N_AT) int8, 0 = accessible (m6A), 1 = protected
      predicted_positions: (N_AT,) int64 offsets in [0, 1024); 300 bp core is [362, 662).
    """
    bg_acc = 0
    bg_cal = 0
    raw_regions = []
    for reg in read_samples_h5(h5_path):
        rid = reg.region_id
        cls = cls_by_rid.get(rid, "unknown")
        smf = np.asarray(reg.predicted_smf)
        pos = np.asarray(reg.predicted_positions)
        core_idx = (pos >= 362) & (pos < 662)
        n_win = smf.shape[1]
        n_core = int(core_idx.sum())
        cal_win = np.full(smf.shape[0], float(n_win), dtype=np.float64)
        acc_win = (smf == 0).sum(axis=1).astype(np.float64)
        cal_core = np.full(smf.shape[0], float(n_core), dtype=np.float64)
        acc_core = (smf[:, core_idx] == 0).sum(axis=1).astype(np.float64)
        if cls == "background":
            bg_acc += int(acc_win.sum())
            bg_cal += int(cal_win.sum())
        raw_regions.append((rid, cls, acc_core, cal_core, acc_win, cal_win))

    p_bg = bg_acc / max(bg_cal, 1)
    a_closed = float(special.logit(np.clip(p_bg, 1e-5, 1 - 1e-5)))
    return a_closed, p_bg, raw_regions


def compute_region_metrics_from_raw(
    raw_regions: list, a_closed: float, delta_b: float
) -> pd.DataFrame:
    """Compute mean_win, mean_core, open_35 (shifted by delta_b), and pi_mix (shifted by delta_b)."""
    thr = float(special.expit(OPEN_LOGIT_THR + delta_b))
    a_open = 0.0 + delta_b
    rows = []
    for rid, cls, acc_core, cal_core, acc_win, cal_win in raw_regions:
        ok = cal_core >= 10
        if ok.sum() == 0:
            rows.append((rid, cls, np.nan, np.nan, np.nan, np.nan, np.nan))
            continue
        yc = acc_core[ok] / cal_core[ok]
        yw = acc_win[ok] / np.maximum(cal_win[ok], 1.0)
        mean_core = float(yc.mean())
        mean_win = float(yw.mean())
        open35 = float((yc > thr).mean())
        pi_e = fit_two_component_pi_const_b(acc_core[ok], cal_core[ok], a_closed, a_open)
        rows.append((rid, cls, mean_win, mean_core, mean_core - mean_win, open35, pi_e))
    return pd.DataFrame(
        rows,
        columns=["region_id", "cls", "pred_win", "pred_core", "pred_ex", "pred_open35", "pred_pi"],
    )


def main() -> None:
    cluster_names = [
        f.name.replace("_peaks_bpnet.narrowPeak", "")
        for f in sorted(PEAKS_DIR.glob("Ci_*_peaks_bpnet.narrowPeak"))
    ]
    print(f"Loaded {len(cluster_names)} Ci_* clusters.")

    # Load kept_windows.bed
    kept = pd.read_csv(
        KEPT_BED,
        sep="\t",
        header=None,
        names=["chrom", "start", "end", "region_id", "cls", "gc"],
    )
    cls_by_rid = dict(zip(kept["region_id"], kept["cls"]))
    coord_by_rid = {
        r.region_id: (r.chrom, int(r.start), int(r.end), r.cls)
        for r in kept.itertuples(index=False)
    }

    # Load elements_19autosomes.pkl (ground truth real Fiber-seq with pooled b_m!)
    elems_all = pd.read_pickle(ELEMS_PKL)
    el_val = load_paired_val_elements(elems_all)
    el_val_ok = el_val.dropna(subset=["pi_0", "pi_1"]).copy()

    # =========================================================================
    # PART 1: GROUND-TRUTH DIAGNOSTIC — How visible is the real 002_1 - 002_3
    #         lineage shift in n_sets >= 10 vs 2 <= n_sets <= 8 on val chroms?
    # =========================================================================
    print("\n" + "=" * 86)
    print("PART 1: REAL 002_1 vs 002_3 LINEAGE COMPOSITION ON VAL CHROMS (chr8 + chr20)")
    print("=" * 86)
    for label, sub in [
        ("ALL clean val (n_sets >= 2, non-dom)", el_val_ok[(el_val_ok["n_sets"] >= 2) & (~el_val_ok["in_dom"])]),
        ("Lineage-specific (2 <= n_sets <= 8, non-dom)", el_val_ok[(el_val_ok["n_sets"].between(2, 8)) & (~el_val_ok["in_dom"])]),
        ("Shared/kept_n10 range (n_sets >= 10, non-dom)", el_val_ok[(el_val_ok["n_sets"] >= 10) & (~el_val_ok["in_dom"])]),
    ]:
        X = bitmask_to_matrix(sub["bitmask"].to_numpy())
        X_int = np.column_stack([np.ones(len(sub)), X])
        w0, _ = optimize.nnls(X_int, sub["pi_0"].to_numpy())
        w1, _ = optimize.nnls(X_int, sub["pi_1"].to_numpy())
        w0_n = w0[1:] / max(w0[1:].sum(), 1e-12)
        w1_n = w1[1:] / max(w1[1:].sum(), 1e-12)
        l0 = aggregate_lineages(w0_n, cluster_names)
        l1 = aggregate_lineages(w1_n, cluster_names)
        # Also marginal 28-cluster mean d_pi (centered)
        c_dpi = np.array([sub["d_pi"].to_numpy()[X[:, k] > 0.5].mean() for k in range(28)])
        print(f"\n--- {label} (n={len(sub):,}) ---")
        print(f"  mean pi_0={sub['pi_0'].mean():.4f}, pi_1={sub['pi_1'].mean():.4f}, mean d_pi={sub['d_pi'].mean():+.4f}, sd(d_pi)={sub['d_pi'].std():.4f}")
        print(f"  28-cluster marginal d_pi range: [{c_dpi.min():+.4f}, {c_dpi.max():+.4f}] (sd={c_dpi.std():.4f})")
        print("  NNLS lineage shares (father 002_3 -> proband 002_1, delta pp):")
        for lg in LINEAGE_ORDER:
            print(f"    {lg:<20s}: {100*l0[lg]:5.1f}% -> {100*l1[lg]:5.1f}% ({100*(l1[lg]-l0[lg]):+5.2f} pp)")

    # Reference real NNLS weights fit on ALL 19 autosomes (clean n_sets >= 2, excluding val? No, val-only clean n>=2)
    el_val_clean = el_val_ok[(el_val_ok["n_sets"] >= 2) & (~el_val_ok["in_dom"])]
    X_clean = bitmask_to_matrix(el_val_clean["bitmask"].to_numpy())
    X_clean_int = np.column_stack([np.ones(len(el_val_clean)), X_clean])
    w_real_all_0, _ = optimize.nnls(X_clean_int, el_val_clean["pi_0"].to_numpy())
    w_real_all_1, _ = optimize.nnls(X_clean_int, el_val_clean["pi_1"].to_numpy())
    real_c28_dpi_clean = np.array([
        el_val_clean["d_pi"].to_numpy()[X_clean[:, k] > 0.5].mean() for k in range(28)
    ])
    # Also real 28-cluster marginal d_pi on n_sets >= 10 non-dom
    el_val_n10 = el_val_ok[(el_val_ok["n_sets"] >= 10) & (~el_val_ok["in_dom"])]
    X_n10 = bitmask_to_matrix(el_val_n10["bitmask"].to_numpy())
    real_c28_dpi_n10 = np.array([
        el_val_n10["d_pi"].to_numpy()[X_n10[:, k] > 0.5].mean() for k in range(28)
    ])
    print(f"\nConsistency of real 28-cluster d_pi between (n_sets>=2) and (n_sets>=10) on val:")
    r_c, p_c = stats.pearsonr(real_c28_dpi_clean, real_c28_dpi_n10)
    sp_c, psp_c = stats.spearmanr(real_c28_dpi_clean, real_c28_dpi_n10)
    print(f"  Pearson r = {r_c:+.3f} (p={p_c:.2e}), Spearman = {sp_c:+.3f} (p={psp_c:.2e})")

    # =========================================================================
    # PART 2: EVAL_VAL_2000 SINGLE-MOLECULE HDF5s (Exp 0 2kb vs Exp 1 1Mb AG)
    # =========================================================================
    print("\n" + "=" * 86)
    print("PART 2: SINGLE-MOLECULE pi_e & DECONVOLVED Delta pi_e ON eval_val_2000 (1,024 reads/region)")
    print("=" * 86)

    for model_name, eval_dir in [("Exp 0 (2 kb)", EVAL_2KB_DIR), ("Exp 1 (1 Mb AG)", EVAL_1MB_DIR)]:
        print(f"\n>>> {model_name} ({eval_dir.name}) <<<")
        a_u, pbg_u, raw_u = extract_h5_core_stats(eval_dir / "samples_uncond/samples.h5", cls_by_rid)
        a_0, pbg_0, raw_0 = extract_h5_core_stats(eval_dir / "samples_cond0_father/samples.h5", cls_by_rid)
        a_1, pbg_1, raw_1 = extract_h5_core_stats(eval_dir / "samples_cond1_proband/samples.h5", cls_by_rid)
        # Model-implied global Delta b_m between cond1 and cond0 (relative to uncond/father):
        # Reference closed rate in real data: pooled b_m=0 has p_bg ~= 0.5*(pbg_0+pbg_1)
        a_mid = 0.5 * (a_0 + a_1)
        db_0 = a_0 - a_mid
        db_1 = a_1 - a_mid
        print(
            f"  Sampled BG rate: uncond={pbg_u:.4f} (logit {a_u:+.3f}), "
            f"cond0={pbg_0:.4f} (logit {a_0:+.3f}), cond1={pbg_1:.4f} (logit {a_1:+.3f}) "
            f"--> model-implied Delta b_m(cond1-cond0) = {a_1 - a_0:+.3f} logits"
        )

        df_u = compute_region_metrics_from_raw(raw_u, a_u, 0.0)
        df_0 = compute_region_metrics_from_raw(raw_0, a_0, db_0)
        df_1 = compute_region_metrics_from_raw(raw_1, a_1, db_1)

        # Merge uncond, cond0, cond1
        m = df_u.merge(df_0, on=["region_id", "cls"], suffixes=("_u", "_0"))
        m = m.merge(
            df_1.rename(columns={c: f"{c}_1" for c in ["pred_win", "pred_core", "pred_ex", "pred_open35", "pred_pi"]}),
            on=["region_id", "cls"],
        )
        coords = [coord_by_rid[rid] for rid in m["region_id"]]
        m["chrom"] = [c[0] for c in coords]
        m["start"] = [c[1] for c in coords]
        m["end"] = [c[2] for c in coords]

        act = m[m["cls"] == "active"].copy()
        act = match_regions_to_elements(act, el_val, max_dist=150)
        act_ok = act.dropna(subset=["pi_0", "pi_1", "pred_pi_0", "pred_pi_1"]).copy()
        act_ok["in_dom"] = (
            ((act_ok["chrom"] == "chr20") & (act_ok["centre"].between(59_700_000, 61_300_000)))
            | ((act_ok["chrom"] == "chr8") & (act_ok["centre"].between(141_700_000, 142_300_000)))
        )

        # (A) Between-region accessibility accuracy: raw mean vs pi_e vs open35 against real pi_mix_50 & p_b0
        real_pi_avg = 0.5 * (act_ok["pi_0"] + act_ok["pi_1"])
        real_pb0_avg = 0.5 * (act_ok["pb0_0"] + act_ok["pb0_1"])
        print(f"  Matched active val regions: n={len(act_ok)} (in_dom={act_ok['in_dom'].sum()})")
        for lbl, x_pred, y_real in [
            ("uncond pred_core vs real p_b0", act_ok["pred_core_u"], real_pb0_avg),
            ("uncond pred_pi   vs real pi_mix_50", act_ok["pred_pi_u"], real_pi_avg),
            ("uncond pred_o35  vs real open_bm_35", act_ok["pred_open35_u"], 0.5 * (act_ok["open35_0"] + act_ok["open35_1"])),
            ("cond0  pred_pi   vs real 002_3 pi_mix_50", act_ok["pred_pi_0"], act_ok["pi_0"]),
            ("cond1  pred_pi   vs real 002_1 pi_mix_50", act_ok["pred_pi_1"], act_ok["pi_1"]),
        ]:
            pr = stats.pearsonr(x_pred, y_real).statistic
            sp = stats.spearmanr(x_pred, y_real).statistic
            r2 = 1.0 - np.var(y_real - x_pred) / np.var(y_real)
            mae = float(np.mean(np.abs(y_real - x_pred)))
            print(f"    {lbl:<42s}: Pr={pr:.4f}, Sp={sp:.4f}, R2={r2:.4f}, MAE={mae:.4f}")

        # (B) Deconvolved cond1 - cond0 deltas vs real b_m-controlled Delta pi_e & Delta p_b0
        act_ok["pred_d_core"] = act_ok["pred_core_1"] - act_ok["pred_core_0"]
        act_ok["pred_d_pi"] = act_ok["pred_pi_1"] - act_ok["pred_pi_0"]
        act_ok["pred_d_o35"] = act_ok["pred_open35_1"] - act_ok["pred_open35_0"]
        act_ok["pred_d_core_p3"] = poly3_resid(act_ok["pred_d_core"].to_numpy(), act_ok["pred_core_0"].to_numpy())
        act_ok["pred_d_pi_p3"] = poly3_resid(act_ok["pred_d_pi"].to_numpy(), act_ok["pred_pi_0"].to_numpy())

        print(f"  Global cond1 - cond0 shift (active):")
        print(
            f"    raw pred_d_core={act_ok['pred_d_core'].mean():+.4f} "
            f"(r with base open={stats.pearsonr(act_ok['pred_d_core'], act_ok['pred_core_0']).statistic:+.3f}) | "
            f"deconv pred_d_pi={act_ok['pred_d_pi'].mean():+.4f} "
            f"(r with base pi={stats.pearsonr(act_ok['pred_d_pi'], act_ok['pred_pi_0']).statistic:+.3f})"
        )
        print(f"  Differential accuracy on active val regions (all n={len(act_ok)} / non-dom n={(~act_ok['in_dom']).sum()}):")
        nd = act_ok[~act_ok["in_dom"]]
        for lbl, pcol, rcol in [
            ("raw pred_d_core     vs real d_pb0", "pred_d_core", "d_pb0"),
            ("poly3 pred_d_core   vs real d_pb0", "pred_d_core_p3", "d_pb0"),
            ("deconv pred_d_pi    vs real d_pi", "pred_d_pi", "d_pi"),
            ("poly3 deconv d_pi   vs real d_pi", "pred_d_pi_p3", "d_pi"),
            ("deconv pred_d_o35   vs real d_open35", "pred_d_o35", "d_open35"),
        ]:
            ra, pa = stats.pearsonr(act_ok[pcol], act_ok[rcol])
            rn, pn = stats.pearsonr(nd[pcol], nd[rcol])
            print(f"    {lbl:<38s}: ALL r={ra:+.4f} (p={pa:.2e}) | NON-DOM r={rn:+.4f} (p={pn:.2e})")

        # (C) NNLS lineage shares recovered from sampled uncond / cond0 / cond1 pi_e on these active val regions
        X_a = bitmask_to_matrix(nd["bitmask"].to_numpy())
        X_ai = np.column_stack([np.ones(len(nd)), X_a])
        w_r0, _ = optimize.nnls(X_ai, nd["pi_0"].to_numpy())
        w_r1, _ = optimize.nnls(X_ai, nd["pi_1"].to_numpy())
        w_p0, _ = optimize.nnls(X_ai, nd["pred_pi_0"].to_numpy())
        w_p1, _ = optimize.nnls(X_ai, nd["pred_pi_1"].to_numpy())
        w_ru, _ = optimize.nnls(X_ai, 0.5 * (nd["pi_0"].to_numpy() + nd["pi_1"].to_numpy()))
        w_pu, _ = optimize.nnls(X_ai, nd["pred_pi_u"].to_numpy())
        l_ru = aggregate_lineages(w_ru[1:] / max(w_ru[1:].sum(), 1e-12), cluster_names)
        l_pu = aggregate_lineages(w_pu[1:] / max(w_pu[1:].sum(), 1e-12), cluster_names)
        pr_w28 = stats.pearsonr(w_ru[1:], w_pu[1:]).statistic
        sp_w28 = stats.spearmanr(w_ru[1:], w_pu[1:]).statistic
        pr_lg = stats.pearsonr([l_ru[g] for g in LINEAGE_ORDER], [l_pu[g] for g in LINEAGE_ORDER]).statistic
        print(f"  Marginal NNLS lineage recovery (uncond vs real avg on {len(nd)} active non-dom val regions):")
        print(f"    28-cluster NNLS weights: Pr={pr_w28:+.3f}, Sp={sp_w28:+.3f} | 9-lineage shares: Pr={pr_lg:+.3f}")

        # 28-cluster marginal shift correlation (poly3 deconv d_pi vs real d_pi)
        c_real = np.array([nd["d_pi"].to_numpy()[X_a[:, k] > 0.5].mean() for k in range(28)])
        c_p_raw = np.array([nd["pred_d_core"].to_numpy()[X_a[:, k] > 0.5].mean() for k in range(28)])
        c_p_p3 = np.array([nd["pred_d_core_p3"].to_numpy()[X_a[:, k] > 0.5].mean() for k in range(28)])
        c_p_pi = np.array([nd["pred_d_pi"].to_numpy()[X_a[:, k] > 0.5].mean() for k in range(28)])
        c_p_pip3 = np.array([nd["pred_d_pi_p3"].to_numpy()[X_a[:, k] > 0.5].mean() for k in range(28)])
        print("  28-cluster marginal shift correlation (vs real d_pi on same non-dom active regions):")
        for lbl, vec in [
            ("raw pred_d_core", c_p_raw),
            ("poly3 pred_d_core", c_p_p3),
            ("deconv pred_d_pi", c_p_pi),
            ("poly3 deconv d_pi", c_p_pip3),
        ]:
            r1, p1 = stats.pearsonr(vec, c_real)
            s1, ps1 = stats.spearmanr(vec, c_real)
            r2, p2 = stats.pearsonr(vec, real_c28_dpi_clean)
            print(f"    {lbl:<22s}: vs subset real r={r1:+.3f} (p={p1:.2e}), Sp={s1:+.3f} | vs ALL-val clean r={r2:+.3f} (p={p2:.2e})")

    # =========================================================================
    # PART 3: 2,500-REGION BENCHMARK TSVs (WITH CFG w=3.0!) + POLY3 OPENNESS FIX
    # =========================================================================
    print("\n" + "=" * 86)
    print("PART 3: 2,500-REGION BENCHMARK (w=1.0 & CFG w=3.0) WITH CUBIC OPENNESS-SLOPE FIX")
    print("=" * 86)

    for model_name, tsv_path in [("Exp 0 (2 kb)", BENCH_2KB_TSV), ("Exp 1 (1 Mb AG)", BENCH_1MB_TSV)]:
        print(f"\n>>> {model_name} ({tsv_path.name}) <<<")
        df = pd.read_csv(tsv_path, sep="\t")
        act = df[df["cls"] == "active"].copy()
        act = match_regions_to_elements(act, el_val, max_dist=150)
        act_ok = act.dropna(subset=["pi_0", "pi_1", "pred_dc_w=1.0", "pred_dc_CFG w=3.0"]).copy()
        nd = act_ok[~act_ok["in_dom"]].copy()
        print(f"  Matched active regions: ALL={len(act_ok)}, NON-DOM={len(nd)}, IN-DOM={act_ok['in_dom'].sum()}")

        # Apply cubic baseline-openness residualization using real average openness (or mean_core0)
        # Use 0.5*(mean_core0 + mean_core1) or p_b0_0 so there's zero noise-coupling with d_pi!
        base_open_all = 0.5 * (act_ok["pb0_0"].to_numpy() + act_ok["pb0_1"].to_numpy())
        base_open_nd = 0.5 * (nd["pb0_0"].to_numpy() + nd["pb0_1"].to_numpy())

        for col in ["pred_dc_w=1.0", "pred_dex_w=1.0", "pred_dc_CFG w=3.0", "pred_dex_CFG w=3.0"]:
            act_ok[f"{col}_p3"] = poly3_resid(act_ok[col].to_numpy(), base_open_all)
            nd[f"{col}_p3"] = poly3_resid(nd[col].to_numpy(), base_open_nd)

        print("  Per-region differential correlation vs real b_m-controlled d_pi and d_pb0:")
        for lbl, col in [
            ("w=1.0   raw pred_dc", "pred_dc_w=1.0"),
            ("w=1.0   poly3 pred_dc", "pred_dc_w=1.0_p3"),
            ("w=1.0   poly3 pred_dex", "pred_dex_w=1.0_p3"),
            ("CFG w=3 raw pred_dc", "pred_dc_CFG w=3.0"),
            ("CFG w=3 poly3 pred_dc", "pred_dc_CFG w=3.0_p3"),
            ("CFG w=3 poly3 pred_dex", "pred_dex_CFG w=3.0_p3"),
        ]:
            ra_pi, pa_pi = stats.pearsonr(act_ok[col], act_ok["d_pi"])
            rn_pi, pn_pi = stats.pearsonr(nd[col], nd["d_pi"])
            rn_pb, pn_pb = stats.pearsonr(nd[col], nd["d_pb0"])
            print(
                f"    {lbl:<24s}: ALL d_pi r={ra_pi:+.4f} (p={pa_pi:.2e}) | "
                f"NON-DOM d_pi r={rn_pi:+.4f} (p={pn_pi:.2e}) | d_pb0 r={rn_pb:+.4f} (p={pn_pb:.2e})"
            )

        # 28-cluster marginal shift & 9-lineage OLS-deconvolved shift on NON-DOM active regions!
        X_nd = bitmask_to_matrix(nd["bitmask"].to_numpy())
        c_real_sub = np.array([nd["d_pi"].to_numpy()[X_nd[:, k] > 0.5].mean() for k in range(28)])
        c_real_pb0 = np.array([nd["d_pb0"].to_numpy()[X_nd[:, k] > 0.5].mean() for k in range(28)])

        # Also 9-lineage design matrix (fraction of clusters in each lineage group that cover each peak)
        X_lin = np.column_stack([
            X_nd[:, [k for k, c in enumerate(cluster_names) if c in LINEAGE_GROUPS[lg]]].mean(axis=1)
            for lg in LINEAGE_ORDER
        ])
        X_lin_i = np.column_stack([np.ones(len(nd)), X_lin])
        b_real_lin = np.linalg.lstsq(X_lin_i, nd["d_pi"].to_numpy(), rcond=None)[0][1:]

        print("  28-cluster marginal shift & 9-lineage deconvolved shift (NON-DOM active):")
        for lbl, col in [
            ("w=1.0   raw pred_dc", "pred_dc_w=1.0"),
            ("w=1.0   poly3 pred_dc", "pred_dc_w=1.0_p3"),
            ("w=1.0   poly3 pred_dex", "pred_dex_w=1.0_p3"),
            ("CFG w=3 raw pred_dc", "pred_dc_CFG w=3.0"),
            ("CFG w=3 poly3 pred_dc", "pred_dc_CFG w=3.0_p3"),
            ("CFG w=3 poly3 pred_dex", "pred_dex_CFG w=3.0_p3"),
        ]:
            v = nd[col].to_numpy()
            c_pred = np.array([v[X_nd[:, k] > 0.5].mean() for k in range(28)])
            r_sub, p_sub = stats.pearsonr(c_pred, c_real_sub)
            sp_sub, _ = stats.spearmanr(c_pred, c_real_sub)
            r_all, p_all = stats.pearsonr(c_pred, real_c28_dpi_clean)
            b_pred_lin = np.linalg.lstsq(X_lin_i, v, rcond=None)[0][1:]
            r_lin, p_lin = stats.pearsonr(b_pred_lin, b_real_lin)
            print(
                f"    {lbl:<24s}: 28-cl vs sub r={r_sub:+.3f} (p={p_sub:.2e}, Sp={sp_sub:+.3f}) | "
                f"vs ALL-val clean r={r_all:+.3f} (p={p_all:.2e}) | 9-lin OLS r={r_lin:+.3f} (p={p_lin:.2e})"
            )


if __name__ == "__main__":
    main()
