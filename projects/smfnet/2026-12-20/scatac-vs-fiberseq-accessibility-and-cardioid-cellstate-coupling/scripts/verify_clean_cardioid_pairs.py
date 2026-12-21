"""Verify the n_sets = 1 b_m-inclusion artifact vs clean n_sets >= 2 pairs (100% excluded from b_m)
using the cached 19-autosome tables in $SCRATCH/smfnet_condition/cardioid_cellstate_eval/.
"""

from __future__ import annotations

import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import optimize, stats

OUT_DIR = Path("/scratch/users/diamant/smfnet_condition/cardioid_cellstate_eval")
elems_all = pd.read_pickle(OUT_DIR / "elements_19autosomes.pkl")
pairs_all = pd.read_pickle(OUT_DIR / "pairs_19autosomes.pkl")
audit_df = pd.read_csv(OUT_DIR / "read_audit_19autosomes.tsv", sep="\t")

PEAKS_DIR = Path("/scratch/users/diamant/cardioid_peaks/peaks")
cluster_names = [f.name.replace("_peaks_bpnet.narrowPeak", "") for f in sorted(PEAKS_DIR.glob("Ci_*_peaks_bpnet.narrowPeak"))]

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
cluster_to_lineage = {c: g for g, cs in LINEAGE_GROUPS.items() for c in cs}

# First confirm the artifact: compare J=1.0 for (n_sets=1,1) vs (n_sets>=2,>=2)!
print("=== ARTIFACT CHECK: J=1.0 split by n_sets=1 (inside b_m fit) vs n_sets>=2 (excluded from b_m) ===")
for sample in ("002_3", "002_1"):
    sub = pairs_all[(pairs_all["sample"] == sample) & (pairs_all["ptype"] == 0) & (pairs_all["distance"].between(2000, 10000)) & (pairs_all["jaccard"] == 1.0)]
    s1 = sub[(sub["n_sets_p"] == 1) & (sub["n_sets_q"] == 1)]
    s2 = sub[(sub["n_sets_p"] >= 2) & (sub["n_sets_q"] >= 2)]
    print(f"  {sample}: J=1 & n_sets=(1,1) [in b_m]: n={len(s1):4d}, mean r_b3={s1['r_b3'].mean():+.4f}, r_open={s1['r_open_b3'].mean():+.4f}")
    print(f"  {sample}: J=1 & n_sets>=2    [clean]: n={len(s2):4d}, mean r_b3={s2['r_b3'].mean():+.4f}, r_open={s2['r_open_b3'].mean():+.4f}")

print("\n=== CLEAN ANALYSIS: BOTH ELEMENTS n_sets >= 2 (100% EXCLUDED FROM b_m FIT) ===")
for sample in ("002_3", "002_1"):
    ps = pairs_all[
        (pairs_all["sample"] == sample)
        & (pairs_all["n_sets_p"] >= 2)
        & (pairs_all["n_sets_q"] >= 2)
        & pairs_all["r_b3"].notna()
    ].copy()
    p210 = ps[ps["distance"].between(2000, 10000)]
    ll = p210[p210["ptype"] == 0]  # both 2 <= n_sets <= 8
    cc = p210[p210["ptype"] == 1]  # both >= 20
    lc = p210[p210["ptype"] == 2]  # one 2..8, one >= 20

    print(f"\n--- Sample {sample} (clean 2<=n_sets<=8 pairs at 2-10 kb: n={len(ll):,}) ---")
    def show(df_s: pd.DataFrame, lbl: str) -> None:
        if len(df_s) < 10:
            return
        r = df_s["r_b3"].to_numpy()
        ro = df_s["r_open_b3"].to_numpy()
        se = float(np.nanstd(r) / math.sqrt(len(r)))
        sh = float(stats.spearmanr(df_s["r1_b3"], df_s["r2_b3"], nan_policy="omit").statistic)
        n11, n10, n01, n00 = df_s["n11"].sum(), df_s["n10"].sum(), df_s["n01"].sum(), df_s["n00"].sum()
        p1 = n11 / max(n11 + n10, 1)
        p0 = n01 / max(n01 + n00, 1)
        pa = (n11 + n01) / max(n11 + n10 + n01 + n00, 1)
        orv = (n11 * n00) / max(n10 * n01, 1)
        print(
            f"  {lbl:<30s} n={len(df_s):5d} | r_b3={np.nanmean(r):+.4f}±{1.96*se:.4f} | "
            f"r_open={np.nanmean(ro):+.4f} | SH={sh:+.3f} | P(q|p1)={p1:.3f} vs P(q|p0)={p0:.3f} "
            f"(lift={p1/max(pa,1e-9):.2f}x, OR={orv:.2f}) | med pi={0.5*(df_s['pi_p']+df_s['pi_q']).median():.3f}"
        )

    show(ll[ll["jaccard"] == 0], "Lin-Lin: J = 0 (disjoint)")
    show(ll[(ll["jaccard"] > 0) & (ll["jaccard"] < 0.35)], "Lin-Lin: 0 < J < 0.35")
    show(ll[(ll["jaccard"] >= 0.35) & (ll["jaccard"] < 0.70)], "Lin-Lin: 0.35 <= J < 0.70")
    show(ll[ll["jaccard"] >= 0.70], "Lin-Lin: J >= 0.70 (same)")
    show(lc, "Lin-Const (2..8 vs >=20)")
    show(cc, "Const-Const (>=20 vs >=20)")

    # Matched OLS controlling dist + p_b0 + pi + n_sets (linear & quadratic)
    ll_ok = ll.dropna(subset=["r_b3", "p_b0_p", "p_b0_q", "pi_p", "pi_q"]).copy()
    X_ctrl = np.column_stack([
        np.ones(len(ll_ok)),
        np.log(ll_ok["distance"]),
        ll_ok["p_b0_p"], ll_ok["p_b0_q"], ll_ok["p_b0_p"] * ll_ok["p_b0_q"],
        ll_ok["pi_p"], ll_ok["pi_q"], ll_ok["pi_p"] * ll_ok["pi_q"],
        ll_ok["n_sets_p"], ll_ok["n_sets_q"],
    ])
    for target_col in ("r_b3", "r_open_b3"):
        y_r = ll_ok[target_col].to_numpy()
        j_v = ll_ok["jaccard"].to_numpy()
        ok_t = np.isfinite(y_r)
        y_res = y_r[ok_t] - X_ctrl[ok_t] @ np.linalg.lstsq(X_ctrl[ok_t], y_r[ok_t], rcond=None)[0]
        j_res = j_v[ok_t] - X_ctrl[ok_t] @ np.linalg.lstsq(X_ctrl[ok_t], j_v[ok_t], rcond=None)[0]
        slope_j = float(np.dot(j_res, y_res) / np.dot(j_res, j_res))
        pr_j, p_j = stats.pearsonr(j_res, y_res)
        print(f"  --> Matched OLS ({target_col:<9s} ~ Jaccard | dist+open+n_sets): delta/1.0 J = {slope_j:+.4f} (partial r={pr_j:+.4f}, p={p_j:.2e})")

    # Distance bands (clean n_sets >= 2, active pi >= 0.05)
    print(f"  --> Clean distance decay (n_sets 2..8, both pi >= 0.05):")
    ll_p5 = ps[(ps["ptype"] == 0) & (ps["pi_p"] >= 0.05) & (ps["pi_q"] >= 0.05)]
    for d0, d1 in [(1000, 2000), (2000, 5000), (5000, 10000), (10000, 12000)]:
        g = ll_p5[(ll_p5["distance"] >= d0) & (ll_p5["distance"] < d1)]
        g_same = g[g["jaccard"] >= 0.5]["r_b3"]
        g_diff = g[g["jaccard"] == 0]["r_b3"]
        g_con = ps[(ps["ptype"] == 1) & (ps["distance"] >= d0) & (ps["distance"] < d1)]["r_b3"]
        if len(g_same) >= 15 and len(g_diff) >= 15:
            diff = g_same.mean() - g_diff.mean()
            se_d = math.sqrt(g_same.var() / len(g_same) + g_diff.var() / len(g_diff))
            _, p_val = stats.ttest_ind(g_same, g_diff, equal_var=False)
            print(
                f"    {d0//1000:2d}-{d1//1000:2d} kb: Same(J>=.5)={g_same.mean():+.4f} (n={len(g_same):4d}), "
                f"Disjoint(J=0)={g_diff.mean():+.4f} (n={len(g_diff):5d}), "
                f"Gap={diff:+.4f}±{1.96*se_d:.4f} (p={p_val:.2e}) | Const={g_con.mean():+.4f}"
            )

    # Lineage-group pair check: same broad lineage vs different broad lineage (e.g. mesoderm vs ectoderm/endoderm/pluripotent)!
    # Assign each element a unique lineage if ALL its clusters fall in ONE lineage group!
    mask_to_group = {}
    group_masks = {}
    for gname, cset in LINEAGE_GROUPS.items():
        m = 0
        for k, cname in enumerate(cluster_names):
            if cname in cset:
                m |= (1 << k)
        group_masks[gname] = m

    def pure_lineage(bitm: int) -> str | None:
        if bitm == 0:
            return None
        for gname, gm in group_masks.items():
            if (bitm & ~gm) == 0:
                return gname
        return None

    ll_ok["lin_p"] = [pure_lineage(int(m)) for m in ll_ok["mask_p"]]
    ll_ok["lin_q"] = [pure_lineage(int(m)) for m in ll_ok["mask_q"]]
    pure = ll_ok[ll_ok["lin_p"].notna() & ll_ok["lin_q"].notna()]
    same_lg = pure[pure["lin_p"] == pure["lin_q"]]
    diff_lg = pure[pure["lin_p"] != pure["lin_q"]]
    if len(same_lg) >= 20 and len(diff_lg) >= 20:
        d_lg = same_lg["r_b3"].mean() - diff_lg["r_b3"].mean()
        _, p_lg = stats.ttest_ind(same_lg["r_b3"], diff_lg["r_b3"], equal_var=False)
        print(
            f"  --> Pure single-lineage pairs (2-10 kb): SAME lineage={same_lg['r_b3'].mean():+.4f} (n={len(same_lg):4d}) "
            f"vs DIFF lineage={diff_lg['r_b3'].mean():+.4f} (n={len(diff_lg):4d}), gap={d_lg:+.4f} (p={p_lg:.2e})"
        )
        # Per-lineage breakdown for same-lineage pairs!
        for lg, grp in same_lg.groupby("lin_p"):
            if len(grp) >= 25:
                print(f"      same-{lg:<18s} (n={len(grp):4d}): r_b3={grp['r_b3'].mean():+.4f}, r_open={grp['r_open_b3'].mean():+.4f}, med pi={0.5*(grp['pi_p']+grp['pi_q']).median():.3f}")

# Re-render clean figure with n_sets >= 2 (100% excluded from b_m)!
# Recompute NNLS weights quickly for Panel C
nnls_weights = {}
for sample in ("002_3", "002_1"):
    sub_e = elems_all[(elems_all["sample"] == sample) & elems_all["pi_mix_50"].notna()]
    is_val = sub_e["chrom"].isin(("chr8", "chr20")).to_numpy()
    bm = sub_e["bitmask"].to_numpy(dtype=np.uint32)
    X_int = np.column_stack([np.ones(len(sub_e))] + [((bm >> np.uint32(k)) & np.uint32(1)).astype(np.float64) for k in range(28)])
    w_trn, _ = optimize.nnls(X_int[~is_val], sub_e["pi_mix_50"].to_numpy(dtype=np.float64)[~is_val])
    nnls_weights[sample] = w_trn[1:]

fig, axes = plt.subplots(2, 2, figsize=(12.2, 9.6), dpi=150)
fig.suptitle(
    "Cardioid Day-3.5 Fiber-seq: Cell-Type ($c_{cell}$) Co-Accessibility via 28 $Ci_*$ Cluster BEDs (19 Autosomes, $n_{sets} \\geq 2$)",
    fontsize=12.0,
    fontweight="bold",
    y=0.985,
)

# Panel A: Clean n_sets >= 2 Jaccard bins (2-10 kb)
ax = axes[0, 0]
bins_labels = ["Disjoint\n(J=0)", "Low\n(0<J<.35)", "Mid\n(.35≤J<.7)", "High\n(J≥.7)", "Lin-Const\n(2..8×≥20)", "Const.\n(≥20×≥20)"]
x_pos = np.arange(len(bins_labels))
width = 0.36
for s_idx, (sample, col) in enumerate([("002_3", "#1f77b4"), ("002_1", "#d62728")]):
    p210 = pairs_all[
        (pairs_all["sample"] == sample)
        & (pairs_all["n_sets_p"] >= 2)
        & (pairs_all["n_sets_q"] >= 2)
        & pairs_all["distance"].between(2000, 10000)
        & pairs_all["r_b3"].notna()
    ]
    ll = p210[p210["ptype"] == 0]
    cc = p210[p210["ptype"] == 1]
    lc = p210[p210["ptype"] == 2]
    groups = [
        ll[ll["jaccard"] == 0]["r_b3"],
        ll[(ll["jaccard"] > 0) & (ll["jaccard"] < 0.35)]["r_b3"],
        ll[(ll["jaccard"] >= 0.35) & (ll["jaccard"] < 0.70)]["r_b3"],
        ll[ll["jaccard"] >= 0.70]["r_b3"],
        lc["r_b3"],
        cc["r_b3"],
    ]
    means = [g.mean() for g in groups]
    cis = [1.96 * g.std() / math.sqrt(max(len(g), 1)) for g in groups]
    ax.bar(x_pos + (s_idx - 0.5) * width, means, width=width, yerr=cis, capsize=3, color=col, alpha=0.84, label=sample)
ax.axhline(0, color="k", lw=0.8)
ax.set_xticks(x_pos)
ax.set_xticklabels(bins_labels, fontsize=8.3)
ax.set_ylabel("Mean Fiber-seq pair $r$ (cubic $b_m$ removed)")
ax.set_title("A. Co-accessibility (2–10 kb) by cluster overlap ($n_{sets} \\geq 2$)")
ax.legend(fontsize=8.5)
ax.grid(alpha=0.25, axis="y")

# Panel B: Clean distance decay (n_sets 2..8, pi>=0.05)
ax = axes[0, 1]
bands = [(1000, 2000, 1.5), (2000, 5000, 3.5), (5000, 10000, 7.5)]
p_0023 = pairs_all[
    (pairs_all["sample"] == "002_3")
    & (pairs_all["n_sets_p"] >= 2)
    & (pairs_all["n_sets_q"] >= 2)
    & pairs_all["r_b3"].notna()
]
ll_p5 = p_0023[(p_0023["ptype"] == 0) & (p_0023["pi_p"] >= 0.05) & (p_0023["pi_q"] >= 0.05)]
con_p = p_0023[p_0023["ptype"] == 1]
for lbl, sub_df, fmt, col in [
    ("Constitutive ($n_{sets} \\geq 20$)", con_p, "s--", "#2ca02c"),
    ("Same-lineage (2..8, J ≥ 0.5)", ll_p5[ll_p5["jaccard"] >= 0.5], "o-", "#d62728"),
    ("Disjoint-lineage (2..8, J = 0)", ll_p5[ll_p5["jaccard"] == 0], "^-", "#1f77b4"),
]:
    xs, ys, errs = [], [], []
    for d0, d1, xm in bands:
        g = sub_df[(sub_df["distance"] >= d0) & (sub_df["distance"] < d1)]["r_b3"]
        if len(g) >= 15:
            xs.append(xm)
            ys.append(g.mean())
            errs.append(1.96 * g.std() / math.sqrt(len(g)))
    ax.errorbar(xs, ys, yerr=errs, fmt=fmt, color=col, lw=1.9, ms=5.8, capsize=3, label=lbl)
ax.axhline(0, color="k", lw=0.8, ls=":")
ax.set_xlabel("Genomic separation (kb)")
ax.set_ylabel("Mean Fiber-seq pair $r$ (cubic $b_m$ removed, 002_3)")
ax.set_title("B. Distance decay: cell-type gap vs cis decay")
ax.legend(fontsize=8, loc="upper right")
ax.grid(alpha=0.25)

# Panel C: Day-3.5 NNLS cluster weights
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

# Panel D: Read-level lineage-CRE coverage & openness
ax = axes[1, 1]
a3 = audit_df[audit_df["sample"] == "002_3"].sum(numeric_only=True)
a1 = audit_df[audit_df["sample"] == "002_1"].sum(numeric_only=True)
cats = ["Covers ≥1\nlin (2..8)", "Covers ≥2\nlin (2..8)", "Open ≥1\nlin (2..8)", "Open ≥2\nlin (2..8)", "Open ≥1\nconst (≥20)"]
keys = ["cov_lin28_ge1", "cov_lin28_ge2", "open_lin28_ge1", "open_lin28_ge2", "open_con20_ge1"]
v3 = [100 * a3[k] / a3["n_long_mols"] for k in keys]
v1 = [100 * a1[k] / a1["n_long_mols"] for k in keys]
xp = np.arange(len(cats))
ax.bar(xp - 0.18, v3, width=0.36, color="#1f77b4", alpha=0.85, label="002_3 (father)")
ax.bar(xp + 0.18, v1, width=0.36, color="#d62728", alpha=0.85, label="002_1 (proband)")
for i, (x3, x1) in enumerate(zip(v3, v1)):
    ax.text(i - 0.18, x3 + 0.9, f"{x3:.1f}%", ha="center", va="bottom", fontsize=7.5)
    ax.text(i + 0.18, x1 + 0.9, f"{x1:.1f}%", ha="center", va="bottom", fontsize=7.5)
ax.set_xticks(xp)
ax.set_xticklabels(cats, fontsize=8.3)
ax.set_ylim(0, max(max(v3), max(v1)) + 11)
ax.set_ylabel("% of ≥8 kb Fiber-seq molecules")
ax.set_title("D. Read-level lineage-CRE coverage & openness ($n_{sets}$ 2..8)")
ax.legend(fontsize=8)
ax.grid(alpha=0.25, axis="y")

plt.tight_layout(rect=[0, 0, 1, 0.965])
fig.savefig(OUT_DIR / "cardioid_cellstate_coaccessibility.png")
fig.savefig(OUT_DIR / "cardioid_cellstate_coaccessibility.pdf")
plt.close(fig)
print(f"\nUpdated {OUT_DIR / 'cardioid_cellstate_coaccessibility.png'}")
