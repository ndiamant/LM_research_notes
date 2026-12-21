---
title: "Relationship between scATAC and b_m-controlled Fiber-seq accessibility (GM12878 val chroms: element Sp=0.807, Pr=0.867; non-linear global b_m lifts pair agreement to Sp=0.134 / disatt. 0.60 while local flank level removes real neighboring-CRE biology) and cardioid day-3.5 cell-type co-accessibility via 28 Ci_* cluster BEDs (19 autosomes: flat +0.06–0.07 Same−Disjoint c_cell gap out to 10 kb, OR=4.6–4.9 for J≥0.7, endoderm r_open=0.22–0.23, but only 5–10% of ≥8 kb reads carry an open lineage CRE); conceptual note on 5mCpG cell-type conditioning"
date: 2026-12-20
project: smfnet
agent: Antigravity
status: draft
sources:
  - Prior note: projects/smfnet/2026-11-18/long-range-external-validation-scatac.md
  - Prior note: projects/smfnet/2026-12-19/cardioid-ci-regions-and-scratch-training.md
  - Prior note: projects/cardioid/2026-12-18/cardioid-peak-sets-structure-and-fiberseq-match.md
  - GM12878 scATAC pileups (±250 bp, 7 runs, 24,045 cells): $SCRATCH/smfnet_figwig/long_range/scatac/pileup_hw250/
  - GM12878 Fiber-seq figwigs & efficiency: $SCRATCH/fiberseq/GM12878/{figwig,efficiency}/; /scratch/groups/btrippe/ndiamant/fiberseq/GM12878/candidates.bed
  - Cardioid day-3.5 Fiber-seq figwigs & pooled efficiency: $SCRATCH/fiberseq/{002_3,002_1}/figwig/, $SCRATCH/fiberseq/cardioid_pooled_eff/{002_3,002_1}/
  - Cardioid 28 Ci_* cluster peaks & consensus: $SCRATCH/cardioid_peaks/peaks/Ci_*_peaks_bpnet.narrowPeak, $SCRATCH/smfnet_condition/cardioid/ci_consensus_500bp.bed
  - Outputs on $SCRATCH: $SCRATCH/smfnet_figwig/long_range/scatac/scatac_vs_bm_fiberseq_density.{png,pdf}, $SCRATCH/smfnet_condition/cardioid_cellstate_eval/
  - Scripts archived in scatac-vs-fiberseq-accessibility-and-cardioid-cellstate-coupling/scripts/
tags: [smfnet, fiberseq, scatac, labelling-efficiency, co-accessibility, cardioid, cell-state, 5mcpg, long-range, evaluation]
---

# Summary

Investigated two linked questions: (1) how scATAC accessibility relates to Fiber-seq accessibility once per-molecule labelling efficiency `b_m` is removed (both per-element and per-pair, and whether `b_m` should stay global or be made local), and (2) whether Fiber-seq molecules carry durable cell-type (`c_cell`) co-accessibility that could link distal reads from similar cells, tested directly on day-3.5 cardioid Fiber-seq (`002_3` father, `002_1` proband) across all 19 non-test autosomes using only the 28 `Ci_*` control cluster peak BEDs.

Four main findings:

1. **GM12878 element-level scATAC vs `b_m`-controlled Fiber-seq (`chr8 + chr20`, `5,772` active cCREs, `±250 bp`):**
   - Both assays have near-ceiling marginal split-half reliability (`scATAC 0.9997 / 0.9989`; `Fiber-seq p(b_m=0) 0.988 / 0.985`).
   - Deconvolving Fiber-seq into a `b_m`-adjusted 2-component open-molecule fraction `π_e` lifts rank agreement from `Sp = 0.772` (raw mean) to **`Sp = 0.807`** (and `open_bm_35` reaches **`Pr = 0.867`** with linear scATAC insertions/cell), linearizing most of the relationship at `~0.5–0.7` scATAC insertions/cell per open chromosome fraction (`~0.3` cuts per open haploid copy; promoters bend higher at `π_e > 0.7`).
   - Within CREs, `b_m` explains ~35% of within-element molecule variance, but its marginal logit slope is **strictly `< 1`** (median `β_e = 0.742`, dropping from `0.846` in Q1 to `0.613` in Q5) because an element is a two-state mixture of closed (`p = 0.091` at `b_m = 0`) and open chromosomes.
   - Remaining assay divergence (`R²` on `log scATAC` rises `0.580 → 0.735` adding `π_e`, `sd_bio`, NDR `±100/±250` shape, GC/A-T density, and ENCODE cCRE class) is driven strongly by **within-class GC / A-T density bias** (`Sp(resid, called_AT) = +0.28` to `+0.56` inside every cCRE class) and **element geometry** (`CTCF-only` has the sharpest NDR and lowest active `scATAC / π_e = 0.436`, vs `0.63–0.72` for enhancers/promoters).
2. **`b_m` should stay global (molecule-wide), removed *non-linearly* — `cre_pairs.py`'s local `level` removed real neighboring-CRE biology:**
   - `molecule_efficiency.py` already masks `±500 bp` around all IDR ATAC peaks and active cCREs when fitting `b_m`.
   - On GM12878 `3,366` val pairs (`±250 bp`), removing **global `b_m` cubically (`b_poly3`, no `level`)** jumps agreement with scATAC from `0.099` (linear `b_m`) to **`Sp = 0.134` (`Pr = 0.165`, disattenuated `Sp = 0.60`)**, beating the existing linear `level + b_m` metric (`0.121`) even after strictly controlling for marginal openness and distance (`0.075` vs `0.061`).
   - Adding a local *pure-background* rate on top of cubic global `b_m` adds nothing (`Sp = 0.131`, delta `p = 0.61`), while adding `cre_pairs.py`'s local `level` (which only masked `±300 bp` around `p, q` and left *other* nearby cCREs unmasked) removes a component that correlates **positively** with scATAC (`Sp = +0.057, p = 9.8e-4`; other-CRE part `Sp = +0.041, p = 0.017`).
   - Fixed-slope logit subtraction `y - σ(a_e + 1·b_m)` is a trap: because `β_e < 1` in open CREs, it over-subtracts `b_m` in proportion to openness (`Sp = +0.424` with `(1-β_p)(1-β_q)`) and drops to worst (`0.056`) once openness is controlled.
3. **Cardioid day-3.5 Fiber-seq (`19` non-test autosomes, `002_3` & `002_1`, `28 Ci_*` cluster BEDs) proves strong, distance-independent cell-type `c_cell` — but read-level sparsity is the bottleneck:**
   - Clean lineage-specific pairs (`2 ≤ n_sets ≤ 8`, 100% excluded from `pooled_efficiency.py`'s `b_m` fit via `ci_n2.bed`; `81,106` pairs at `2–10 kb`) show a steep monotonic rise in cubic-`b_m`-controlled co-accessibility by cluster overlap: from `r_b3 = +0.050 / +0.043` (`J = 0`, disjoint) to **`+0.100 / +0.136`** (`J ≥ 0.70`, `r_open = +0.149 / +0.120`, **`3.1–3.3×` lift, `OR = 4.6–4.9`**). Matched OLS controlling distance, `p(b_m=0)`, `π_e`, and `n_sets`: **`Δr_b3 = +0.073` (`p = 1.1e-32`)** in `002_3` and **`+0.093` (`p = 4.9e-45`)** in `002_1`.
   - The `Same (J ≥ 0.5) − Disjoint (J = 0)` gap stays **flat out to `5–10 kb`** (`+0.057 ± 0.024` in `002_3`, `p = 5.7e-6`; `+0.066 ± 0.026` in `002_1`, `p = 1.1e-6`), and pure same-endoderm pairs (`Ci_19/21/26`) reach **`r_b3 = +0.160 / +0.189`, `r_open = +0.221 / +0.234`**. Thus **Fiber-seq and scATAC do NOT operate on incompatible timescales for cell-type state**; GM12878 pairing was weak mainly because GM12878 is clonal with tiny `c_cell`.
   - **Coverage bottleneck:** across `16.4M` `≥8 kb` cardioid molecules, `52–55%` overlap `≥1` lineage peak (`2 ≤ n_sets ≤ 8`), but **only `5.4%` (`002_3`) to `7.4%` (`002_1`)** have **`≥1` open** lineage peak (`7.4–10.2%` including `n_sets = 1`), and `0.4–0.7%` have `≥2` open.
4. **Conceptual direction — endogenous 5mCpG (`C+m?`, already in the PacBio `jasmine` BAMs) for cell-type-consistent long-range generation:**
   - Conditioning SMFNet on a per-read cell-type posterior `z_m = P(k | 5mCpG_m, m6A_m, b_m)` (with uncertainty/dropout on uninformative reads) could generate globally cell-type-consistent 1 Mb chromatin (`∑_k π_k P(X_A, X_B | k)`) without literally stitching reads, while preserving cis `c_mol` coupling within 8–16 kb windows — though it cannot learn within-cell-type distal cis coupling (`Cov(X_A, X_B | k)`) beyond read length, and day-3.5 iPSCs likely exhibit a demethylation lag compared to primary/mature tissues.

![GM12878 scATAC vs b_m-controlled Fiber-seq density scatter](scatac-vs-fiberseq-accessibility-and-cardioid-cellstate-coupling/scatac_vs_bm_fiberseq_density.png)

*GM12878 `chr8 + chr20` (`±250 bp`): element-level `b_m`-controlled Fiber-seq (`p(b_m=0)` and 2-component open-molecule fraction `π_e`) tracks scATAC tightly (`Sp = 0.778–0.807`, `Pr = 0.809–0.834`, ~`0.60` cuts/cell per open chromosome), while pair-level co-accessibility (`2–15 kb`, cubic global `b_m` removed) is noisy per pair (`Sp = 0.134`, disattenuated `0.60`) due to low `c_cell` in clonal GM12878 and capture sparsity.*

![Cardioid day-3.5 cell-type co-accessibility via 28 Ci_* BEDs](scatac-vs-fiberseq-accessibility-and-cardioid-cellstate-coupling/cardioid_cellstate_coaccessibility.png)

*Cardioid day-3.5 Fiber-seq across 19 non-test autosomes (`n_sets >= 2`): same-cluster lineage pairs show a steep monotonic rise in `b_m`-controlled co-accessibility (A) whose `Same − Disjoint` gap stays flat out to `5–10 kb` (B), confirming strong `c_cell` across diverse day-3.5 lineages (C), while only `5.4–7.4%` of `≥8 kb` molecules carry `≥1` open lineage peak (D).*

# Key Points

- **GM12878 element-level accessibility (`chr8 + chr20`, `5,772` active cCREs, `±250 bp`):**
  - Within-element `b_m` explains `34.9%` (linear) / `37.7%` (quadratic) of molecule variance; free logit slope `β_e` drops with openness (`Q1: 0.846` → `Q5: 0.613`, median `0.742`).
  - Correlations with scATAC mean insertions/cell: raw `fs_mean` `Sp 0.772 / Pr 0.826`; `p(b_m=0)` `0.778 / 0.835`; `y - bg_rate` `0.794 / 0.849`; `pi_mix_50` **`0.807`** `/ 0.809`; `open_bm_35` `0.792 /` **`0.867`**.
  - Pure sequence/GC residual within every ENCODE cCRE class: `Spearman(log scATAC | FS, called_AT)` = `+0.564` (`PLS`), `+0.520` (`CTCF-only`), `+0.402` (`pELS`), `+0.281` (`dELS`), `+0.345` (`Low-DNase`), pointing to Hia5 GC-context bias + Tn5/PCR GC bias.
- **GM12878 pair-level `b_m` removal (`3,366` val pairs, `±250 bp`):**

  | Covariate set removed | Mean `r` | SH reliab. | `Sp(scATAC)` | `Pr(scATAC)` | Disatt. `Sp` | Partial `Sp \| open+dist` |
  | --- | ---: | ---: | ---: | ---: | ---: | ---: |
  | `raw` | `+0.399` | `0.249` | `0.033` | `0.051` | `0.13` | `0.040` |
  | `b_lin` (linear global `b_m`) | `+0.102` | `0.181` | `0.099` | `0.129` | `0.45` | `0.066` |
  | **`b_poly3` (cubic global `b_m`)** | `+0.074` | `0.187` | **`0.134`** | **`0.165`** | **`0.60`** | **`0.075`** |
  | `b_logit_free` (`y - σ(a + β·b_m)`) | `+0.079` | `0.214` | **`0.137`** | **`0.170`** | `0.57` | `0.071` |
  | `b_logit1` (`y - σ(a + 1·b_m)`) *(biased)* | `+0.135` | `0.277` | `0.149` | `0.180` | `0.55` | `0.056` |
  | `local_bg3_only` (pure-BG flank) | `+0.074` | `0.186` | `0.127` | `0.156` | — | `0.067` |
  | `global_b3 + local_bg` | `+0.064` | `0.197` | `0.131` | `0.162` | — | `0.071` |
  | `lb_lin` (existing `cre_pairs.py`) | `+0.046` | `0.213` | `0.121` | `0.157` | `0.51` | `0.061` |

  - Scaling `b_poly3` by scATAC capture attenuation `√(d_p d_q)` lifts agreement to `Sp = 0.177, Pr = 0.234`. Still, the observed disattenuated slope `r_scATAC / r_FS ≈ 0.058` is `~3–6×` below a naive single-binary-state capture prediction (`0.18–0.37` at `λ ≈ 0.30` cuts/open copy), reflecting off-peak scATAC noise and residual local Fiber-seq variation in homogeneous GM12878.
- **Cardioid day-3.5 cell-type co-accessibility (`19` non-test autosomes; test `chr1, chr3, chr6` held out):**
  - **Methodological catch:** `pooled_efficiency.py` masked `ci_n2.bed` (`n_sets >= 2`), leaving `n_sets = 1` singletons inside the `b_m` fit; `(1,1)` exact-match pairs therefore show a mechanical `-0.034 / -0.022` negative conditioning bias. Restricting to `n_sets >= 2` (100% excluded from `b_m`) removes it cleanly.
  - **Clean `2 ≤ n_sets ≤ 8` pairs (`2–10 kb`, `42,547` in `002_3`, `38,559` in `002_1`):**
    - `J = 0`: `r_b3 = +0.050 / +0.043` (`OR = 2.12 / 1.89`)
    - `0 < J < 0.35`: `+0.065 / +0.060` (`OR = 2.38 / 2.21`)
    - `0.35 ≤ J < 0.70`: `+0.086 / +0.090` (`OR = 2.85 / 2.89`)
    - `J ≥ 0.70`: **`+0.100 / +0.136`** (`r_open = +0.149 / +0.120`, `3.30× / 3.06×` lift, **`OR = 4.88 / 4.64`**)
    - Pure same-endoderm (`Ci_19/21/26`): **`r_b3 = +0.160 / +0.189`**, **`r_open = +0.221 / +0.234`** (`n = 80 / 69`).
  - **Flat distance plateau (`pi >= 0.05`, `Same J ≥ 0.5 − Disjoint J = 0`):** `002_3`: `+0.078` (`1–2 kb`), `+0.066` (`2–5 kb`), `+0.057` (`5–10 kb`, `p = 5.7e-6`); `002_1`: `+0.093`, `+0.074`, `+0.066` (`p = 1.1e-6`).
  - **Day-3.5 NNLS composition (val `R² = 0.55 / 0.57`, `Sp = 0.58 / 0.60`):** pre-cardiac mesoderm `22–24%`, pacemaker/early CM `14–17%`, mesendoderm `12–14%`, endoderm `10–12%`, epicardial/mesenchymal `11–13%`, pluripotent `9–11%`, ectoderm `7–8%`, vCM `8%`, endothelial `1–2%`.
  - **Read-level sparsity (`16.4M` `≥8 kb` molecules):** `51.7% / 55.3%` overlap `≥1` lineage peak (`2 ≤ n_sets ≤ 8`), but only **`5.35% / 7.40%`** have `≥1` open lineage peak (`7.37% / 10.24%` including `n_sets = 1`), and **`0.40% / 0.68%`** have `≥2` open (`0.69% / 1.21%` including `n_sets = 1`).

# Details

## GM12878 scATAC vs Fiber-seq methodology
[`scatac_vs_fiberseq.py`](scatac-vs-fiberseq-accessibility-and-cardioid-cellstate-coupling/scripts/scatac_vs_fiberseq.py) aggregates all 7 GM12878 scATAC runs (`24,045` cells, respecting `missing` columns for lifted hg19 runs) across `5,775` active `chr8 + chr20` cCREs (`5,772` with `≥20` valid Fiber-seq molecules covering `±250 bp` with `≥20` A/T calls) and computes:
- `p_b0_fix1`: MLE of `σ(a_e)` in `logit(p_m) = a_e + b_m` (binomial likelihood on `(k_m, n_m)`).
- `a_free, beta_b`: free-slope logistic MLE `logit(p_m) = a_e + β_e b_m`.
- `pi_mix_50`: EM open-molecule fraction under `π_e Bin(n_m, σ(0 + b_m)) + (1 - π_e) Bin(n_m, σ(a_closed + b_m))`, where `a_closed = -2.301` (`p = 0.0911` at `b_m = 0`) is estimated from `lanes.background_rate`.
- `open_bm_35`: fraction of molecules exceeding the `b_m`-shifted threshold `σ(logit(0.35) + b_m)`.
- Pair-level co-accessibility on the `3,366` val pairs from `scatac_pairs.tsv` comparing linear vs cubic `b_m`, fixed-slope vs free-slope logit residuals, and `level + b_m`.

[`followup_scatac_fs.py`](scatac-vs-fiberseq-accessibility-and-cardioid-cellstate-coupling/scripts/followup_scatac_fs.py) decomposes `log(scATAC)` residuals across ENCODE cCRE classes, GC/A-T count, and `±100/±250 bp` NDR sharpness, and computes rank partial correlations of Fiber-seq pair variants with `scatac_r` controlling for `[log d_p, log d_q, log d_p·log d_q, p_b0_p, p_b0_q, √(d_p d_q), log(distance)]`.

[`check_local_bm.py`](scatac-vs-fiberseq-accessibility-and-cardioid-cellstate-coupling/scripts/check_local_bm.py) separates `global_b3` from `local_bg` (flank `[p - 4 kb, q + 4 kb]` excluding *all* active cCREs `±500 bp`) and `local_all` (excluding only `p, q ±300 bp`), showing:
- Removed by local pure-BG (`global_b3 - (b3 + local_bg)`): `mean = +0.0101`, `Sp(scATAC) = +0.0089 (p = 0.61)`.
- Removed by other nearby cCREs (`(b3 + local_bg) - (b3 + local_all)`): `mean = +0.0187`, `Sp(scATAC) = +0.0411 (p = 0.017)`.
- On fixed 16 kb `chr20` windows (`≥35` spanning molecules), raw 4 kb pure-background chunks correlate nearly equally at 4 kb (`+0.823`) and 12 kb (`+0.796`), with no positive excess local correlation after cubic global `b_m`.

[`make_density_scatter.py`](scatac-vs-fiberseq-accessibility-and-cardioid-cellstate-coupling/scripts/make_density_scatter.py) renders the 2×2 smoothed-2D-histogram density-colored scatter plot (`viridis`, log-scaled density, densest points on top) saved to `$SCRATCH/smfnet_figwig/long_range/scatac/scatac_vs_bm_fiberseq_density.{png,pdf}`.

## Cardioid 19-autosome cell-state analysis
[`cardioid_cellstate_c_cell.py`](scatac-vs-fiberseq-accessibility-and-cardioid-cellstate-coupling/scripts/cardioid_cellstate_c_cell.py) maps all `378,505` `ci_consensus_500bp.bed` elements on the 19 non-test autosomes (`chr2, 4, 5, 7–22`, asserting `chr1, chr3, chr6` excluded) to their 28-bit `Ci_*` membership masks (`±250 bp` around summits, skipping the corrupt `Ci_2` record). Using sequential 256 kb chunk reads of `002_3` and `002_1` figwigs with pooled-scale `b_m` (`$SCRATCH/fiberseq/cardioid_pooled_eff/{002_3,002_1}`) and fast lane-indexed `±150 bp` core sums (asserted exact against `MoleculeLanes.calls`), it extracts `757,010` element-sample rows, `424,847` pair-sample rows (`1–12 kb`, `≥30` shared molecules), and read-level lineage-CRE coverage across all `16,422,124` `≥8 kb` molecules (`456 s` on 6 CPU workers).

[`verify_clean_cardioid_pairs.py`](scatac-vs-fiberseq-accessibility-and-cardioid-cellstate-coupling/scripts/verify_clean_cardioid_pairs.py) diagnoses the `n_sets = 1` `b_m`-inclusion artifact (`J = 1.0` & `n_sets = (1,1)`: `r_b3 = -0.0335 / -0.0223` vs `J = 1.0` & `n_sets >= 2`: `+0.0697 / +0.1545`), runs the clean `n_sets >= 2` Jaccard staircase, matched OLS, distance-decay, and pure-lineage breakdowns, and renders `$SCRATCH/smfnet_condition/cardioid_cellstate_eval/cardioid_cellstate_coaccessibility.{png,pdf}`.

Note on naive binary leave-one-CRE-out LL in `cardioid_cellstate_c_cell.py`: using fixed synthetic likelihoods (`p_in = 0.45, p_out = 0.015`) gave negative overall delta LL (`-1.25 / -1.64 mnats/mol`) because those uncalibrated likelihoods over-predicted log-odds shifts (`q_hat_1` too extreme), even though the observed conditional lift separated cleanly (`Model SAME`: `1.81× / 1.98×` vs `Model DIFF`: `1.63× / 1.58×`, before filtering `n_sets = 1`). Any quantitative read classifier should fit calibrated cluster open rates empirically rather than hardcoding `(0.45, 0.015)`.

## Conceptual analysis: endogenous 5mCpG (`C+m?`) for cell-type assignment
Discussed using endogenous 5mCpG (already called by `jasmine` alongside `A+a`/`T-a` in the `002_1`/`002_3` PacBio HiFi BAMs) to assign Fiber-seq reads to cell-type clusters for super-long-range generation:
- **Why it helps sparsity:** ~100–200 CpGs per 12 kb read, wider lineage DMRs (1–5+ kb), both methylated and unmethylated states informative, and mitotically stable timescale.
- **Exact scope (decomposing $P(X_A, X_B) = \sum_k \pi_k P(X_A, X_B \mid k)$):** conditioning SMFNet on a per-read soft cell-type posterior `z_m = P(k | 5mCpG_m, m6A_m, b_m)` (with dropout/uncertainty on uninformative intergenic reads) lets a long-range sampler generate globally cell-type-consistent 1 Mb chromatin without literally stitching reads, while single-molecule Fiber-seq supplies cis `c_mol` coupling within 8–16 kb windows. However, it **cannot** join Fiber-seq-specific within-cell-type cis coupling (`Cov(X_A, X_B | k)`) beyond a single molecule's length, nor fast sub-cluster states.
- **Cardioid caveat (speculative/biologically expected):** active/passive DNA demethylation lags chromatin opening by several divisions, so day-3.5 iPSC differentiation will likely have weaker 5mCpG DMRs than mature/primary tissues (adult heart, PBMCs, brain, or day-10+ organoids); a joint `5mCpG + m6A` posterior is preferable.

## Commands and provenance

All commands ran via the shared pixi environment (`--manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml`, `PYTHONPATH=$HOME/repos/SMFNet_unet_figwig/src`, `CONDA_OVERRIDE_CUDA=12.0`, `PIXI_CACHE_DIR=$SCRATCH/pixi-cache`):

```bash
PIXI="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
S=projects/smfnet/2026-12-20/scatac-vs-fiberseq-accessibility-and-cardioid-cellstate-coupling/scripts

# 1. GM12878 scATAC vs b_m-controlled Fiber-seq (chr8 + chr20, +-250 bp)
$PIXI python $S/scatac_vs_fiberseq.py
$PIXI python $S/followup_scatac_fs.py
$PIXI python $S/check_local_bm.py
$PIXI python $S/make_density_scatter.py   # -> $SCRATCH/smfnet_figwig/long_range/scatac/scatac_vs_bm_fiberseq_density.{png,pdf}

# 2. Cardioid day-3.5 cell-type co-accessibility (19 non-test autosomes, 6 workers, ~7.5 min)
$PIXI python $S/cardioid_cellstate_c_cell.py
$PIXI python $S/verify_clean_cardioid_pairs.py  # -> $SCRATCH/smfnet_condition/cardioid_cellstate_eval/cardioid_cellstate_coaccessibility.{png,pdf}
```

Both embedded PNG figures were quantized to 256 colors with Pillow (`162.4 KB` and `103.1 KB`).

# Related Notes

- [External validation of long-range coupling with scATAC](../2026-11-18/long-range-external-validation-scatac.md): source of the 7-run GM12878 scATAC pileups, `scatac_pairs.tsv`, and the open question on non-linear `b_m` removal answered here.
- [Long-range evaluation suite for 16 kb models](../2026-11-16/long-range-evaluation-suite.md): defines `cre_pairs.py`'s `level + efficiency` partial `r` whose `level` masking quirk and linear `b_m` limitation are diagnosed here.
- [Revised cardioid Ci regions and 100-epoch conditional training launch](../2026-12-19/cardioid-ci-regions-and-scratch-training.md): source of `ci_consensus_500bp.bed`, the `ci_n2.bed` exclusion mask explaining the `n_sets = 1` artifact, and the `ci_n10.bed` training active set.
- [Enzyme-controlled differential benchmark and epoch-97 conditional eval](../2026-12-19/cardioid-diff-benchmark-and-cond-eval.md): source of `pooled_efficiency.py` and the `002_1` vs `002_3` cluster shift reproduced in the NNLS weights here.
- [Cardioid peak sets structure and Fiber-seq match](../../cardioid/2026-12-18/cardioid-peak-sets-structure-and-fiberseq-match.md): source of the 28 `Ci_*` peak sets and inferred lineage-group map used in the pure-lineage breakdown.
- [Health-status conditional SMFNet setup](../2026-12-16/health-status-conditional-fiberseq-setup.md): documents `jasmine` `MM:Z:A+a.;C+m?;T-a.` tags in the `002_1`/`002_3` BAMs relevant to the 5mCpG cell-type idea.

# Open Questions

- **Does non-linear `b_m` (`b_poly3`) eliminate the `no-b_m` models' Fiber-seq lead on GM12878?** Re-scoring the 6 GM12878 16 kb models against `r_b_poly3` (instead of linear `lb_lin`) would directly test the 2026-11-18 hypothesis.
- **Should `cre_pairs.py` switch from linear `level + b_m` to cubic global `b_m` (or mask all active cCREs out of `level`)?** Cubic global `b_m` is cleaner, simpler, and agrees better with scATAC (`0.134` vs `0.121`).
- **Cardioid 5mCpG feasibility litmus test:** on one chromosome of `002_3`/`002_1` BAMs, check whether `C+m?` methylation at lineage-specific `Ci_*` peaks shows bimodal molecule-to-molecule variance at day 3.5 and correlates with m6A openness at distal same-lineage peaks `2–10 kb` away (testing how severe the day-3.5 demethylation lag is).
- **Calibrated read-level cell-state classifier:** if training a cell-state-conditioned cardioid SMFNet, fit calibrated per-cluster open probabilities (or include `n_sets = 1` excluded from a re-fitted `b_m`) rather than hardcoding `(p_in, p_out)`.

# Sources

- GM12878 data: `$SCRATCH/smfnet_figwig/long_range/scatac/pileup_hw250/`, `$SCRATCH/smfnet_figwig/long_range/scatac/pairs_fs250_pileup_hw250_7runs_raw50/scatac_pairs.tsv`, `$SCRATCH/fiberseq/GM12878/{figwig,efficiency}/`, `/scratch/groups/btrippe/ndiamant/fiberseq/GM12878/candidates.bed`.
- Cardioid data: `$SCRATCH/cardioid_peaks/peaks/Ci_*_peaks_bpnet.narrowPeak`, `$SCRATCH/smfnet_condition/cardioid/ci_consensus_500bp.bed`, `$SCRATCH/fiberseq/{002_3,002_1}/figwig/`, `$SCRATCH/fiberseq/cardioid_pooled_eff/{002_3,002_1}/`.
- Code references: `SMFNet_unet_figwig/data_preparation/fiberseq/molecule_efficiency.py`, `SMFNet_unet_figwig/src/smf_net/evaluation/cre_pairs.py`, `SMFNet_unet_figwig/src/smf_net/figwig_data.py`.
- Archived scripts: [scripts/](scatac-vs-fiberseq-accessibility-and-cardioid-cellstate-coupling/scripts/).
- Scratch outputs (90-day purge risk): `$SCRATCH/smfnet_figwig/long_range/scatac/scatac_vs_bm_fiberseq_density.{png,pdf}`, `$SCRATCH/smfnet_condition/cardioid_cellstate_eval/{elements_19autosomes.pkl,pairs_19autosomes.pkl,read_audit_19autosomes.tsv,cardioid_cellstate_coaccessibility.png,cardioid_cellstate_coaccessibility.pdf}`.
