---
title: "Endogenous 5 bp TF motif footprints on held-out val chroms (chr8, chr20) for the 100-epoch conditional cardioid model (r = 0.91–0.999 across 9 day-3.5 JASPAR TFs), non-b_m quintile/motif contrast summary, 1–15 kb CRE-pair depth audit (2,987 pooled pairs at 1–10 kb, 0 at 10–15 kb), why contrastive flow matching is improper here, and next-step design (b_m conditioning + 1 Mb AlphaGenome features + 8 kb diffusion)"
date: 2026-12-19
project: smfnet
agent: Antigravity
status: draft
sources:
  - Prior note: projects/smfnet/2026-12-19/cardioid-diff-benchmark-and-cond-eval.md
  - Reference footprint pipeline: ~/repos/SMFNet/paper_analysis/prep/{motif_matrices,motif_aggregate}.py and figures/supp_fig4_motif_aggregate.py
  - JASPAR CORE vertebrate REST API (9 matrices saved in scripts/cardioid_motif_matrices.json)
  - Trained checkpoint: /scratch/users/diamant/smf_models/cardioid_002_cond_fiberseq_figwig_alphagenome_unet_attn_muon_ema_k9_dilated_ci_n10_scratch_floor85_100ep/epoch97-step104370.ckpt
  - Outputs: $SCRATCH/smfnet_condition/eval_v1/motif_footprints/{cardioid_motif_footprints_5bp.pdf,motif_footprints_5bp.tsv}
tags: [smfnet, fiberseq, cardioid, motif-footprints, jaspar, long-range, cre-pairs, contrastive-flow-matching, b_m-conditioning, alphagenome]
---

# Summary

Adapted the endogenous TF motif footprint pipeline from `~/repos/SMFNet/paper_analysis/` (`prep/motif_aggregate.py`, `figures/supp_fig4_motif_aggregate.py`) to Fiber-seq m6A (`5 bp` bins over `±200 bp` flanks) on held-out validation chromosomes (`chr8, chr20`) for 9 day-3.5 cardioid-relevant JASPAR motifs (`CTCF`, `NRF1`, `REST`, `GATA4`, `EOMES`, `TEAD4`, `FOXA2`, `TFAP2A`, `OCT4::SOX2`). Across `2,746` unique active val windows (`133–400` highest-scoring PWM regions per motif, `R = 64` sampled reads per condition from `epoch97-step104370.ckpt`), SMFNet reproduces the observed `b_m`-matched 5 bp footprint profiles at **Pearson `r = 0.910–0.999`** (`CTCF 0.999`, `REST 0.998`, `TFAP2A 0.985`, `GATA4 0.984`, `NRF1/FOXA2 0.983`, `OCT4::SOX2 0.979`, `TEAD4 0.951`, `EOMES 0.910`).

Also evaluated three strategic questions for the next iteration of the conditional cardioid model:

1. **Non-`b_m` father-vs-proband predictions of the current model:** almost all of the raw shift is the global m6A labelling gap (`−2.3 pp` at `w=1.0`, `−6.5 pp` at `CFG w=3.0`). After residualizing baseline accessibility and GC, quintiles of the model's `CFG w=3.0` `core − 1 kb excess` prediction separate observed `b_m`-matched `d_core` monotonically by `+0.72 pp` (`−0.81 pp` in `Q1` vs `−0.09 pp` in `Q5`, matched on baseline accessibility `~0.19` and GC `~0.48`), while lineage TF footprints themselves (`GATA4`, `EOMES`, `TEAD4`, `FOXA2`, `TFAP2A`, `OCT4::SOX2`) show no meaningful father-vs-proband difference in either observed or sampled reads (`±0.4 pp`).
2. **Long-range (`>1 kb`) CRE-pair power in `002_3`/`002_1`:** median read length is `11.5 kb` (father) and `13.2 kb` (proband), giving **`2,987` pooled `chr8+chr20` `ci_n10` CRE pairs with `≥50` spanning molecules at `1–10 kb`** (`828` at `1–2 kb`, `1,319` at `2–5 kb`, `840` at `5–10 kb`), but **`0` pairs at `10–15 kb`** (median 12 mols). Pooled coupling is well powered up to `~8 kb` (making an **8 kb diffusion window** the natural match to this dataset, rather than 16 kb); per-pair *differential* coupling is severely underpowered (`med 19–35` mols/condition at `2–10 kb`).
3. **Contrastive Flow Matching vs `b_m` conditioning:** Contrastive FM adds a repulsive term whose exact Bayes-optimal minimizer $v^*_{\text{CFM}} = v^* + \frac{\lambda}{1-\lambda}(v^* - \mathbb{E}[\tilde{u}])$ is **strictly improper** (permanently baking CFG-like extrapolation into the velocity field and distorting marginal distributions). Here it would primarily amplify the technical `0.098` vs `0.081` labelling gap; keeping a proper objective while **conditioning on pooled-scale `b_m`** (and adding **1 Mb frozen AlphaGenome features + 8 kb diffusion**) addresses the actual bottlenecks cleanly.

![Endogenous 5 bp TF motif footprints on chr8 and chr20](cardioid-motif-footprints-and-long-range-plan/cardioid_motif_footprints_5bp.png)

*Endogenous 5 bp motif footprints (relative to 1 kb region mean, `pp`) on held-out `chr8 + chr20` active windows: observed `b_m`-matched father/proband (solid + 95% region-bootstrap CI) vs epoch-97 SMFNet sampled reads (dashed); profile correlations `r = 0.91–1.00` across all 9 TFs.*

# Key Points

- **Endogenous 5 bp TF motif footprints (`chr8 + chr20`, `epoch97-step104370.ckpt`):**

  | Motif (JASPAR) | Role | `n` regions | Profile `r` (real vs SMFNet) | Central dip: real / SMFNet |
  | --- | --- | ---: | ---: | --- |
  | `CTCF` (`MA0139.2`, 15 bp) | Architectural | 400 | **0.999** | +27.8 / +30.8 pp |
  | `REST` (`MA0138.3`, 20 bp) | Repressor | 133 | **0.998** | +12.6 / +13.3 pp |
  | `NRF1` (`MA0506.3`, 12 bp) | Promoter | 208 | **0.983** | +8.1 / +8.8 pp |
  | `GATA4` (`MA0482.3`, 8 bp) | Pre-cardiac meso | 400 | **0.984** | +4.4 / +4.4 pp |
  | `EOMES` (`MA0800.2`, 9 bp) | Mesendoderm | 400 | **0.910** | +3.9 / +3.6 pp |
  | `TEAD4` (`MA0809.3`, 8 bp) | Mesoderm / YAP | 400 | **0.951** | +0.9 / +0.6 pp |
  | `FOXA2` (`MA0047.4`, 8 bp) | Endoderm | 400 | **0.983** | +7.2 / +6.9 pp* |
  | `TFAP2A` (`MA0872.1`, 13 bp) | Ectoderm (`Ci_28`) | 400 | **0.985** | −0.5 / +0.3 pp* |
  | `OCT4::SOX2` (`MA0142.1`, 15 bp) | Pluripotent | 257 | **0.979** | +8.0 / +8.7 pp* |

  *\*Caveat (inferred from flank shape and consensus sequence):* `FOXA2` (`TATTT`) and `OCT4::SOX2` (`ATGCAAAT`) have flat `±100 bp` flanks (rare/closed in bulk day-3.5 cardioids), so their 1-bin (`5 bp`) dip at `0 bp` is largely Hia5's low methylation bias on `AAA/TTT` contexts rather than deep TF occupancy; `TFAP2A` shows a real `~+5 pp` open hill topped by a 1-bin positive context spike at `0 bp`. `CTCF`, `REST`, `NRF1`, `GATA4`, and `TEAD4` show clear `±100 bp` chromatin opening hills (plus `±150 bp` nucleosome troughs on `CTCF`/`REST`).
- **Non-`b_m` predicted differences (current model, `chr8 + chr20` excl. 20q/8q domains, `n = 2,458`):**
  - Quintiles of residualized `CFG w = 3.0` `core − 1 kb excess` shift move observed `b_m`-matched `d_core` monotonically from `−0.81 pp` (`Q1`, father+) to `−0.09 pp` (`Q5`, proband+), matched on baseline core accessibility (`0.190` vs `0.188`) and GC (`0.478` vs `0.476`).
  - At motif centers (`|dist| ≤ 15 bp`, relative to region mean), `CTCF`/`REST`/`NRF1` show slightly deeper central protection in proband (`−1.0` to `−1.8 pp` real `b_m`-matched; `−1.5` to `−3.0 pp` SMFNet), while all 6 lineage TFs are flat within `±0.4 pp`.
- **Long-range CRE-pair depth (`chr8 + chr20`, `ci_n10.bed`):**

  | Distance band | Total pairs | Pooled `≥50` / `≥75` (med mols) | Each cond `≥25` / `≥40` / `≥50` (med f/p) |
  | --- | ---: | --- | --- |
  | 1–2 kb | 841 | **828** / 643 (med 87) | 792 / 411 / 93 (46 / 41) |
  | 2–5 kb | 1,474 | **1,319** / 588 (med 71) | 1,170 / 247 / 17 (37 / 33) |
  | 5–10 kb | 3,345 | **840** / 36 (med 39) | 536 / 5 / 0 (19 / 20) |
  | 10–15 kb | 3,319 | **0** / 0 (med 12) | 0 / 0 / 0 (5 / 7) |
  | 2–15 kb total | 8,137 | **2,159** / 624 (med 30) | 1,706 / 252 / 17 (14 / 15) |

  An **8 kb diffusion window** captures virtually all well-covered long-range CRE pairs in these BAMs (whereas 10–15 kb has `0` pairs ≥50).
- **Target next-model architecture (agreed with user):** proper (non-contrastive) diffusion/flow objective + **pooled-scale `b_m` conditioning** + **frozen 1 Mb AlphaGenome DNA features** + **8 kb SMF diffusion window**.

# Details

## Motif footprint method and outputs

[`motif_footprints_val.py`](cardioid-motif-footprints-and-long-range-plan/scripts/motif_footprints_val.py) scans the central `[200, 824)` of all `13,934` active validation windows (`chr8, chr20`) on both strands using log-odds PWMs (`pseudocount = 0.25`, uniform background) built from the 9 JASPAR CORE vertebrate matrices ([`cardioid_motif_matrices.json`](cardioid-motif-footprints-and-long-range-plan/scripts/cardioid_motif_matrices.json)). To keep regions independent for region-level bootstrapping and avoid palindromic double-counting, it retains the single highest-scoring hit per region above each motif's threshold (`0.90` for 12–15 bp motifs, `0.85` for 20 bp `REST`, `0.95` for 8–9 bp motifs) and takes up to `400` top-scoring regions per motif (`2,746` unique windows total).

For those `2,746` windows, it samples `R = 64` reads per condition (`cond=0` father, `cond=1` proband, `w = 1.0`, `32` steps) from `epoch97-step104370.ckpt` (`mean = 0.1624` father, `0.1396` proband) and loads real `002_3`/`002_1` reads (`b_m`-matched `0.1435` / `0.1392`; raw `0.1488` / `0.1293`). [`plot_motif_footprints.py`](cardioid-motif-footprints-and-long-range-plan/scripts/plot_motif_footprints.py) aggregates strand-oriented A/T site means in `5 bp` bins over `[-200, +200]` bp with 500 region-bootstrap resamples and writes a 3-page PDF (`$SCRATCH/smfnet_condition/eval_v1/motif_footprints/cardioid_motif_footprints_5bp.pdf`):
- Page 1: 3×3 overlay of relative-to-region accessibility (`pp`), Observed `b_m`-matched vs SMFNet.
- Page 2: 3×3 absolute m6A accessibility (`%`), raw observed, `b_m`-matched observed, and SMFNet (illustrating the ~2 pp global enzyme offset).
- Page 3: Supp. Fig. 4 style (Row 1 Observed `b_m`-matched, Row 2 SMFNet, shared y-axis per motif).

*(Bug note: `motif_footprints_val.py` hit a pandas `table.mode` method collision after saving `motif_footprints_5bp.tsv`; `plot_motif_footprints.py` uses `table["mode"]` and renders all figures cleanly from the saved TSV.)*

## Why Contrastive Flow Matching is improper

Adding a repulsive term $-\lambda \|v_\theta - \tilde{u}_t\|^2$ to conditional flow matching yields Bayes-optimal minimizer $v^*_{\text{CFM}}(x, t, c) = v^*(x, t, c) + \frac{\lambda}{1-\lambda}(v^*(x, t, c) - \mathbb{E}[\tilde{u}_t \mid x, t, c])$ (for $0 < \lambda < 1$, unbounded below for $\lambda \ge 1$). This permanently biases the velocity field and transported distribution away from $p_{\text{data}}(x \mid c)$ — mathematically equivalent to baking CFG extrapolation into training — whereas standard proper training with `condition_dropout` preserves an unbiased `w = 1.0` distribution while retaining tunable post-hoc CFG.

## Commands and provenance

```bash
# 1. Motif footprint sampling & aggregation (H100, job 56418060, ~3 min)
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH PIXI_CACHE_DIR=$SCRATCH/pixi-cache \
       CONDA_OVERRIDE_CUDA=12.0 PYTHONPATH=$HOME/repos/SMFNet_condition/src
PIXI="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
$PIXI python $SCRATCH/smfnet_condition/eval_v1/motif_footprints_val.py
$PIXI python $SCRATCH/smfnet_condition/eval_v1/plot_motif_footprints.py
```

Slurm standard val evaluation jobs (`56481686` `sample_val.sbatch` on `btrippe,hns`; `56481687` `metrics_val.sbatch` on `hns,normal,owners`) remain queued as of 2026-12-19 12:56 PST.

# Related Notes

- [Enzyme-controlled differential benchmark and epoch-97 conditional eval](cardioid-diff-benchmark-and-cond-eval.md): provides the `b_m`-matched validation benchmark and `2,500`-region sampled predictions analyzed in the quintile breakdown here.
- [Sampled CRE-pair coupling of 16 kb SMFNet models](../2026-12-10/cre-pair-long-range-gap.md) and [Long-range evaluation suite](../2026-11-16/long-range-evaluation-suite.md): establish the GM12878 3,515-pair benchmark and split-half ceilings compared against our `002_3`/`002_1` pair counts.
- [Additive emission head and debiased TF footprints](../2026-11-15/fiberseq-additive-emission-head.md): earlier context on Hia5 sequence-context bias at TF motif centers.

# Open Questions

- **Enzyme confirmation:** confirm with Josh Rico that `002_1`/`002_3` used Hia5 (standard Fiber-seq) rather than EcoGII, if a sequence-context prior table is later added alongside `b_m`.
- **Implementing the ultimate model (3 modular pieces):**
  1. Pooled-scale `b_m` conditioning in `figwig_data.py` + `cnn.py` (lifting the `efficiency_dir` + `condition_figwig_dirs` restriction and running `pooled_efficiency.py` genome-wide on all 24 chroms via Slurm).
  2. Frozen 1 Mb AlphaGenome DNA features (tiling hg38 with 1 Mb AlphaGenome trunk and feeding the center slice into the U-Net DNA conditioning, decoupling DNA context from SMF window length).
  3. 8 kb SMF diffusion window (`region_length ≈ 8,192–8,500`, `model_input_length = 8,192` + `min_read_fraction`, plus short-batch training so 1–2 kb fidelity stays sharp).
- **Personal phased DNA:** if collaborators want to score *cis*-acting long-range silencer variants (not just *trans*-acting condition effects), add VCF-substituted personal haplotype sequence support for the 1 Mb AlphaGenome encoder.

# Sources

- Reference pipeline: `~/repos/SMFNet/paper_analysis/prep/motif_matrices.py`, `prep/motif_aggregate.py`, `figures/supp_fig4_motif_aggregate.py`.
- Outputs on `$SCRATCH`: `$SCRATCH/smfnet_condition/eval_v1/motif_footprints/{cardioid_motif_footprints_5bp.pdf,cardioid_motif_footprints_5bp.png,motif_footprints_5bp.tsv}`.
- Scripts archived in [scripts/](cardioid-motif-footprints-and-long-range-plan/scripts/): `cardioid_motif_matrices.json`, `motif_footprints_val.py`, `plot_motif_footprints.py`.
