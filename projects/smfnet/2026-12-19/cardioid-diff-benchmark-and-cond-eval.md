---
title: "Enzyme-controlled differential Fiber-seq benchmark on val chromosomes (chr8, chr20) and evaluation of the 100-epoch from-scratch conditional cardioid SMFNet (epoch 97): two diploid biallelic 20q/8q chromatin domains, a tiny cross-chromosome cell-state shift (r=+0.46), and CFG w=3.0 amplifying a modest held-out CRE-specific signal (partial r=+0.088, p=1.2e-5) on top of the dominant global m6A labelling shift"
date: 2026-12-19
project: smfnet
agent: Antigravity
status: draft
sources:
  - Prior note: projects/smfnet/2026-12-19/cardioid-ci-regions-and-scratch-training.md
  - Trained checkpoint: /scratch/users/diamant/smf_models/cardioid_002_cond_fiberseq_figwig_alphagenome_unet_attn_muon_ema_k9_dilated_ci_n10_scratch_floor85_100ep/epoch97-step104370.ckpt
  - Differential benchmark TSV: $SCRATCH/smfnet_condition/diff_bench/val_diff_benchmark_chr8_chr20.tsv
  - 10-region comparison PDF (Real vs Sampled + CFG): $SCRATCH/smfnet_condition/eval_v1/val_diff_regions_means_corrs_cfg.pdf
  - Slurm val sampling & metrics jobs: 56481686 (btrippe,hns) and 56481687 (hns,normal,owners, afterok)
  - Scripts archived in cardioid-diff-benchmark-and-cond-eval/scripts/
tags: [smfnet, fiberseq, cardioid, conditioning, cfg, differential-accessibility, labelling-efficiency, benchmark, evaluation]
---

# Summary

Completed the 100-epoch from-scratch conditional cardioid SMFNet run (`exit 0`, 8 h 13 min; best `val/loss = 0.16170` at epoch 97, `val/loss_uncond = 0.16180`, `+0.096 mnats` condition gain), built an **enzyme-efficiency-controlled differential Fiber-seq benchmark** on the full held-out validation split (`chr8 + chr20`, `28,498` windows; plus `chr21, chr22` as training-split checks; test chroms `chr1, chr3, chr6` untouched), inspected 10 differential val regions with real vs sampled profiles, 16 bp correlation matrices, and CFG (`w = 1, 3, 5`), evaluated the epoch-97 checkpoint on the differential benchmark, and submitted standard `sample.py` + `metrics.py` jobs (`56481686`, `56481687`).

Two main takeaways:

1. **What actually differs between proband (`002_1`) and father (`002_3`) once per-molecule enzyme efficiency `b_m` is matched:**
   - Almost all `FDR < 5%` active validation hits (`15` of `20` across all `b_m`-matched tests) cluster in **two diploid, biallelic subtelomeric-proximal chromatin domains** where proband is dramatically more open than father: **`chr20:59.7–61.3 Mb`** (`20q13.32–q13.33`, `PHACTR3`/`MIR646HG`/`CDH4`, `q = 4.2e-6`, `max_shape t = +7.09`) and **`chr8:141.7–142.3 Mb`** (`8q24.3`, `chr8:141,859,952` `d_core = +0.305`, `t = +8.26`, `q = 1.5e-7`).
   - Outside those two domains, individual-CRE hits are very sparse (`5` `b_m`-matched FDR<5% hits on `chr8+20`, `0` on `chr21`, `1–2` on `chr22`, `0` dispersion or run-length hits anywhere).
   - Across the 28 `Ci_*` control clusters (excluding the 20q/8q domains), there is a **tiny (~0.2–0.3%), cross-chromosome reproducible cell-state shift** (`chr8+20` vs `chr21+22` Pearson `r = +0.463, p = 0.013`): father is slightly higher on pre-cardiac mesoderm/cardiac clusters (`Ci_22, Ci_20, Ci_6, Ci_1, Ci_24, Ci_25`) while proband is slightly higher on `Ci_29, Ci_10`, ectoderm (`Ci_28`), and early pluripotent clusters (`Ci_11, Ci_8, Ci_3, Ci_0, Ci_2`).
2. **What the 100-epoch conditional model actually learned (epoch 97, held-out `chr8 + chr20`):**
   - **Sequence-to-chromatin fidelity is strong** on held-out regions (accurately predicting footprints, flanking nucleosome phasing, and 16 bp correlation matrices; on the 20q/8q domains it predicts the *proband* open CRE footprint from 2 kb DNA alone, confirming those are sequence-encoded CREs silenced in father).
   - **Raw conditioning and CFG are dominated by the global m6A labelling gap** (`0.098` father vs `0.081` proband): sampled `w=1.0` gives global active mean `0.1609` (father) vs `0.1378` (proband), and CFG `w=3.0` amplifies that to `0.1828` vs `0.1183` (`-0.0645` shift everywhere).
   - **Beyond global labelling, the model still captures a modest, statistically significant CRE-specific differential signal:** on `2,458` held-out active windows (excluding the 20q/8q domains), after controlling for baseline accessibility and GC (`base_core, base_win, base_ex, gc` and squares), predicted `core − 1 kb excess` correlates with observed `b_m`-matched `d_excess` at partial **`r = +0.050 (p = 0.013)`** at `w = 1.0`, rising under **CFG `w = 3.0`** to **`r = +0.088 (p = 1.2e-5)`** (`r = +0.117, p = 0.0089` on the top-20% open quintile) against an empirical disjoint split-half full-depth ceiling of `r ≈ 0.23–0.25`.

![Validation differential benchmark summary](cardioid-diff-benchmark-and-cond-eval/val_diff_benchmark_summary.png)

*Left: chr20 1 Mb `b_m`-matched accessibility profile highlighting the diploid biallelic `20q13.33` domain; middle: cross-chromosome consistency of the 28 `Ci_*` cluster shifts (`r=+0.46, p=0.013`); right: epoch-97 condition label gain (`val/loss_uncond - val/loss`) is ~2× larger in CREs than background across all mask-rate bins.*

# Key Points

- **100-epoch training outcome (`epoch97-step104370.ckpt`):**
  - `val/loss` progressed `0.22305` (e0) → `0.16357` (e9) → `0.16221` (e29) → **`0.16170`** (e97 best; e99 `0.16170`).
  - `val/loss_uncond - val/loss` shrank from `+1.159 mnats` (e0) to **`+0.096 mnats`** (e97) as the U-Net learned to infer each molecule's labelling rate from its unmasked bases.
  - Exact CRE vs BG decomposition on `chr8 + chr20`: overall `+0.0993 mnats`, BG (outside `ci_n10.bed`) `+0.0887 mnats`, CRE (inside `ci_n10.bed`) **`+0.1784 mnats`**. The gain rises with mask rate (`+0.068` → `+0.111` BG; `+0.111` → `+0.205` CRE) and concentrates on proband reads (`+0.387 mnats` proband CRE vs `+0.001 mnats` father CRE, reflecting the unconditional model sitting closer to father's higher molecule count).
- **Common-scale `b_m` matching (`pooled_efficiency.py`):**
  - Fitting `b_m` against a single pooled site-intercept `a_s` across both samples puts `002_3` (`b` median `+0.100–+0.105`) and `002_1` (`b` median `-0.151` to `-0.191`) on an identical scale for >99.3% of molecules.
  - 1:1 nearest-`b_m` matching (`|Δb_m| ≤ 0.15`, median 27–33 pairs/window) calibrates `background` to within `±0.0006` (`0–1` FDR<5% hits across `22,095` background windows). Quadratic OLS (`y ~ cond + b_m + b_m^2`) leaks `-0.0036` into background due to measurement-error attenuation in `b_m`.
- **Differential scan on `chr8 + chr20` (`13,934` active windows):**
  - Union of all `b_m`-matched tests at 5% FDR: **20** active windows (`15` inside `chr20:59.7–61.3 Mb` or `chr8:141.7–142.3 Mb`; `5` outside).
  - Both domains have normal diploid read depth and ~50:50 haplotype balance (`hp_t ≈ 0`).
  - Zero FDR<5% hits on molecule dispersion (`var_win`, `var_core`) or accessible run length (`run_bp`) across all four chromosomes.
  - Active windows outside the domains still show a uniform ~`-0.004` offset relative to `0.000` in background (across closed and open active bins alike, suggesting a small euchromatin/A-compartment baseline difference); subtracting each molecule's own 1 kb window mean (`max_shape`, `core - 1 kb excess`) removes it completely (`+0.0001`).
- **Disjoint-molecule split-half reliability (`chr8 + chr20`):**
  - Pair-sign-permuted null: `mean(t²) = 1.08` (theoretical `29/27 = 1.074`).
  - Active excluding 20q/8q domains (`13,536` windows): split-half Pearson `+0.048` (1 kb window, full-depth ceiling `r = 0.30`), `+0.032` (300 bp core, ceiling `0.25`), `+0.028` (`core - 1 kb excess`, ceiling `0.23`); top-20% open quintile `+0.054` (ceiling `0.32`).
  - Background (`14,273` windows) also has small local split-half reliability (`+0.037`, zero 50–250 kb spatial autocorrelation), likely from local SNP / ±3 bp Hia5 context differences between father and proband.
- **Model differential benchmark & CFG (`2,500` active val windows, `R = 64`):**
  - Unadjusted cross-cluster correlation across 28 `Ci_*` clusters is **negative** (`r = -0.53` at `w=1.0`) purely because raw `pred_dc` scales with baseline accessibility under the `-0.27` logit global labelling shift (`corr(base_core, pred_w1) = -0.76` vs `corr(base_core, obs_dc) = +0.34`).
  - Controlling for `[base_core, base_win, base_ex, gc + squares]`, per-region `d_excess` partial correlation is **`+0.050 (p = 0.013)`** at `w = 1.0` and **`+0.088 (p = 1.2e-5)`** under **CFG `w = 3.0`** (~38% of the `0.23` full-depth ceiling; `+0.117, p = 0.0089` on the top-20% open quintile).
- **Slurm standard evaluation submitted:** `56481686` (`sample_val.sbatch`, `btrippe,hns`, array `0-2`: `uncond`, `cond0_father`, `cond1_proband`, 2,000 val regions × 1,024 reads) and `56481687` (`metrics_val.sbatch`, `hns,normal,owners`, `afterok:56481686`).

# Details

## Pooled-scale efficiency and multi-axis differential scan

[`pooled_efficiency.py`](cardioid-diff-benchmark-and-cond-eval/scripts/pooled_efficiency.py) estimates a single pooled per-site logit `a_s` across `002_3` and `002_1` and solves each molecule's `b_m` on background sites (`>= 500` sites outside ±500 bp of `ci_n2.bed` and active centres of `kept_n10/kept_windows.bed`):

| Chrom | Father (`002_3`) fitted | Father `b` median (IQR) | Proband (`002_1`) fitted | Proband `b` median (IQR) |
| --- | ---: | --- | ---: | --- |
| `chr8` (val) | 777,341 (99.7%) | `+0.105` (`[-0.376, +0.415]`) | 585,546 (99.7%) | `-0.173` (`[-0.686, +0.162]`) |
| `chr20` (val) | 319,915 (99.5%) | `+0.100` (`[-0.378, +0.410]`) | 239,114 (99.5%) | `-0.166` (`[-0.675, +0.169]`) |
| `chr21` (trn) | 203,050 (99.7%) | `+0.101` (`[-0.390, +0.418]`) | 155,656 (99.7%) | `-0.191` (`[-0.732, +0.158]`) |
| `chr22` (trn) | 178,645 (99.3%) | `+0.099` (`[-0.366, +0.403]`) | 130,046 (99.3%) | `-0.151` (`[-0.649, +0.173]`) |

[`scan_differential.py`](cardioid-diff-benchmark-and-cond-eval/scripts/scan_differential.py) evaluates the exact 1,024 bp SMF window (`centre ± 512 bp`) on every window of `kept_n10/kept_windows.bed` across mean accessibility (1:1 `b_m`-matched and quadratic-`b_m` OLS, 1 kb and ±150 bp core), binary open-molecule fraction (`core > 0.35`, `any 128 bp bin > 0.50`), spatial 8 × 128 bp bin differences (`max_bin`, mean-centred `max_shape`, CV per-site LL gain), Brown-Forsythe dispersion (`var_win`, `var_core`), max contiguous accessible run length (`run_bp`), and within-sample haplotype tests (`HP1` vs `HP2` controlling for `b_m`).

Combined validation active hits (`chr8 + chr20`, `n = 13,934`, BH-FDR < 5%):

| Test | Total hits | In 20q/8q domains | Outside domains | `hp_p < 0.01` |
| --- | ---: | ---: | ---: | ---: |
| `win_match` | 12 | 8 | 4 | 0 |
| `win_ols` | 23 | 12 | 11 | 2 |
| `core_match` | 9 | 8 | 1 | 0 |
| `core_ols` | 12 | 11 | 1 | 0 |
| `open_core` / `open_any` | 1 / 0 | 1 / 0 | 0 / 0 | 0 |
| `max_bin` | 7 | 7 | 0 | 0 |
| `max_shape` | 4 | 3 | 1 | 0 |
| `var_win` / `var_core` / `run_bp` | 0 / 0 / 0 | 0 | 0 | 0 |

## Visual comparison PDF (`plot_val_examples.py`)

[`plot_val_examples.py`](cardioid-diff-benchmark-and-cond-eval/scripts/plot_val_examples.py) rendered a 10-page landscape PDF (`$SCRATCH/smfnet_condition/eval_v1/val_diff_regions_means_corrs_cfg.pdf`) covering 4 hits in the `8q24.3`/`20q13.33` domains, 4 isolated non-domain hits, 1 father cis-SNP hit (`chr20:37,520,951`, `hp_t0 = -5.50`), and 1 high-open non-differential control CRE (`chr8:100,309,083`), showing real raw & `b_m`-matched profiles, sampled `w = 1.0` & `uncond` (`R = 256`), CFG `w = 1, 3, 5`, and 64 × 16 bp correlation heatmaps. Across all 10 pages, sampled profiles and correlation matrices closely track real chromatin structure, while CFG shifts overall m6A rate strongly downward for proband and upward for father — with slightly stronger suppression in flanks than saturated peak cores on open CREs.

## Epoch-97 differential benchmark (`eval_diff_benchmark.py`)

Partial correlations on `2,458` held-out active val windows (excluding 20q/8q domains) after residualizing `[base_core, base_win, base_ex, gc]` and their squares:

| Sampler | Mean `d_win` | Mean `d_excess` | Partial `r(d_win)` | Partial `r(d_core)` | Partial `r(d_excess)` | Top-20% open `r(d_excess)` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `w = 1.0` | `-0.0230` | `-0.0013` | `+0.006` (`p=0.76`) | `+0.042` (`p=0.037`) | `+0.050` (`p=0.013`) | `+0.046` (`p=0.31`) |
| CFG `w = 3.0` | `-0.0645` | `-0.0034` | `+0.025` (`p=0.21`) | `+0.069` (`p=5.9e-4`) | **`+0.088` (`p=1.2e-5`)** | **`+0.117` (`p=0.0089`)** |

## Commands and provenance

All commands ran on `sh04-03n07` (job `56418060`, H100 80GB) using the shared pixi env (`--manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml`) and `PYTHONPATH=$HOME/repos/SMFNet_condition/src`:

```bash
# 1. Pooled-scale per-molecule efficiency (chr20, chr8, chr21, chr22)
python $SCRATCH/smfnet_condition/diff_bench/pooled_efficiency.py \
  --figwig-dirs $SCRATCH/fiberseq/002_3/figwig $SCRATCH/fiberseq/002_1/figwig \
  --out-dirs $SCRATCH/smfnet_condition/diff_bench/eff_002_3 $SCRATCH/smfnet_condition/diff_bench/eff_002_1 \
  --peaks $SCRATCH/smfnet_condition/regions_ci_v1/ci_n2.bed \
  --elements $SCRATCH/smfnet_condition/regions_ci_v1/kept_n10/kept_windows.bed \
  --threads 6 chr20 chr8 chr21 chr22

# 2. Multi-axis differential scan (per chrom -> scan_<chrom>.tsv) and split-half check
python $SCRATCH/smfnet_condition/diff_bench/scan_differential.py \
  --regions $SCRATCH/smfnet_condition/regions_ci_v1/kept_n10/kept_windows.bed \
  --figwig-dirs $SCRATCH/fiberseq/002_3/figwig $SCRATCH/fiberseq/002_1/figwig \
  --eff-dirs $SCRATCH/smfnet_condition/diff_bench/eff_002_3 $SCRATCH/smfnet_condition/diff_bench/eff_002_1 \
  --fasta /scratch/groups/btrippe/ndiamant/reference/hg38.fa \
  --chroms chr8 --workers 1 --out $SCRATCH/smfnet_condition/diff_bench/scan_chr8.tsv

python $SCRATCH/smfnet_condition/diff_bench/split_half_check.py ... --chroms chr8 chr20

# 3. 10-region comparison PDF + 2,500-region val benchmark on epoch97-step104370.ckpt
PIXI="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
$PIXI python $SCRATCH/smfnet_condition/eval_v1/plot_val_examples.py
$PIXI python $SCRATCH/smfnet_condition/eval_v1/eval_diff_benchmark.py
python $SCRATCH/smfnet_condition/eval_v1/make_note_figures.py   # -> val_diff_benchmark_summary.png

# 4. Standard val sampling + metrics submitted to Slurm
sbatch $SCRATCH/smfnet_condition/eval_v1/sample_val.sbatch                       # job 56481686
sbatch --dependency=afterok:56481686 $SCRATCH/smfnet_condition/eval_v1/metrics_val.sbatch  # job 56481687
```

# Related Notes

- [Revised cardioid Ci regions and 100-epoch conditional training launch](cardioid-ci-regions-and-scratch-training.md): documents the `kept_n10` region construction and launch of the model evaluated here.
- [Health-status conditional SMFNet setup](../2026-12-16/health-status-conditional-fiberseq-setup.md): documents `nd_condition`, the `002_1`/`002_3` figwigs, and the initial chr21 labelling-gap measurement.
- [Cardioid peak sets structure and Fiber-seq match](../../cardioid/2026-12-18/cardioid-peak-sets-structure-and-fiberseq-match.md): source of the 59-set `consensus.npz` and inferred `Ci_*` cluster states used in the cross-cluster shift test.
- [16 kb pilot and labelling efficiency](../2026-11-12/fiberseq-16kb-pilot-labelling-efficiency.md): defines the `b_m` efficiency model adapted here to a common pooled site reference.

# Open Questions

- **Controlling labelling during training:** since raw condition FiLM + CFG mostly amplify the global m6A labelling gap (`0.098` vs `0.081`), would passing pooled-scale `b_m` as a read efficiency input (or training on `b_m`-matched read pools) isolate the CRE-specific differential signal cleanly without needing post-hoc baseline residualization?
- **Origin of the `20q13.33` and `8q24.3` domains:** are these recurrent iPSC variable heterochromatin / epigenetic-erosion domains between the two iPSC lines, or do they reflect disease/proband biology? Worth checking across additional autosomes and asking Josh Rico.
- **Standard `metrics.py` results:** inspect outputs of jobs `56481686` and `56481687` under `/scratch/users/diamant/smf_models/cardioid_002_cond_.../eval_val_2000_e97/` once complete.
- **What sequence features drive the `r = +0.088` CRE-specific CFG signal?** Motif/ISM analysis on the top residualized `pred_dex` regions (e.g. `w = 3.0`) could identify which TF motifs the conditional model associates with proband vs father.

# Sources

- Model checkpoint & logs: `/scratch/users/diamant/smf_models/cardioid_002_cond_fiberseq_figwig_alphagenome_unet_attn_muon_ema_k9_dilated_ci_n10_scratch_floor85_100ep/` (`epoch97-step104370.ckpt`, W&B `9irlyifc`).
- Benchmark tables & PDF: `$SCRATCH/smfnet_condition/diff_bench/val_diff_benchmark_chr8_chr20.tsv`, `$SCRATCH/smfnet_condition/eval_v1/sampled_diff_benchmark_2500.tsv`, `$SCRATCH/smfnet_condition/eval_v1/val_diff_regions_means_corrs_cfg.pdf`.
- Scripts archived in [scripts/](cardioid-diff-benchmark-and-cond-eval/scripts/): `pooled_efficiency.py`, `scan_differential.py`, `split_half_check.py`, `plot_val_examples.py`, `eval_diff_benchmark.py`, `sample_val.sbatch`, `metrics_val.sbatch`.
