---
title: Full 2x2 comparison of Masked Diffusion vs Flow Matching (with and without from-scratch self-conditioning) on Cardioid 8 kb (Exp 9, Exp 10a/b) and GM12878 16 kb
date: 2026-12-29
project: smfnet
agent: antigravity
status: complete
sources:
  - /home/users/diamant/repos/SMFNet_condition (branch nd_condition, commits 0366ea6 and 3c9a867)
  - /scratch/users/diamant/smfnet_condition/exp9_8kb_selfcond_scratch/summary_exp9_cardioid.txt
  - /scratch/users/diamant/smfnet_condition/exp9_8kb_selfcond_scratch/summary_exp9_dist_audit.txt
  - /scratch/users/diamant/smfnet_figwig/gm12878_selfcond_scratch/summary_gm_sc_scratch_val.txt
  - /scratch/users/diamant/smfnet_figwig/gm12878_selfcond_scratch/summary_gm_sc_scratch_train.txt
  - /scratch/users/diamant/smfnet_figwig/gm12878_selfcond_scratch/summary_gm_sc_scratch_dist_audit.txt
  - /scratch/users/diamant/smfnet_condition/exp10_flow_matching/summary_exp10a_flow_nosc.txt
  - /scratch/users/diamant/smfnet_condition/exp10_flow_matching/summary_exp10a_flow_nosc_dist_audit.txt
  - /scratch/users/diamant/smfnet_condition/exp10_flow_matching/summary_exp10b_flow_sc.txt
  - /scratch/users/diamant/smfnet_condition/exp10_flow_matching/summary_exp10b_flow_sc_dist_audit.txt
  - /scratch/users/diamant/smfnet_figwig/gm12878_flow_matching/summary_gm16_flow_nosc_val.txt
  - /scratch/users/diamant/smfnet_figwig/gm12878_flow_matching/summary_gm16_flow_nosc_train.txt
  - /scratch/users/diamant/smfnet_figwig/gm12878_flow_matching/summary_gm16_flow_nosc_dist_audit.txt
  - /scratch/users/diamant/smfnet_figwig/gm12878_flow_matching/summary_gm16_flow_sc_val.txt
  - /scratch/users/diamant/smfnet_figwig/gm12878_flow_matching/summary_gm16_flow_sc_train.txt
  - /scratch/users/diamant/smfnet_figwig/gm12878_flow_matching/summary_gm16_flow_sc_dist_audit.txt
tags:
  - smfnet
  - cardioid
  - gm12878
  - self-conditioning
  - flow-matching
  - masked-diffusion
  - distribution-matching
  - wasserstein
  - long-range-coupling
  - fiberseq
---

# Summary

We completed a clean, matched 2×2 comparison of **Masked Diffusion vs binary-BCE Gaussian Flow Matching (`± from-scratch self-conditioning`)** on both **day-3.5 Cardioid (`8 kb`)** and **GM12878 (`16 kb`)**, all using the exact same `25`-epoch flat-LR (`floor85`, no annealing, no span mask) recipe (`50%` multi-CRE `pairs50`, `1 Mb` AlphaGenome DNA trunk features, clamped per-molecule `b_m` FiLM, `min_molecule_rate=0.02`, Muon + EMA). Two complementary findings emerge cleanly across both datasets:

1. **From-scratch Masked Self-Conditioning (`Exp 9`, `57242237`) is a major breakthrough on Cardioid `8 kb` — eliminating the need for Stage 2 annealing or ReMDM — but does not help GM12878 (`57242238`):**
   - On **Cardioid**, training 2-channel probability self-conditioning from epoch 0 (`Exp 9 Stage 1`, `floor85`, **no cooldown, no span mask, standard `par 32`**) **doubled `2–7 kb` `Same - Disjoint Gap`** over `Exp 7` (`+0.0160 -> +0.0321`, `p = 1.03e-6`) and **nearly quadrupled `Pair Sp`** (`+0.056 -> +0.205`), while preserving near-base local covariation and Wasserstein (`Cov_m = 0.210`, `CovAll = 0.404`, `RL0_W1 = 0.22`, `RL1_W1 = 3.04`, `SD_rat = 1.002`). Adding Stage 2 WSD cooldown + `50%` span mask gave zero `Gap` gain (`+0.0321 -> +0.0313`) while paying the usual annealing local-covariance tax (`Cov_m 0.210 -> 0.191`, `RL0_W1 0.22 -> 0.44`).
   - On **GM12878 `16 kb`** (`57242238`), from-scratch masked self-conditioning slightly trailed the non-SC model (`Stage 1: 0.130 vs 0.151`; `Stage 2: 0.151 vs 0.163`; best arm `Stage 2 ReMDM-128 r=0.25 = 0.154 [n>=75: 0.164]`) and added a modest run-length W1 penalty (`RL0_W1 0.24 -> 0.32`).
2. **Binary-BCE Gaussian Flow Matching (`3c9a867`, `Exp 10a/b` & `57351123`/`57351124`) sets all-time records on local single-molecule realism and Cardioid Father-vs-Proband lineage shifts, but under-couples `2–15 kb` CRE pairs by ~2× on both datasets:**
   - **Local realism (all-time best on both datasets):** Flow Matching jumped `+0.02–0.03` on center-`2 kb` `CovAll` (Cardioid `0.408 -> 0.437`; GM12878 `0.408 -> 0.428`), matched real `r(10–50 bp)` almost exactly (`0.220` vs `0.219` Cardioid; `0.202` vs `0.210` GM12878), matched real occupied run length (`25.3` vs `25.3 bp` Cardioid; `24.7` vs `25.5 bp` GM12878), and nearly halved GM12878's occupied run-length Wasserstein (`RL1_W1: 3.56 -> 2.18`, approaching the `1.84` pseudo-replicate floor). On Cardioid's `1,500` lineage-specific val peaks, Flow also set our best raw conditional differential signal (`w=1.0` element `d_pb0 r = +0.201, p=4.1e-15`; `CFG w=3` `28-cl ALL = +0.906`, `dex ALL = +0.907`).
   - **Long-range under-coupling on both datasets:** Cardioid `2–7 kb` `Gap` was `+0.0156–0.0190` (`cal 0.20–0.23x`, half of `Exp 9 S1`'s `+0.0321 / 0.41x`), and GM12878 `2–15 kb` `Pair Sp` was `0.101–0.111` (`mean partial r = 0.009–0.010`, Train `chr12+chr18 = 0.093–0.098`, far below Masked's `0.151–0.163`). Self-conditioning gave Flow only a tiny CRE val-loss lift (`-0.045` Cardioid / `-0.092 mnats` GM12878, vs `-0.281` / `-0.189 mnats` on Masked) and minimal pairing change.

![2x2 comparison of Masked Diffusion vs Flow Matching with and without self-conditioning across Cardioid 8 kb and GM12878 16 kb](from-scratch-selfcond-and-flow-matching/masked_vs_flow_2x2_summary.png)

*Three-panel comparison generated by `scripts/make_2026_12_29_figure.py`: (A) On Cardioid `8 kb`, from-scratch Masked +SC (`Exp 9 S1`) doubles `2–7 kb` `Gap` (`+0.032`) and quadruples `Sp` (`+0.205`) at `par 32` without annealing, whereas Flow (`Exp 10a/b`) jumps `+0.03` on local `CovAll` (`0.437`) while under-coupling `2–7 kb` pairs; (B) On GM12878 `16 kb`, Flow cuts occupied run-length Wasserstein `RL1_W1` nearly in half (`3.56 -> 2.18`, near the `1.84` floor) while dropping `2–15 kb` `Pair Sp` from `0.151–0.163` to `0.108–0.111`; (C) Across both datasets, Flow calibrates short-range `r(10–50 bp)` (`96–101%` of observed) and mean occupied run length (`96–100%`) far more accurately than Masked (`77–89%`).*

# Key Points

- **Codebase extension (`3c9a867` on `dev/nd_condition`, worktree `$SCRATCH/src/SMFNet_condition_train5`):** Ported binary-BCE Gaussian flow matching (`f57da60` from `nd_flow_matching`) cleanly onto `nd_condition` with full support for:
  - Per-read `b_m` FiLM + flow time `t` (`read_cond_features=2: [efficiency, t_cond]`, injected into every U-Net block via `read_cond_unet_film=true`),
  - Categorical condition labels + CFG (`condition_dropout=0.1`, `val/loss_cond*`, `val/loss_uncond`),
  - 2-channel probability self-conditioning (`input_channels=5`, `self_conditioning_prob=0.5`, propagating `self_cond` through `_sample_flow` ODE/SDE steps and logging `val/loss_self_cond` / `val/loss_cre_self_cond`).
  - All `38` unit tests (`test_diffusion_schedule.py`, `test_model.py`) + `ruff` checks + 10-step H100 smoke tests passed.
- **Why Masked +SC helped Cardioid dramatically (`+0.016 -> +0.032 Gap`) but not GM12878 (`0.151 -> 0.130`):** Cardioid carries a strong molecule-wide cell-lineage state (`obs Same OR = 3.03`) that 2-channel `[P(acc), P(prot)]` feedback propagates cleanly across an `8 kb` read even under `par 32`. GM12878 is a single homogeneous cell line with weak `2–15 kb` coupling (`obs mean partial r = 0.030`), where splitting 25 epochs across 1-pass and 2-pass training slightly diluted base performance.
- **Why Flow Matching nails local structure (`CovAll = 0.428–0.437`, `RL1_W1 = 2.18–2.82`) yet starves `2–15 kb` coupling:**
  1. Under uniform `t ~ U[0, 1]`, `sigma(t) = 1.5*(1-t) + 0.3*t`, unweighted BCE across all sites, and the analytic `self_logit = 2*t*x_t/sigma(t)^2`, every site carries a continuous local SNR for most of `t ∈ (0.2, 1.0]`.
  2. Unlike the earlier GM12878 `16 kb` Flow run *without* `b_m` FiLM (`Pair Sp = 0.142`, where the U-Net had to read all `16 kb` to infer molecule-wide labelling), giving Flow clamped `b_m` FiLM removes even that global incentive — so Flow concentrates gradient capacity on `10–200 bp` nucleosome/footprint denoising and almost never has to infer a hidden CRE from a partner `2–15 kb` away.
  3. High-mask-rate **Masked Diffusion** (`70–95%` masked) explicitly erases local neighbors and forces the bottleneck attention to read distant CREs.

# Details

## 1. Cardioid `8 kb` 2×2 Results (`25 ep floor85`, no annealing unless noted)

| Model | Sampler | Pairing `Gap` (`p`) | `Pair Sp` (`cal`) | 1,500-pk `w=1` `elem r` / `CFG w=3` `28-cl` (`dex`) | `Prof_r` | `Cov_m` (`CovAll`) | `RL0_W1` (`bp`) | `RL1_W1` (`bp`) | `r(10–50)` |
| --- | --- | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| **Observed / Pseudo-rep** | *(ceiling / floor)* | `+0.0965` (`1.5e-8`) | `+1.000` (`1.00x`) | — | — | `0.220` *(—)* | `0.14` (`2.4`) | `2.19` (`25.3`) | `0.219` |
| **Masked no-SC (`Exp 7`)** | `par 32` | `+0.0160` (`6.0e-3`) | `+0.056` (`0.41x`) | `+0.089` / `+0.824` (`+0.768`) | `0.919` | `0.219` (`0.408`) | `0.15` (`2.3`) | `2.49` (`22.6`) | `0.192` |
| **Masked +SC S1 (`Exp 9`)** | **`par 32`** | **`+0.0321`** (`1.0e-6`) | **`+0.205`** (`0.41x`) | `+0.067` (`NNLS Δr +0.918`) / `+0.616` (`+0.497`) | `0.917` | `0.210` (`0.404`) | `0.22` (`2.2`) | `3.04` (`22.2`) | `0.182` |
| **Masked +SC S1 (`Exp 9`)** | `ReMDM-64 (.6)` | **`+0.0396`** (`1.8e-6`) | `+0.169` (`0.66x`) | — | — | — | — | — | — |
| **Masked +SC S2 (`Exp 9`, +WSD/span)** | `par 32` | `+0.0313` (`2.8e-6`) | **`+0.221`** (`0.53x`) | `+0.035` / `+0.602` (`+0.670`) | `0.916` | `0.191` (`0.381`) | `0.44` (`2.0`) | `4.00` (`22.0`) | `0.161` |
| **Masked +SC S2 (`Exp 9`, +WSD/span)** | `ReMDM-128 (.25)` | `+0.0359` (`1.9e-6`) | `+0.097` (`0.64x`) | — | `0.911` | `0.202` (`0.393`) | `0.48` (`1.9`) | `5.06` (`20.7`) | `0.151` |
| **Flow no-SC (`Exp 10a`)** | `ODE-32` | `+0.0190` (`2.0e-3`) | `+0.060` (`0.22x`) | **`+0.201`** (`p=4.1e-15`) / `+0.888` (`+0.854`) | `0.918` | `0.251` (`0.435`) | `0.22` (`2.6`) | `2.85` (`25.1`) | `0.218` |
| **Flow no-SC (`Exp 10a`)** | `ODE-64` | `+0.0190` (`2.2e-3`) | `+0.066` (`0.23x`) | *(same ckpt; `CFG w=3 NNLS slope 1.06`)* | `0.918` | **`0.252`** (**`0.437`**) | `0.26` (`2.6`) | `2.90` (`24.9`) | **`0.220`** |
| **Flow no-SC (`Exp 10a`)** | `SDE-64 (η=0.5)` | `+0.0143` (`9.8e-3`) | `+0.153` (`0.21x`) | — | **`0.919`** | `0.249` (`0.432`) | `0.25` (`2.6`) | `2.94` (`25.0`) | `0.219` |
| **Flow +SC (`Exp 10b`)** | `ODE-32` | `+0.0149` (`1.4e-2`) | `+0.099` (`0.18x`) | `+0.176` (`p=6.3e-12`) / **`+0.906`** (**`+0.907`**) | `0.918` | `0.250` (`0.434`) | `0.20` (`2.6`) | `2.82` (**`25.3`**) | `0.218` |
| **Flow +SC (`Exp 10b`)** | `ODE-64` | `+0.0156` (`1.0e-2`) | `+0.104` (`0.20x`) | *(same ckpt; `CFG w=3 NNLS Δr +0.806`)* | `0.918` | **`0.252`** (`0.435`) | `0.25` (`2.6`) | `2.82` (`25.0`) | **`0.221`** |
| **Flow +SC (`Exp 10b`)** | `SDE-64 (η=0.5)` | `+0.0106` (`6.5e-2`) | `+0.157` (`0.19x`) | — | `0.919` | `0.250` (`0.433`) | `0.25` (`2.6`) | `2.98` (`25.1`) | `0.220` |

- **Validation losses (ep 24):**
  - `Exp 9 S1` (Masked +SC): `val/loss 0.149081 -> 0.148896` (`-0.185 mnats`), `val/loss_cre 0.190677 -> 0.190395` (`-0.281 mnats`).
  - `Exp 10a` (Flow no-SC): `val/loss = 0.135847`, `val/loss_cre = 0.178270` (`val/loss_uncond = 0.135873`).
  - `Exp 10b` (Flow +SC): `val/loss 0.135848 -> 0.135818` (`-0.030 mnats`), `val/loss_cre 0.178284 -> 0.178239` (`-0.045 mnats`).

## 2. GM12878 `16 kb` 2×2 Results (`3,493` `2–15 kb` Val pairs across `999` windows, `R=512`, `b_m=0`)

| Model | Sampler | Val `Pair Sp` (`n>=75`) | Train `Sp` (`chr12+18`) | `mean r` (obs `.030`) | `Prof_r` | `Cov_m` (`CovAll`) | `RL0_W1` (`bp`) | `RL1_W1` (`bp`) | `r(10–50)` |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **Observed / Pseudo-rep** | *(ceiling / floor)* | `~0.231` | — | `0.030` | — | `0.188` *(—)* | `0.17` (`2.7`) | `1.84` (`25.5`) | `0.210` |
| **Masked no-SC (`Stage 1`, `57108650`)** | `par 32` | `0.151` (`0.130`) | — | `0.013` | `0.913` | `0.181` (`0.408`) | `0.24` (`2.5`) | `3.56` (`22.1`) | `0.165` |
| **Masked no-SC (`Stage 2`, +WSD/span)** | **`par 32`** | **`0.163`** (`0.150`) | — | `0.017` | `0.913` | `0.164` (`0.394`) | `0.45` (`2.3`) | `4.14` (`21.8`) | `0.148` |
| **Masked +SC S1 (scratch, `57242238`)** | `par 32` | `0.130` (`0.147`) | — | `0.013` | `0.912` | `0.177` (`0.404`) | `0.32` (`2.4`) | `4.09` (`21.7`) | `0.156` |
| **Masked +SC S2 (scratch, `57242238`)** | `par 32` | `0.151` (`0.155`) | `0.128` | `0.016` | `0.912` | `0.158` (`0.389`) | `0.53` (`2.2`) | `4.89` (`21.3`) | `0.138` |
| **Masked +SC S2 (scratch, `57242238`)** | `ReMDM-128 (.25)` | `0.154` (**`0.164`**) | — | `0.021` | `0.901` | `0.173` (`0.392`) | `0.57` (`2.1`) | `5.73` (`20.4`) | `0.129` |
| **Flow no-SC (`57351123`)** | `ODE-32` | `0.101` (`0.100`) | `0.098` | `0.009` | `0.912` | `0.216` (`0.425`) | `0.22` (`2.9`) | `2.27` (`24.4`) | `0.199` |
| **Flow no-SC (`57351123`)** | `ODE-64` | `0.103` (`0.102`) | — | `0.010` | `0.912` | `0.219` (`0.427`) | `0.26` (`3.0`) | `2.36` (`24.3`) | **`0.202`** |
| **Flow no-SC (`57351123`)** | `SDE-64 (η=0.5)` | `0.108` (`0.108`) | — | `0.009` | `0.912` | `0.221` (`0.427`) | `0.26` (`3.0`) | `2.36` (`24.4`) | **`0.202`** |
| **Flow +SC (`57351124`)** | `ODE-32` | `0.110` (`0.124`) | `0.093` | `0.010` | `0.911` | `0.217` (`0.425`) | **`0.21`** (`2.9`) | **`2.18`** (`24.7`) | `0.195` |
| **Flow +SC (`57351124`)** | `ODE-64` | `0.110` (`0.121`) | — | `0.010` | `0.912` | `0.219` (`0.427`) | `0.24` (`3.0`) | `2.29` (`24.5`) | `0.199` |
| **Flow +SC (`57351124`)** | `SDE-64 (η=0.5)` | `0.111` (`0.111`) | — | `0.010` | `0.912` | **`0.222`** (**`0.428`**) | `0.24` (`3.0`) | `2.28` (`24.6`) | `0.199` |

- `gm16_flow_sc` (`57351124`) ep 24: `val/loss 0.143617 -> 0.143567` (`-0.051 mnats`), `val/loss_cre 0.220486 -> 0.220394` (`-0.092 mnats`).

## 3. Command Provenance

- **Environment:** `pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml` on Sherlock H100s (`btrippe,hns`, `sh04-03n07`).
- **From-scratch Masked + Self-Cond runs (worktree `$SCRATCH/src/SMFNet_condition_train4` at `0366ea6`):**
  - Cardioid `8 kb` (`Exp 9`, Slurm `57242237`): `/scratch/users/diamant/smfnet_condition/exp9_8kb_selfcond_scratch/train_cardioid_8kb_selfcond_scratch.sh` -> checkpoints under `/scratch/users/diamant/smf_models/cardioid_002_cond_8kb_exp9_selfcond_scratch_{floor85_25ep,wsd_spanmask}/`.
  - GM12878 `16 kb` (Slurm `57242238`): `/scratch/users/diamant/smfnet_figwig/gm12878_selfcond_scratch/train_gm12878_16kb_selfcond_scratch.sh` -> checkpoints under `/scratch/users/diamant/smf_models/GM12878_fiberseq_figwig_16kb_selfcond_scratch_{floor85_25ep,wsd_spanmask}/`.
- **Flow Matching (`± SC`) runs (worktree `$SCRATCH/src/SMFNet_condition_train5` at `3c9a867`):**
  - Cardioid `8 kb` Flow no-SC (`Exp 10a`, Slurm `57351122`): `bash /scratch/users/diamant/smfnet_condition/exp10_flow_matching/train_cardioid_8kb_flow.sh nosc`
  - Cardioid `8 kb` Flow +SC (`Exp 10b`, interactive H100 `57346240`): `bash /scratch/users/diamant/smfnet_condition/exp10_flow_matching/train_cardioid_8kb_flow.sh sc`
  - GM12878 `16 kb` Flow no-SC (Slurm `57351123`): `bash /scratch/users/diamant/smfnet_figwig/gm12878_flow_matching/train_gm12878_16kb_flow.sh nosc`
  - GM12878 `16 kb` Flow +SC (Slurm `57351124`): `bash /scratch/users/diamant/smfnet_figwig/gm12878_flow_matching/train_gm12878_16kb_flow.sh sc`
- **Archived scripts:** All 6 training/evaluation scripts + `make_2026_12_29_figure.py` are archived in `from-scratch-selfcond-and-flow-matching/scripts/`.

# Related Notes

- [Self-conditioning warm-start (Exp 8c, GM Stage 2c) & ReMDM distribution audit](../2026-12-27/selfcond-remdm-dist-audit-and-gm12878.md): Directly precedes this note; launched `57242237` and `57242238` and established the distribution-matching audit pipeline reused here.
- [Cardioid Exp 6 -> 8b, ReMDM breakthrough & GM12878 launch](../2026-12-25/cardioid-exp6-to-exp8b-remdm-anneal-spanmask-and-gm12878-launch.md): Establishes the `Exp 7` and GM12878 `Stage 1/2` (`57108650`) Masked baselines compared in our 2×2 tables.
- [Sampled CRE-pair coupling of 16 kb GM12878 models](../2026-12-10/cre-pair-long-range-gap.md): Prior `16 kb` Flow (`0.142`, without `b_m` FiLM) vs Masked (`0.125`) baseline; highlights why adding `b_m` FiLM reduced Flow's incentive to read across the full `16 kb` molecule.
- [Annealing-induced isolated accessible calls & exposure bias](../2026-12-07/annealing-isolated-calls-exposure.md): Explains why Flow Matching avoids Masked Diffusion's `5–7%` over-switching and matches observed run lengths (`RL1_W1 = 2.18`).

# Open Questions

1. **Warping the Flow Matching time schedule toward low-SNR `t` (both sampling grid and training distribution):** Uniform `t ~ U[0, 1]` with `sigma_0 = 1.5, sigma_min = 0.3` spends too little time in the low-SNR regime where global molecule/lineage state and distant CRE partnerships are decided. Can a **front-loaded ODE time grid** (e.g., `t_k = u_k^p` with `p > 1`, testable immediately at inference on existing `Exp 10a/b` & `gm16_flow` checkpoints!) and/or **training-time low-`t` oversampling / larger `sigma_0`** lift Flow's `2–15 kb` coupling without sacrificing `CovAll = 0.43` / `RL1_W1 = 2.2`?
2. **Contiguous span masking as a Flow Matching fine-tuning step:** Zeroing/hiding random `250–1,500 bp` spans (`valid_mask = False` on input, BCE still supervised on hidden spans — or setting `t_span = 0` inside spans) directly forces Flow's U-Net bottleneck attention to infer a hidden CRE from distant partners `2–15 kb` away, testing whether Flow can combine its unmatched local realism (`RL1_W1 = 2.18`, `CovAll = 0.437`) with Masked Diffusion's long-range coupling (`Gap +0.032`, GM `Pair Sp 0.163`).

# Sources

- Local repo: `SMFNet-dev` (`~/repos/SMFNet_condition`, branch `nd_condition`, commits `0366ea6` & `3c9a867`).
- All 15 evaluation summaries listed in frontmatter under `/scratch/users/diamant/smfnet_condition/{exp9_8kb_selfcond_scratch,exp10_flow_matching}/` and `/scratch/users/diamant/smfnet_figwig/{gm12878_selfcond_scratch,gm12878_flow_matching}/`.
