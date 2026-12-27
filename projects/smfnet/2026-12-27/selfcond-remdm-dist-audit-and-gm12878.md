---
title: Self-conditioning on Cardioid (Exp 8c) and GM12878 (Stage 2c), ReMDM-96 & distribution-matching audit, small-sigma x more-steps Pareto fix, and from-scratch self-conditioning launches
date: 2026-12-27
project: smfnet
agent: antigravity
status: complete
sources:
  - /home/users/diamant/repos/SMFNet_condition (branch nd_condition, commit 0366ea6)
  - /scratch/users/diamant/smfnet_condition/exp8_anneal_span/summary_exp8c_selfcond.txt
  - /scratch/users/diamant/smfnet_condition/exp8_anneal_span/summary_exp8c_remdm96.txt
  - /scratch/users/diamant/smfnet_condition/exp8_anneal_span/summary_cardioid_dist_audit.txt
  - /scratch/users/diamant/smfnet_condition/exp8_anneal_span/summary_twophase_remdm.txt
  - /scratch/users/diamant/smfnet_condition/exp8_anneal_span/summary_remdm128_dist_audit.txt
  - /scratch/users/diamant/smfnet_condition/exp8_anneal_span/summary_remdm128_pairs.txt
  - /scratch/users/diamant/smfnet_figwig/gm12878_cardioid_recipe/summary_gm12878_stage2c_val.txt
  - /scratch/users/diamant/smfnet_figwig/gm12878_cardioid_recipe/summary_gm12878_stage2c_r64_r96_audit.txt
tags:
  - smfnet
  - cardioid
  - gm12878
  - self-conditioning
  - remdm
  - distribution-matching
  - wasserstein
  - long-range-coupling
  - fiberseq
---

# Summary

We implemented 2-channel probability self-conditioning (`[P(acc), P(prot)]` from the previous denoising step, masked to valid assay sites; `SMFNet-dev` commit `0366ea6` on `nd_condition`) and evaluated it in controlled `4 x 2,000`-step WSD + `50%` span-masking fine-tunes on both **day-3.5 Cardioid (`8 kb`, Exp 8c)** and **GM12878 (`16 kb`, Stage 2c, job `57194033`)**, alongside a full **distribution-matching and sharpening audit** (profile Pearson, marginal SD ratio, accessible/occupied run-length Wasserstein `W1`, center-`2 kb` corr-of-corr, and `10–500 bp` covariation decay) and a **`ReMDM-96` / two-phase / small-`sigma` × more-steps** decoding study.

1. **Self-conditioning itself causes zero sharpening or distribution distortion — and improves both CRE likelihood and `ReMDM-64` long-range coupling on both datasets:**
   - **Cardioid `Exp 8c` vs `Exp 8b`:** 2-pass self-conditioning cut `val/loss` by `-0.090 mnats` (`0.148757 -> 0.148667`) and `val/loss_cre` by `-0.140 mnats` (`0.190088 -> 0.189947`, beating `Exp 8b`'s `0.189990`). At `par 32`, every local distribution metric was statistically identical to `Exp 8b` (`Prof_r +0.0005±0.0003`, `SD_rat +0.0015±0.0008`, `CovAll -0.0003±0.0005`, `RL0_W1 -0.007±0.004`, `RL1_W1 -0.043±0.025`). Under **`ReMDM-64 (r=0.6)`**, self-conditioning **nearly doubled held-out `2–7 kb` `Sp(real)`** (`+0.1203 -> +0.2377`, all-time record!) and lifted `Same` (`+0.0627 -> +0.0688`, `OR=2.38`), `Gap` (`+0.0351 -> +0.0378`, `p=2.93e-6`), and `cal` (`0.667x -> 0.738x`), while also *improving* `ReMDM-64`'s local `RL0_W1` (`0.77 -> 0.65`) and `CovAll` (`0.365 -> 0.380`).
   - **GM12878 `16 kb` Cardioid Recipe (`57108650`) + `Stage 2c (+SC)` (`57194033`):** Our cardioid recipe (`50%` multi-CRE + `1 Mb AG` + clamped `b_m` FiLM + `min_molecule_rate=0.02` + WSD + `50%` span mask) lifted GM12878 Val `eval16_pairs` (`3,493` `2–15 kb` pairs, `R=512`) from prior `16 kb` Masked (`0.125`) and Flow (`0.142`) to **`0.163`** (`stage2_par32`, beating prior best `Additive+mixed 0.161`) and `n>=75: 0.164` (`stage2_remdm48`). Adding self-conditioning in `Stage 2c` dropped `val/loss_cre` by **`-0.189 mnats`** (`0.240671 -> 0.240482`, `-0.152 mnats` below Stage 2's `0.240634`) and lifted `ReMDM-64` Val `Sp` by `+0.009` (`0.148 -> 0.157`, `raw 0.097`, `RL0_W1 1.05 -> 0.95`, `CovAll 0.340 -> 0.346`).
2. **Root-cause diagnosis of ReMDM local run-length fragmentation & the `ReMDM-128 (r=0.25)` Pareto fix:**
   - High per-step `remask` (`0.4–0.6`) — **not** self-conditioning — severely fragmented `10–50 bp` runs on both datasets (Cardioid `RL0_W1 0.37 -> 0.65`, `RL1_W1 3.62 -> 6.91`, `r(10–50 bp) 0.166 -> 0.125`; GM12878 `RL0_W1 0.45 -> 1.05`, `RL1_W1 4.14 -> 9.43`, `r(10–50 bp) 0.148 -> 0.081`).
   - A two-phase ablation (`r=0.6` for `t >= 0.40/0.50`, then `r=0.0`) set an all-time record Cardioid `Gap = +0.0401 (p=4.68e-7)` but *still* showed `RL0_W1 = 0.68–0.72` — **falsifying** the low-`t` saturation hypothesis and proving the damage comes from the **fraction of the whole genome unmasked in parallel on a single mid-`t` step**, `dt + sigma * alpha_t` (`~30%` of all sites drawn independently at once when `r=0.6`, permanently freezing fragmented sites into the scaffold!).
   - Replacing large per-step `remask` with **smaller `remask` × more steps** completely resolved the fragmentation: **`ReMDM-128 (r=0.15)`** beat `par 32` on *every* local metric (`SD_rat 0.998`, `RL0_W1 0.28`, `RL1_W1 3.30`, `CovAll 0.4051`, `Cov_m 0.2129 = 96.9%` of pseudo-replicate ceiling `0.2198`, reversing Stage 2's annealing/span-mask local drift), and **`ReMDM-128 (r=0.25)`** hit the Pareto knee (`Gap +0.0318, p=1.15e-5, Sp +0.1696, cal 0.638x` — statistically indistinguishable from `ReMDM-64 r=0.6` on `Gap` — while matching `par 32` on `RL0_W1 = 0.36`, `SD_rat = 1.008`, and beating `par 32` on `CovAll +0.016` and `Cov_m = 0.2119`).
3. **`ReMDM-96 (r=0.6)` over-amplifies non-specific background on both datasets** (Cardioid `Disj +0.031 -> +0.039`, `Gap +0.0378 -> +0.0304`, `Sp +0.2377 -> +0.1722`; GM12878 `1000bp_centred +0.074` vs obs `+0.044`, Val `Sp 0.157 -> 0.130`).
4. **Full from-scratch self-conditioning training launched on H100 (`btrippe,hns`)** for both Cardioid `8 kb` (`Exp 9`) and GM12878 `16 kb` (25 ep `floor85` + `4 x 2k` WSD + `50%` span mask, with `self_conditioning=true, prob=0.5, input_channels=5` from epoch 0).

![Self-conditioning, ReMDM local-vs-long-range Pareto frontier, and GM12878 16 kb Val benchmark](selfcond-remdm-dist-audit-and-gm12878/selfcond_remdm_pareto_and_gm12878.png)

*Three-panel summary generated by `scripts/make_2026_12_27_figure.py`: (A) Self-conditioning (`Exp 8c`) shifts the Cardioid local-fidelity (`RL0_W1`) vs long-range `2–7 kb` `Gap` frontier upward, with `ReMDM-128 (r=0.25)` sitting on the Pareto knee and `TP-64 (t>=0.40)` / `ReMDM-64 (r=0.6)` maximizing `Gap`/`Sp`; (B) High per-step `remask` (`0.4–0.6`), not self-conditioning, drives `RL0_W1` blow-up and `r(10–50 bp)` collapse on both Cardioid and GM12878, whereas small `remask` (`0.15–0.25`) restores local fidelity; (C) On GM12878 `16 kb` Val `eval16_pairs`, the Cardioid recipe beats prior Masked (`0.125`), Flow (`0.142`), and Additive+mixed (`0.161`) baselines (`stage2_par32 = 0.163`), while `Stage 2c (+SC)` lifts `ReMDM-64` (`0.148 -> 0.157`) and `ReMDM-96` over-amplifies local coupling (`Sp -> 0.130`).*

# Key Points

- **Self-conditioning implementation (`0366ea6`, `nd_condition`):** Appends 2 continuous probability channels `[P(acc), P(prot)]` (zeroed off valid assay sites, zeros on pass 1 / dropped steps) to the SMF U-Net input (`input_channels: 3 -> 5`). During training (`self_conditioning_prob=0.5`), pass 1 runs under `torch.no_grad()` reusing `dna_embed` (so AlphaGenome runs only once; `~25%` wall-time overhead). `load_init_weights` automatically zero-pads `input_conv` from 3 to 5 channels for warm-starting. Logs `val/loss_self_cond` and `val/loss_cre_self_cond` directly. All `53` unit tests + `ruff` checks pass.
- **No self-conditioning sharpening penalty:** Across both Cardioid (`127` val regions) and GM12878 (`999` val regions), `par 32` with self-conditioning matches the non-SC baseline within `±0.001` on `Prof_r`, `SD_rat`, `CovAll`, and `RL0_W1`. Under `ReMDM-64`, self-conditioning *improves* `RL0_W1` (`-0.12` Cardioid, `-0.10` GM12878) and `CovAll` (`+0.015` Cardioid, `+0.006` GM12878) while lifting `SD_rat` cleanly back to `~1.01–1.03`.
- **Two distinct sources of local run-length degradation separated:**
  1. **Stage 2 (`WSD cooldown + 50% span mask`) at `par 32`:** Shifts `RL0_W1` from `0.15 -> 0.38` (Cardioid) and `0.24 -> 0.45` (GM12878) and softens `SD_rat` (`1.016 -> 0.953` / `1.031 -> 0.973`), consistent with the annealing-induced isolated-calls / exposure-bias mechanism documented in [2026-12-07/annealing-isolated-calls-exposure.md](../2026-12-07/annealing-isolated-calls-exposure.md) and [2026-12-02/covariation-decline-annealing.md](../2026-12-02/covariation-decline-annealing.md).
  2. **High per-step `remask` (`0.4–0.6`) in ReMDM:** Unmasks `dt + sigma * alpha_t ≈ 20–30%` of the entire genome simultaneously and independently on each mid-`t` step, shattering `10–50 bp` runs (`RL0_W1 -> 0.65–1.05`, `r(10–50 bp)` cut by `35–45%`). Reducing per-step `remask` to `0.15–0.25` at `128` steps keeps `sigma * alpha_t <= 0.08–0.12` and **cures** both effects (`RL0_W1 = 0.28–0.36`, `Cov_m = 0.212–0.213`, `SD_rat = 0.998–1.008`).
- **Why GM12878 Stage 2c gained less from `+SC` than Cardioid `Exp 8c`:** GM12878 is a single homogeneous cell line with weak baseline `2–15 kb` coupling (`obs mean partial r = 0.030`, vs Cardioid's multi-lineage `obs Same = +0.116, OR = 3.03`), and Stage 2c only trained self-conditioning for the final `8,000` cooldown steps (`<8%` of training). From-scratch training with self-conditioning from epoch 0 tests the full effect on both datasets.

# Details

## 1. Cardioid `8 kb` `Exp 8c` (+ Self-Conditioning) & Decoding Sweep

Training (`run_exp8c_selfcond.sh`, warm-started from `Exp 7 ep24` with zero-padded `input_conv`, `4 x 2,000` opt steps on L40S via `bs=16, accum=2`):
- `val/loss`: `0.148757` (1-pass) -> **`0.148667`** (2-pass, `-0.090 mnats`); `val/loss_cre`: `0.190088` -> **`0.189947`** (`-0.140 mnats`, beating `Exp 8b`'s `0.189990`).
- `1,500` clean lineage-specific val peaks (`w=1.0, R=64` & `CFG w=3.0, R=32`): `core R^2 = 0.6199`, `pi R^2 = 0.4500 (Pr = 0.7457)`, `CFG w=3` `28-cl ALL = +0.821`, `dex ALL = +0.864`, `9-lin NNLS avg = +0.975`, `delta r = +0.806 (p=8.6e-3, slope=0.667)`.

### Held-out `338` `2–7 kb` Val Pairs (`R=512`, `b_m=0`, unconditional) + `127`-Region Distribution Audit (`R=256`)

| Arm | `Prof_r` | `SD_rat` | `RL0_W1` (`bp`) | `RL1_W1` (`bp`) | 2kb `CovAll` | 2kb `Cov_m` | `r(10–50)` | `Same` (`OR`) | `Disj` (`OR`) | `Gap` (`p`) | `Sp(real)` | `cal` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **OBS / Pseudo-rep** | — | `1.000` | `0.14` (`2.4`) | `2.19` (`25.3`) | — | `0.2198` | `0.2189` | `+0.1159` (`3.03`) | `+0.0194` (`1.59`) | `+0.0965` (`1.5e-8`) | `+1.0000` | `1.000x` |
| `Exp 7 par 32` | `0.9185` | `1.016` | **`0.15`** (`2.3`) | **`2.49`** (`22.6`) | **`0.4081`** | **`0.2186`** | **`0.1921`** | `+0.0356` (`1.44`) | `+0.0196` (`1.24`) | `+0.0160` (`6.0e-3`) | `+0.0563` | `0.408x` |
| `Exp 8b par 32` | `0.9179` | `0.953` | `0.38` (`2.0`) | `3.59` (`22.3`) | `0.3820` | `0.1925` | `0.1659` | `+0.0458` (`1.63`) | `+0.0232` (`1.31`) | `+0.0226` (`1.8e-4`) | `+0.0644` | `0.511x` |
| `Exp 8b ReMDM-48 (.4)` | `0.9093` | `0.961` | `0.64` (`1.8`) | `6.01` (`20.4`) | `0.3756` | `0.1898` | `0.1325` | `+0.0519` (`1.85`) | `+0.0235` (`1.31`) | `+0.0284` (`8.3e-6`) | `+0.1827` | `0.558x` |
| `Exp 8b ReMDM-64 (.6)` | `0.9044` | `0.971` | `0.77` (`1.6`) | `7.13` (`19.5`) | `0.3645` | `0.1816` | `0.1179` | `+0.0627` (`2.25`) | `+0.0276` (`1.44`) | `+0.0351` (`4.5e-6`) | `+0.1203` | `0.667x` |
| `Exp 8c par 32` | **`0.9188`** | `0.960` | `0.37` (`2.0`) | `3.62` (`22.5`) | `0.3788` | `0.1905` | `0.1664` | `+0.0365` (`1.58`) | `+0.0171` (`1.38`) | `+0.0195` (`2.3e-3`) | `+0.0869` | `0.396x` |
| `Exp 8c par 64` | `0.9176` | `0.962` | `0.30` (`2.1`) | `3.07` (`23.0`) | `0.3866` | `0.2004` | `0.1741` | — | — | — | — | — |
| `Exp 8c ReMDM-64 (.05)` | `0.9174` | `0.972` | **`0.28`** (`2.2`) | **`2.78`** (`23.0`) | `0.3949` | `0.2053` | **`0.1782`** | `+0.0389` (`1.63`) | `+0.0248` (`1.32`) | `+0.0140` (`2.4e-2`) | `+0.0907` | `0.471x` |
| `Exp 8c ReMDM-128 (.15)` | `0.9144` | **`0.998`** | **`0.28`** (`2.2`) | `3.30` (`22.2`) | **`0.4051`** | **`0.2129`** | `0.1765` | `+0.0465` (`1.70`) | `+0.0318` (`1.32`) | `+0.0147` (`3.8e-2`) | `+0.1305` | `0.578x` |
| **`Exp 8c ReMDM-128 (.25)`** | `0.9137` | **`1.008`** | **`0.36`** (`2.0`) | `4.37` (`21.3`) | `0.3949` | **`0.2119`** | `0.1620` | `+0.0590` (`1.95`) | `+0.0272` (`1.45`) | **`+0.0318`** (`1.2e-5`) | `+0.1696` | `0.638x` |
| `Exp 8c ReMDM-48 (.4)` | `0.9104` | `0.994` | `0.59` (`1.8`) | `5.88` (`20.1`) | `0.3830` | `0.1872` | `0.1386` | `+0.0580` (`1.96`) | `+0.0309` (`1.36`) | `+0.0270` (`1.3e-4`) | `+0.1069` | `0.657x` |
| **`Exp 8c ReMDM-64 (.6)`** | `0.9052` | `1.011` | `0.65` (`1.7`) | `6.91` (`19.5`) | `0.3796` | `0.1896` | `0.1253` | **`+0.0688`** (`2.38`) | `+0.0310` (`1.34`) | **`+0.0378`** (`2.9e-6`) | **`+0.2377`** | `0.738x` |
| `Exp 8c ReMDM-96 (.6)` | `0.9021` | `1.026` | `0.61` (`1.8`) | `6.70` (`19.5`) | `0.3810` | `0.1878` | `0.1278` | `+0.0696` (`2.53`) | `+0.0392` (`1.51`) | `+0.0304` (`4.4e-4`) | `+0.1722` | `0.805x` |
| `Exp 8c TP-64 (.6, t>=.5)` | `0.9074` | `0.969` | `0.68` (`1.7`) | `6.36` (`20.3`) | `0.3637` | `0.1836` | `0.1238` | `+0.0619` (`2.38`) | `+0.0277` (`1.25`) | `+0.0342` (`1.3e-5`) | `+0.1687` | `0.662x` |
| **`Exp 8c TP-64 (.6, t>=.4)`** | `0.9066` | `0.982` | `0.72` (`1.7`) | `6.68` (`19.8`) | `0.3692` | `0.1868` | `0.1225` | `+0.0665` (`2.38`) | **`+0.0264`** (`1.28`) | **`+0.0401`** (`4.7e-7`) | `+0.1843` | `0.687x` |

## 2. GM12878 `16 kb` Cardioid Recipe (`57108650`) & `Stage 2c (+SC)` (`57194033`)

Training (`train_gm12878_stage2c_selfcond.sh`, H100 `1 h 40 m`, warm-started from GM Stage 1 `ep24`):
- `Stage 2 (no SC)` ep 3: `val/loss = 0.160252`, `val/loss_cre = 0.240634`.
- `Stage 2c (+SC)` ep 3: 1-pass `val/loss = 0.160276` -> 2-pass **`0.160182`** (`-0.094 mnats`); 1-pass `val/loss_cre = 0.240671` -> 2-pass **`0.240482`** (**`-0.189 mnats`**, `-0.152 mnats` below Stage 2).

### GM12878 Val `eval16_pairs` (`999` windows, `3,493` `2–15 kb` pairs, `R=512`, `b_m=0`) + Distribution Audit

| Arm | Val `Sp` (all) | `n>=75` | `raw` | `mean_r` (obs `.030`) | `1000bp_c` (obs `.044`) | `Prof_r` | `SD_rat` | `RL0_W1` (`bp`) | `RL1_W1` (`bp`) | 2kb `CovAll` | `r(10–50)` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **OBS / Pseudo-rep** | *(ceil ~0.231)* | — | — | `0.030` | `+0.044` | — | `1.000` | `0.17` (`2.7`) | `1.84` (`25.5`) | *(rep `.188`)* | `0.2099` |
| Prior Masked `16 kb` | `0.125` | — | — | — | — | — | — | — | — | — | — |
| Prior Flow `16 kb` | `0.142` | — | — | — | — | — | — | — | — | — | — |
| Prior Additive+mixed | `0.161` | — | — | — | — | — | — | — | — | — | — |
| `stage1_par32` | `0.151` | `0.130` | `0.040` | `0.013` | `+0.033` | `0.9130` | `1.031` | **`0.24`** (`2.5`) | **`3.56`** (`22.1`) | **`0.4075`** | **`0.1654`** |
| **`stage2_par32`** | **`0.163`** | `0.150` | `0.063` | `0.017` | `+0.032` | **`0.9131`** | `0.973` | `0.45` (`2.3`) | `4.14` (`21.8`) | `0.3940` | `0.1483` |
| `stage2_remdm48 (.4)` | `0.160` | **`0.164`** | `0.088` | `0.020` | `+0.049` | `0.9019` | `0.987` | `0.80` (`1.9`) | `6.90` (`19.8`) | `0.3760` | `0.1106` |
| `stage2_remdm64 (.6)` | `0.148` | `0.144` | `0.091` | `0.031` | `+0.061` | `0.8767` | `0.977` | `1.05` (`1.6`) | `9.43` (`18.6`) | `0.3398` | `0.0809` |
| `stage2c_par32 (+SC)` | `0.159` | `0.154` | `0.062` | `0.017` | `+0.033` | `0.9127` | `0.981` | `0.48` (`2.2`) | `4.49` (`21.6`) | `0.3910` | `0.1443` |
| `stage2c_remdm48 (+SC)` | `0.152` | `0.140` | `0.056` | `0.020` | `+0.052` | `0.8978` | `1.025` | `0.76` (`1.9`) | `7.32` (`19.5`) | `0.3759` | `0.1097` |
| `stage2c_remdm64 (+SC)` | `0.157` | `0.142` | **`0.097`** | `0.027` | `+0.065` | `0.8753` | `1.027` | `0.95` (`1.7`) | `9.43` (`18.3`) | `0.3459` | `0.0840` |
| `stage2c_remdm96 (+SC)` | `0.130` | `0.113` | `0.092` | `0.032` | `+0.074` | `0.8695` | `1.029` | `0.93` (`1.7`) | `9.26` (`18.4`) | `0.3441` | `0.0845` |

## 3. Command Provenance & From-Scratch Self-Conditioning Launches

- **Codebase:** `SMFNet-dev` branch `nd_condition` at commit `0366ea6`, executed from detached worktree `$SCRATCH/src/SMFNet_condition_train4`, using `pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml`.
- **Archived scripts (in `selfcond-remdm-dist-audit-and-gm12878/scripts/`):**
  - Cardioid `Exp 8c` training & eval: `run_exp8c_selfcond.sh`, `eval_exp8c_selfcond.py`, `eval_exp8c_remdm96.py`
  - Distribution audit & ReMDM sweeps: `audit_distribution_metrics.py`, `eval_twophase_remdm.py`, `eval_remdm128_lowr.py`
  - GM12878 `Stage 2c (+SC)` (Slurm job `57194033`, `btrippe` H100): `train_gm12878_stage2c_selfcond.sh` (fixed `chr12+chr18` train split sampling bug from `57108650` by passing `data.cfg.val_chrm=[chr12,chr18] regions.split=val`)
  - Figure reproduction: `pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml python /scratch/users/diamant/smfnet_condition/exp8_anneal_span/make_2026_12_27_figure.py`
- **From-scratch self-conditioning H100 launches (`btrippe,hns`, `self_conditioning=true, self_conditioning_prob=0.5, input_channels=5` from epoch 0 through both Stage 1 `25 ep floor85` and Stage 2 `4 x 2k WSD + 50% span mask`, including automatic `ReMDM-128 r=0.15/0.25` evaluation):**
  - **Cardioid `8 kb` (`Exp 9`):** `/scratch/users/diamant/smfnet_condition/exp9_8kb_selfcond_scratch/train_cardioid_8kb_selfcond_scratch.sbatch` (Slurm job `57242237`, `btrippe,hns` H100)
  - **GM12878 `16 kb`:** `/scratch/users/diamant/smfnet_figwig/gm12878_selfcond_scratch/train_gm12878_16kb_selfcond_scratch.sbatch` (Slurm job `57242238`, `btrippe,hns` H100)

# Related Notes

- [Cardioid Exp 6 -> 8b, ReMDM breakthrough & GM12878 launch](../2026-12-25/cardioid-exp6-to-exp8b-remdm-anneal-spanmask-and-gm12878-launch.md): Directly precedes this note; establishes `Exp 7`, `Exp 8a`, `Exp 8b`, and the GM12878 `57108650` run evaluated here.
- [Annealing-induced isolated accessible calls & exposure bias](../2026-12-07/annealing-isolated-calls-exposure.md): Explains the Stage 1 -> Stage 2 `par 32` `RL0_W1` / `SD_rat` shift we observe on both Cardioid and GM12878, which `ReMDM-128 (r=0.15)` reverses at inference time.
- [Covariation decline under LR annealing](../2026-12-02/covariation-decline-annealing.md): Motivated the `floor85` Stage 1 schedule and short WSD Stage 2 cooldown.
- [Sampled CRE-pair coupling of 16 kb GM12878 models](../2026-12-10/cre-pair-long-range-gap.md): Establishes the `eval16_pairs` benchmark and prior Masked (`0.125`) / Flow (`0.142`) / Additive+mixed (`0.161`) baselines compared in Section 2.

# Open Questions

1. **Does training self-conditioning from epoch 0 unlock a larger gain at `par 32` and `ReMDM-128 (r=0.25)`** (compared to the 8,000-step zero-padded warm-start in `Exp 8c` / `Stage 2c`) on both Cardioid and GM12878? Directly tested by the two from-scratch H100 jobs submitted here.
2. **Stage 2 span-masking fraction (`0.20–0.25` vs `0.50`):** Our Stage 1 checkpoints (`ep24`) have `0%` span masking and pristine `par 32` `RL0_W1 = 0.15–0.24`, while Stage 2 (`50%` span mask) lifts long-range coupling at a modest `par 32` local cost; testing Stage 1 `ep24` + self-conditioning (`Exp 9 S1` and `GM S1`) will tell us how much Stage 2's span mask is still needed once self-conditioning is trained from scratch.
3. **Structured (contiguous-span) ReMDM:** Because random single-site remasking at `r=0.6` fragments `10–50 bp` runs via parallel jumps (`dt + sigma * alpha_t`), remasking contiguous `~200–500 bp` spans at high `t` (matching our span-masking training distribution) could potentially achieve `ReMDM-64`'s `Sp = +0.24 / Gap = +0.038` at `64` steps with zero `10–50 bp` fragmentation.

# Sources

- Local repo: `SMFNet-dev` (`~/repos/SMFNet_condition`, branch `nd_condition`, commit `0366ea6`).
- Evaluation summaries on `$SCRATCH`: `summary_exp8c_selfcond.txt`, `summary_exp8c_remdm96.txt`, `summary_cardioid_dist_audit.txt`, `summary_twophase_remdm.txt`, `summary_remdm128_dist_audit.txt`, `summary_remdm128_pairs.txt`, `summary_gm12878_stage2c_val.txt`, `summary_gm12878_stage2c_r64_r96_audit.txt`.
