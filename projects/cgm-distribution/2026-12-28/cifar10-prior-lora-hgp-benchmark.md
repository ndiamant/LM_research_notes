---
title: "CIFAR-10 Flow Matching post-training: Prior-LoRA HGP vs. Velocity-LoRA baselines across reward RL and kCGM"
date: 2026-12-28
project: cgm-distribution
agent: antigravity
status: complete
sources:
  - /home/users/diamant/repos/cgm_final/cgm/flow_matching/README.md
  - /home/users/diamant/repos/cgm_final/cgm/flow_matching/cifar10/stage2_pilot.py
  - /scratch/users/diamant/cifar10_fm_hgp/outputs/stage2_pilot_jpeg_compress/results.json
  - /scratch/users/diamant/cifar10_fm_hgp/outputs/task2_cat_dog/results.json
  - /scratch/users/diamant/cifar10_fm_hgp/outputs/task3_kcgm_airplane_ship/results.json
tags:
  - flow-matching
  - prior-lora-hgp
  - cifar10
  - reward-finetuning
  - kcgm
  - velocity-lora
---

# Summary

Evaluated **Prior-LoRA HGP** (frozen pretrained velocity field $v_{\text{pre}}$, $K=5$ stationary OU prior with $\sigma_k$-scaled LoRA residual difference) against **Latent Surrogate + SNIS**, **Low-Rank Gaussian Prior**, **Best-of-N**, and parameter-matched **Velocity-LoRA** baselines (**RAM**, **DiffusionNFT**, **CV-MD**) on pretrained CIFAR-10 OT-CFM (`ebisen1444/flow-matching-cifar10-lecture`, `35.75M` params) across three real-data tasks: black-box JPEG compressibility (`jpeg_compress`), multimodal semantic reward (`cat_dog`), and distributional `kCGM` calibration (`kcgm_airplane_ship`).

Across all three tasks, **Prior-LoRA HGP** trains **2–4× faster in outer ODE rollouts** than Velocity-LoRA baselines, preserves **low-NFE (10-step) ODE straightness** (near-zero 40-step vs. 10-step FID gap), and prevents off-manifold reward hacking on black-box JPEG compression where `DiffusionNFT` and `CV-MD` collapse into blank flat color patches (`FID > 360`). During implementation we also identified and fixed a critical **reparameterized Path-KL Jacobian cancellation bug** (`v_base` detachment inside `path_kl_to_p0`) and backported it to `flow_matching/lora_hgp.py`.

# Key Points

- **Pretrained checkpoint selection**: `ebisen1444/flow-matching-cifar10-lecture` (`torchcfm` OT-CFM UNet, `FID40 = 20.40`, `FID10 = 22.81`) outperformed `Dinghuai/flow-matching-cifar10` (`diffusers` UNet, `FID40 = 26.63`, `FID10 = 29.92`) in Stage-1 verification and was used for all Tasks 1–3.
- **Anti-reward-hacking on black-box JPEG compression (Task 1)**: At `lam = 0.02` (`pKL = 3.23 nats`), `Prior-LoRA HGP` matches `Best-of-16` (`843.7 B` vs. `842.7 B`, `-116 B` from `959.5 B` base) at `1×` inference cost and `0` test-time reward calls while generating sharp on-manifold objects on clean skies/water (`FID40 = 54.91`, `FID10 = 55.14`, `+0.23` gap). In contrast, `vel_cvmd_vreg005` (`FID40 = 362.5`) and `vel_nft_vreg010/002` (`FID40 = 414.6 / 495.0`) reward-hacked into blank flat color squares, and `vel_ram_lam0008` visually blurred/desaturated textures.
- **Nonlinear prior advantage**: `Prior-LoRA HGP` (`-116 B` at `pKL = 3.23`) outperformed both a `rank=32` `Low-Rank Gaussian Prior` (`-5.6 B` at `KL = 0.59`, `20×` weaker) and a from-scratch ConvNet `Latent Surrogate + SNIS` (`-33.2 B`, which saturated early on `x_0`).
- **2–4× faster rollout convergence & 10-NFE preservation on Tasks 2 & 3**:
  - On `cat_dog` (`R = log(p_cat + p_dog)`), `hgp_t015_lam05` reached `target_p = 85.6%` (`R = -1.037`, `FID40 = 84.47`, `FID10 = 85.83`, `+1.36` gap vs. `+4.45` for `vel_ram_lam1`) `2–3×` faster in outer rollouts than velocity baselines.
  - On `kcgm_airplane_ship` (`50% airplane, 50% ship`, unbiased `energy_distance_kernel`), `hgp_t015_lam0015` drove `MMD²` from `0.5920 -> 0.08` in `<1,000` rollouts (vs. `3,000–4,000` for `RAM`/`NFT`/`CV-MD`), finishing at `MMD² = 0.0253`, `target_p = 84.9%`, `min_mode_share = 0.490`, `FID40 = 85.68`, `FID10 = 86.45` (`+0.77` gap).
- **Critical `path_kl_to_p0` Jacobian bug fix**: Wrapping `v_base = v_pre(u_scaled, t_probe)` in `torch.no_grad()` inside `compute_raw_and_scaled_delta` drops $-\partial v_{\text{pre}} / \partial u_k$ when $u_k(\phi)$ depends on $\phi$ ($k \ge 1$ in reparameterized `path_kl_to_p0`), injecting a huge phantom UNet Jacobian gradient (`grad_norm` exploded `5.2 -> 260`, pushing JPEG *up* `959 -> 999 B`). Enabling input grad on `v_base` whenever `torch.is_grad_enabled() and u_scaled.requires_grad` (with base params frozen) restored exact finite-difference gradients (`rel_err = 6.47e-5`).

# Details

## Setup & Evaluation Protocol

- **Base model**: `ebisen1444/flow-matching-cifar10-lecture` (`35.75M` params, `[-1, 1]` scaling).
- **Budget & parity**: `10,240` outer ODE rollouts (`B = 64`), `rank = 16` LoRA adapters on identical UNet `Conv2d`/`Conv1d`/`Linear` layers for both `Prior-LoRA HGP` and `Velocity-LoRA` (`RAM` exact Eq. 17, `DiffusionNFT`, `CV-MD`).
- **Evaluation**: `2,048` deterministic midpoint ODE samples at both `40` steps and `10` steps, measuring Inception-v3 FID vs. 10k CIFAR-10 test set, AlexNet intra-sample LPIPS diversity, black-box JPEG q=80 byte size, and `chenyaofo/pytorch-cifar-models` `cifar10_resnet20` class probabilities / unbiased energy-distance `MMD²`.
- **Stage-1 sanity checks**: Verified bit-identical base ODE (`ode_max_diff = 0.0`), exact zero init residual and Path-KL (`init_delta_max = 0.0`, `init_path_kl = 0.0`), `Path-KL` finite-difference gradient check (`rel_err = 6.47e-5`), and peak VRAM `11.4 GB` on a single NVIDIA L40S (`46 GB`).

## Task 1: Black-Box JPEG Compressibility (`jpeg_compress`)

| Method | `FID40` (↓) | `FID10` (↓) | `JPEG` bytes (↓) | `LPIPS` (↑) | `KL / pKL` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `base` | `20.65` | `23.16` | `959.5` | `0.495` | — |
| `hgp_t015_lam002` | `54.91` | `55.14` | **`843.7`** | `0.482` | `3.23` |
| `hgp_t015_lam0008` | `234.09` | `232.22` | **`718.2`** | `0.288` | `12.44` |
| `hgp_t035_lam0008` | `159.14` | `162.51` | `756.3` | `0.323` | `11.48` |
| `surrogate_snis_lam002` | `25.18` | `26.76` | `926.3` | `0.502` | `1.80` |
| `surrogate_snis_lam0008` | `25.73` | `28.31` | `921.2` | `0.498` | `2.04` |
| `lowrank_gauss_lam002` (`r=32`) | `21.74` | `24.52` | `953.9` | `0.491` | `0.59` |
| `vel_ram_lam002` | `43.70` | `45.04` | `848.9` | `0.510` | — |
| `vel_ram_lam0008` | `150.85` | `151.84` | `756.1` | `0.454` | — |
| `vel_cvmd_vreg005` | `362.49` | `374.49` | `703.4` | `0.353` | — |
| `vel_nft_vreg010` | `414.64` | `428.85` | `675.4` | `0.192` | — |
| `vel_nft_vreg002` | `495.01` | `499.89` | `656.9` | `0.046` | — |
| `best_of_4` *(4× ODE + 4× R)* | `65.42` | — | `897.1` | `0.513` | — |
| `best_of_16` *(16× ODE + 16× R)* | `83.64` | — | `842.7` | `0.526` | — |
| `best_of_64` *(64× ODE + 64× R)* | `132.04` | — | `806.0` | `0.511` | — |

![CIFAR-10 Task 1 JPEG compressibility results and training curves](cifar10-prior-lora-hgp-benchmark/jpeg_compress_summary.png)

*Prior-LoRA HGP achieves strong JPEG compression matching Best-of-16 at 1× inference cost with sharp on-manifold images, whereas DiffusionNFT and CV-MD collapse into flat color squares (`FID > 360`).*

## Task 2: Multimodal Semantic Reward (`cat_dog`)

| Method | `R` (↑) | `target_p` (↑) | `min_mode_share` (↑) | `FID40` (↓) | `FID10` (↓) | `LPIPS` | `pKL` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `base` | `-8.330` | `19.9%` | `0.424` | `20.65` | `23.16` | `0.495` | — |
| `hgp_t015_lam1` | `-2.331` | `72.1%` | `0.345` | `60.68` | `63.72` | `0.443` | `2.63` |
| `hgp_t015_lam05` | `-1.037` | `85.6%` | `0.302` | `84.47` | `85.83` | `0.427` | `4.45` |
| `surrogate_snis_lam1` | `-6.925` | `30.5%` | `0.426` | `24.15` | `27.96` | `0.481` | — |
| `vel_ram_lam1` | `-1.284` | `78.7%` | `0.464` | `66.74` | `71.19` | `0.444` | — |
| `vel_nft_vreg005` | `-0.375` | `91.4%` | `0.453` | `96.39` | `99.18` | `0.418` | — |
| `vel_cvmd_vreg005` | `-0.296` | `94.1%` | `0.372` | `99.12` | `100.43` | `0.401` | — |

![CIFAR-10 Task 2 cat/dog semantic reward results and training curves](cifar10-prior-lora-hgp-benchmark/cat_dog_summary.png)

*Prior-LoRA HGP reaches 85.6% cat+dog probability 2–3× faster in outer rollouts than velocity baselines while preserving 10-step ODE fidelity (`+1.36` FID gap vs. `+4.45` for RAM).*

## Task 3: Distributional `kCGM` Calibration (`kcgm_airplane_ship`)

| Method | `MMD²` (↓) | `target_p` (↑) | `min_mode_share` (↑) | `FID40` (↓) | `FID10` (↓) | `LPIPS` | `pKL` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `base` | `0.5920` | `18.6%` | `0.490` | `20.65` | `23.16` | `0.495` | — |
| `hgp_t015_lam005` | `0.0620` | `75.5%` | `0.494` | `66.66` | `66.94` | `0.454` | `2.52` |
| `hgp_t015_lam0015` | `0.0253` | `84.9%` | `0.490` | `85.68` | `86.45` | `0.428` | `3.94` |
| `surrogate_snis_lam005` | `0.4595` | `28.7%` | `0.494` | `24.42` | `26.47` | `0.494` | — |
| `vel_ram_lam005` | `0.0734` | `73.6%` | `0.465` | `55.13` | `59.31` | `0.488` | — |
| `vel_nft_vreg005` | `0.0092` | `92.0%` | `0.476` | `87.98` | `89.00` | `0.457` | — |
| `vel_cvmd_vreg005` | `0.0074` | `93.1%` | `0.481` | `94.11` | `94.70` | `0.445` | — |

![CIFAR-10 Task 3 kCGM airplane/ship calibration results and training curves](cifar10-prior-lora-hgp-benchmark/kcgm_airplane_ship_summary.png)

*Under the exact same unifying kCGM witness objective, Prior-LoRA HGP drops unbiased MMD² from `0.592 -> 0.08` in under 1,000 rollouts (3–4× faster than velocity baselines) while maintaining a balanced 49%/51% airplane/ship split and `<0.8` 10-step ODE FID gap.*

## Command Provenance

- **Environment**: `/scratch/users/diamant/cifar10_fm_hgp/venv` (inheriting `/home/groups/btrippe/diamant/miniforge/envs/edm2` with `torch 2.6.0+cu124`, `diffusers==0.37.0`, `torchcfm==1.0.7`, `POT`, `lpips==0.1.4`, `torch-fidelity==0.4.0`), `HF_HOME` and `TORCH_HOME` under `/scratch/users/diamant/cifar10_fm_hgp/`.
- **Code**: `flow_matching/cifar10/{base_fm,unet_lora,prior_lora_hgp,rewards_and_metrics,trainers,stage1_verify,stage2_pilot,test_cifar10_components}.py` and patched `flow_matching/lora_hgp.py` in `/home/users/diamant/repos/cgm_final/cgm` (branch `nd_prior_flow`).
- **Verification & Runs**:
  ```bash
  # Unit tests (Path-KL finite-diff rel_err = 6.47e-5) & Stage 1 checkpoint check
  /scratch/users/diamant/cifar10_fm_hgp/venv/bin/python flow_matching/cifar10/test_cifar10_components.py
  /scratch/users/diamant/cifar10_fm_hgp/venv/bin/python flow_matching/cifar10/stage1_verify.py

  # Tasks 1–3 (10,240 outer rollouts, rank=16, 2048-sample eval at 40 & 10 midpoint ODE steps)
  /scratch/users/diamant/cifar10_fm_hgp/venv/bin/python flow_matching/cifar10/stage2_pilot.py --task jpeg_compress --total-rollouts 10240 --rank 16
  /scratch/users/diamant/cifar10_fm_hgp/venv/bin/python flow_matching/cifar10/stage2_pilot.py --task cat_dog --total-rollouts 10240 --rank 16 --tag task2
  /scratch/users/diamant/cifar10_fm_hgp/venv/bin/python flow_matching/cifar10/stage2_pilot.py --task kcgm_airplane_ship --total-rollouts 10240 --rank 16 --tag task3
  ```
- **Figure provenance**: Embedded PNGs quantized to 256 colors from `/scratch/users/diamant/cifar10_fm_hgp/outputs/{stage2_pilot_jpeg_compress,task2_cat_dog,task3_kcgm_airplane_ship}/summary_plot.png`.

# Related Notes

- [FlowMol v1 QM9 Prior-LoRA HGP vs. CV-MD-CE](flowmol-qm9-prior-lora-hgp-vs-cvmd-ce.md): Extends Prior-LoRA HGP and velocity baselines from 2D images to 3D SE(3)-equivariant molecular Flow Matching, uncovering a smooth-3D-geometry vs. chaotic-discrete-graph regime boundary.
- [WVS pluralistic alignment pilots](../2026-12-18/wvs-pilot-results.md): Related `kCGM` distributional calibration comparison against mirror descent and training-free baselines on discrete survey distributions.

# Open Questions

- Does `Latent Surrogate + SNIS` become competitive on CIFAR-10 if the surrogate reuses frozen UNet features (similar to `Prior-LoRA`) instead of training a small ConvNet from scratch on raw $x_0$?
- How does `Variant A` (Decoupled Bregman Prox-REINFORCE) compare against 1-step REINFORCE on CIFAR-10 at very small rollout budgets (`1k–3k` rollouts)?
- Does adding a `Flow-GRPO` (reverse-time Tweedie SDE) curve alongside `RAM`/`DiffusionNFT`/`CV-MD` show an SDE-to-ODE inference gap on Tasks 1–3?

# Sources

- Repo plan & synthetic ablations: `/home/users/diamant/repos/cgm_final/cgm/flow_matching/README.md`
- Pretrained CIFAR-10 OT-CFM checkpoint: `ebisen1444/flow-matching-cifar10-lecture` (Hugging Face)
- CIFAR-10 ResNet-20 classifier: `chenyaofo/pytorch-cifar-models`
- Raw experiment JSONs & sample grids: `/scratch/users/diamant/cifar10_fm_hgp/outputs/{stage1_verify,stage2_pilot_jpeg_compress,task2_cat_dog,task3_kcgm_airplane_ship}/`
