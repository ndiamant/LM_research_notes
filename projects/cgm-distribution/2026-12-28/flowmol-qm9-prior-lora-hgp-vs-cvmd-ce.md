---
title: "FlowMol v1 QM9 post-training: Prior-LoRA HGP on 3D geometry vs. native CV-MD-CE on discrete QED"
date: 2026-12-28
project: cgm-distribution
agent: antigravity
status: complete
sources:
  - /home/users/diamant/repos/cgm_final/cgm/flow_matching/flowmol_qm9/model.py
  - /home/users/diamant/repos/cgm_final/cgm/flow_matching/flowmol_qm9/prior_lora_hgp.py
  - /home/users/diamant/repos/cgm_final/cgm/flow_matching/flowmol_qm9/trainers.py
  - /scratch/users/diamant/flowmol_hgp/outputs/qm9_v1_rg/results.json
  - /scratch/users/diamant/flowmol_hgp/outputs/qm9_v1_qed/results.json
  - /scratch/users/diamant/flowmol_hgp/outputs/qm9_v1_xonly_qed/results.json
  - /scratch/users/diamant/flowmol_hgp/outputs/qm9_v1_ce_anchored_qed/results.json
tags:
  - flow-matching
  - flowmol
  - qm9
  - prior-lora-hgp
  - cv-md-ce
  - 3d-molecules
  - reward-finetuning
---

# Summary

Implemented a pure-PyTorch (zero DGL/Lightning) `strict=True` loader for **FlowMol v1 QM9 (`qm9_gaussian`, `6.70M` params)** and an **E(3)-equivariant `FlowMolPriorLoRAHGP`** wrapping all 168 scalar `nn.Linear` layers, and benchmarked prior-space vs. velocity-space post-training on both **3D molecular geometry (`rg`, radius of gyration)** and **black-box RDKit drug-likeness (`qed`)**.

The experiments expose a sharp **dynamical regime boundary** in mixed continuous/discrete 3D molecular Flow Matching:
1. **Smooth 3D geometry (`rg`)**: Frozen-$v_{\text{pre}}$ `x`-only **`Prior-LoRA HGP`** strongly outperforms all parameter-matched Velocity-LoRA baselines (`Rg: 2.35 -> 2.65 Å` at `lam=0.05` with **lower** 3D MMFF94 strain than base `10.13 vs. 11.06 kcal/mol`, and up to **`3.27 Å`** at `lam=0.01`, beating `Best-of-16` at `2.78 Å`), spontaneously opening compact rings into valid sp-hybridized linear polyynes without stretched-bond artifacts.
2. **Discrete chemical identity (`qed`)**: FlowMol v1's unaligned cosine schedule (`nu_a = nu_c = 2, nu_e = 1.5`) creates a chaotic discrete-graph bifurcation around $t \in [0.4, 0.6]$ where $t=0$ perturbations have near-zero correlation with `QED` (`corr = +0.004`), preventing $t=0$ `Prior-LoRA HGP` from moving `QED` (`0.454 -> 0.461`). Conversely, matching FlowMol's exact native pretraining loss (**Hungarian + Kabsch OT alignment**, **time-scaled weights**, and **Control-Variate Bregman Cross-Entropy `CV-MD-CE`** on raw logits) yields a clean positive control (`QED: 0.454 -> 0.491`, `p90: 0.540 -> 0.592`) while **improving** connected RDKit validity (`98.0% -> 98.6%`) and **lowering** 3D MMFF94 strain (`11.06 -> 10.07 kcal/mol`).

# Key Points

- **Pure-PyTorch FlowMol v1 + E(3)-equivariant LoRA**: Verified `strict=True` checkpoint loading (`98.0%` connected RDKit validity, `99.8%` uniqueness, `11.06 kcal/mol` median MMFF94 strain at 100 ODE steps), exact **SO(3) rotational equivariance** (`max err = 6.53e-8`), and **Path-KL finite-difference gradient accuracy** (`rel_err = 3.53e-3`).
- **3D SE(3) OU schedule rule (`sigma_0 = 0.85`, not `1.0`)**: Setting `sigma_0 = 1.0` ($\alpha_0 = 0$) collapses all atoms onto `(0, 0, 0)`, yielding zero pairwise distances and `NaN` GNN gradients. Using `sigmas = (0.85, 0.60, 0.40, 0.26, 0.16)` preserves the exact stationary $\mathcal{N}(0, I)$ OU reference chain with non-degenerate 3D geometry at every step.
- **Physical anti-reward-hacking on 3D `rg`**:
  - `hgp_t035_lam005` (`pKL = 3.66 nats`) beats `vel_cvmd_vreg005` on every axis (`R100 = 2.532 vs. 2.477`, `Rg_valid = 2.651 vs. 2.604 Å`, `conn = 95.5% vs. 95.1%`, near-zero 25-step drop `2.532 -> 2.529`, and nearly half the 3D MMFF94 strain: **`10.13 vs. 18.22 kcal/mol`**).
  - `hgp_t035_lam002 / lam001` push `Rg_valid` to **`3.21–3.27 Å`** (`+0.91 Å` over base, beating `Best-of-16` at `2.78 Å`) by opening rings (`1.67 -> 0.41` rings/mol) and forming linear conjugated alkynes/polyynes (`triple_bonds/mol: 0.23 -> 1.21`, physical C–C bond length `1.47–1.51 Å`).
  - Repulsive-weight velocity baselines (`vel_ram`, `vel_nft`) collapsed on `rg` (`Rg: 2.35 -> 2.21 Å`, `conn: 79.5%`, `strain: 38.73 kcal/mol`).
- **Root cause of early Path-KL spike on all-4-modality `qed` & LR warmup fix**: In the initial 4-modality `qed` run, `96.6%` of the step 1–4 `pKL` spike (`0.0 -> 1.76 nats`) came from the raw-logit 765-dim `e_upper` edge tensor when AdamW took a full `±lr` sign step on step 1 while `lora_B == 0` ($\nabla_\phi \text{pKL} \equiv 0$). Restricting to `active_modalities = ("x",)` eliminated the spike (`step 2 pKL = 0.02 nats`), and adding a 10-step linear LR warmup (`0.05 * lr -> lr`) cuts the quadratic step-1 jump by `400×` for any future multi-modality runs.
- **Exact Control-Variate Bregman Cross-Entropy (`CV-MD-CE`) solves `qed` cleanly**: Earlier softmax-MSE velocity baselines failed to move `QED`, and under-regularized naive `RW-CE` (`vel_reg = 0.05, lr = 3e-4`) moved `QED_valid` to `0.503` but crashed validity (`68.6%`) and exploded 3D strain (`195.8 kcal/mol`) via self-distillation drift. Introducing exact control-variate discrete CE (`w_b KL(p_birth || p_z) - (w_b - 1) <log p_z, e_y - p_birth>`, identically zero gradient at `w_b = 1`) paired with FlowMol's OT alignment and time scaling lifted `QED` to **`0.4914` (`p90 = 0.5920`)** at **`98.6%` validity** and **`10.07 kcal/mol` strain** (`vel_cvmdce_full_vreg025`).

# Details

## 1. Head-to-Head Benchmark: 3D Radius of Gyration (`rg`)

`9,600` outer ODE rollouts (`B = 64`, `40`-step train ODE), `rank = 8` LoRA (`578k` params = `8.6%`), `active_modalities = ("x",)`, `output_scale = 0.5`, evaluated on `512` molecules at `100` and `25` ODE steps.

| Method | `R100` (↑) | Valid `Rg` (Å ↑) | `Conn100` (↑) | `Uniq` (↑) | **MMFF94 Strain** (↓) | `R25` (↑) | `Conn25` (↑) | `pKL / vMSE` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `base` | `2.3087` | `2.3547` | `98.0%` | `99.8%` | `11.06` | `2.2351` | `95.1%` | — |
| `hgp_t035_lam005` *(frozen $v_{\text{pre}}$)* | `2.5323` | `2.6514` | `95.5%` | `99.8%` | **`10.13`** | `2.5285` | `93.6%` | `3.66` |
| `hgp_t035_lam002` *(frozen $v_{\text{pre}}$)* | `2.9489` | `3.2056` | `92.0%` | `96.6%` | `17.31` | `2.9190` | `91.4%` | `12.35` |
| `hgp_t035_lam001` *(frozen $v_{\text{pre}}$)* | **`2.9997`** | **`3.2678`** | `91.8%` | `93.6%` | `17.37` | `2.8256` | `87.3%` | `14.84` |
| `vel_cvmd_vreg005` | `2.4770` | `2.6041` | `95.1%` | `100.0%` | `18.22` | `2.4335` | `93.2%` | `0.074` |
| `vel_ram_lam01` | `2.2113` | `2.3200` | `95.3%` | `100.0%` | `14.88` | `2.1425` | `92.4%` | `0.112` |
| `vel_ram_lam003` | `1.7595` | `2.2134` | `79.5%` | `100.0%` | `38.73` | `1.6282` | `74.0%` | `0.572` |
| `vel_nft_vreg005` | `2.1640` | `2.3130` | `93.6%` | `100.0%` | `17.10` | `2.0982` | `90.8%` | `0.087` |
| `best_of_4` *(4× ODE + 4× R)* | `2.5555` | `2.5555` | `100.0%` | `100.0%` | `9.50` | — | — | — |
| `best_of_16` *(16× ODE + 16× R)* | `2.7793` | `2.7793` | `100.0%` | `99.6%` | `10.59` | — | — | — |

![FlowMol QM9 Rg head-to-head results and training curves](flowmol-qm9-prior-lora-hgp-vs-cvmd-ce/qm9_rg_summary.png)

*Prior-LoRA HGP smoothly lifts 3D radius of gyration past Best-of-16 (`3.27 Å` vs. `2.78 Å`) while keeping 3D MMFF94 conformational strain lower than base at `lam=0.05` (`10.13` vs. `11.06`) and lower than `vel_cvmd` (`18.22`) even at `3.27 Å`.*

![Generated QM9 molecules from Prior-LoRA HGP at lam=0.05](flowmol-qm9-prior-lora-hgp-vs-cvmd-ce/qm9_rg_mols_hgp_lam005.png)

*At `lam=0.05` (`pKL=3.66 nats`), shaping only $x_0$ causes the frozen FlowMol ODE to open compact rings (`1.67 -> 0.95` rings/mol) into clean extended chains with normal C–C bond lengths (`1.507 Å`).*

![Generated QM9 molecules from Prior-LoRA HGP at lam=0.02](flowmol-qm9-prior-lora-hgp-vs-cvmd-ce/qm9_rg_mols_hgp_lam002.png)

*At `lam=0.02` (`pKL=12.35 nats`), the frozen FlowMol ODE naturally synthesizes rigid linear conjugated alkynes/polyynes (`triple_bonds/mol: 0.23 -> 1.07`, e.g., `CC#CC#CC#CCC`) to match the elongated $x_0$ geometry.*

## 2. Diagnostic & Positive Control: Drug-Likeness (`qed`)

### Dynamical Regime Boundary Probing
- **Perturbation correlation across ODE time**: Perturbing $x_0$ by $\sigma = 0.10$ at $t=0$ yields `corr(QED) = +0.004` (rising to `+0.030` at $t=0.31$, `+0.636` at $t=0.51$, `+0.938` at $t=0.71$), whereas 3D geometry yields `corr(Rg) = +0.582` at $t=0$.
- **Per-modality step-1 KL spike diagnosis** (`active_modalities = ("x","a","c","e")`, `lam=0.015`, `lr=3e-4`): After step 1, `total_pKL = 0.5400` decomposed as `x=0.0001, a=0.0009, c=0.0173, e=0.5217` (`96.6%` in `e_upper`). Removing `(a, c, e)` eliminated the spike (`step 2 pKL = 0.0266 / 0.0170`) and confirmed `x`-only `Prior-LoRA HGP` only nudges `QED` by `+0.005–0.007` (`0.4537 -> 0.4612` at `pKL = 0.27 nats`).

### Native-Loss Velocity Positive Control (`qm9_v1_ce_anchored_qed`)
Matching FlowMol v1's exact pretraining loss (`x.align=true` Hungarian + Kabsch OT, `clamp(alpha/(1-alpha), 0.05, 1.5)` time scaling, raw-logit Cross-Entropy on `a, c, e` + MSE on `x`, `lr = 1e-4`, `target_ess = 0.60`, `4` noise draws/step, `9,600` rollouts):

| Method | `R100` (↑) | Valid `QED` (`p90`) | `Conn100` (↑) | `Uniq` (↑) | **MMFF94 Strain** (↓) | `R25` (`Conn25`) | `refDiv` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `base` | `0.4449` | `0.4537` (`0.5399`) | `98.0%` | `99.8%` | `11.06` | `0.4314` (`95.1%`) | — |
| `hgp_t035_lam001` *(x-only, 6.4k)* | `0.4495` | `0.4612` | `97.5%` | `99.6%` | `10.63` | — | `pKL = 0.27` |
| `vel_rwce_vreg005` *(unanchored, `lr=3e-4`)* | `0.3446` | `0.5026` (`0.5892`) | `68.6%` | `94.6%` | `195.76` | `0.2875` (`56.8%`) | `0.1750` |
| `vel_rwce_vreg1` *(LoRA `r=16`, `lr=1e-4`)* | `0.4487` | `0.4549` (`0.5509`) | `98.6%` | `100.0%` | `16.68` | `0.4191` (`93.8%`) | `0.0017` |
| `vel_cvmdce_vreg025` *(LoRA `r=16`)* | `0.4515` | `0.4623` (`0.5572`) | `97.7%` | `99.8%` | `8.69` | `0.4393` (`95.5%`) | `0.0005` |
| `vel_cvmdce_vreg005` *(LoRA `r=16`)* | `0.4579` | `0.4643` (`0.5516`) | **`98.6%`** | **`100.0%`** | **`8.23`** | `0.4522` (`97.5%`) | `0.0022` |
| **`vel_cvmdce_full_vreg025`** *(full `6.7M`)* | **`0.4846`** | **`0.4914`** (**`0.5920`**) | **`98.6%`** | `99.6%` | **`10.07`** | **`0.4763`** (`96.1%`) | `0.0144` |
| `best_of_4` *(4× ODE + 4× R)* | `0.5260` | `0.5260` | `100.0%` | `100.0%` | `7.80` | — | — |
| `best_of_16` *(16× ODE + 16× R)* | `0.5774` | `0.5774` | `100.0%` | `100.0%` | `7.14` | — | — |

![FlowMol QM9 anchored CV-MD-CE vs RW-CE QED positive control](flowmol-qm9-prior-lora-hgp-vs-cvmd-ce/qm9_qed_cvmdce_summary.png)

*Exact Control-Variate Bregman Cross-Entropy (`vel_cvmdce_full_vreg025`) lifts QED (`0.454 -> 0.491`, `p90 -> 0.592`) in ~2,500 rollouts while improving connected validity (`98.6%`) and 3D MMFF94 strain (`10.07 kcal/mol`), whereas naive `RW-CE` degrades 3D strain even when strongly anchored (`16.68`).*

## Command Provenance

- **Environment**: `/home/groups/btrippe/diamant/miniforge/envs/g2pt/bin/python` (`torch 2.6.0+cu124`, `rdkit 2024.03.2`).
- **Assets**: `Dunni3/FlowMol` v0.1 cloned at `/scratch/users/diamant/flowmol_hgp/FlowMol_v01`; pretrained `qm9_gaussian` checkpoint (`model.ckpt`, `config.yaml`) at `/scratch/users/diamant/flowmol_hgp/qm9_gaussian/`.
- **Code**: `flow_matching/flowmol_qm9/{model,mol_rewards,prior_lora_hgp,trainers,run_qm9_benchmark}.py` in `/home/users/diamant/repos/cgm_final/cgm` (branch `nd_prior_flow`).
- **Key Commands**:
  ```bash
  # Stage-1 verification (ODE parity, SO(3) equivariance, Path-KL finite-diff)
  /home/groups/btrippe/diamant/miniforge/envs/g2pt/bin/python flow_matching/flowmol_qm9/run_qm9_benchmark.py --verify-only --rank 8

  # 3D geometry (rg) head-to-head benchmark
  /home/groups/btrippe/diamant/miniforge/envs/g2pt/bin/python flow_matching/flowmol_qm9/run_qm9_benchmark.py \
    --task rg --active-modalities x --output-scale 0.5 \
    --methods base hgp_t035_lam005 hgp_t035_lam002 hgp_t035_lam001 vel_ram_lam01 vel_ram_lam003 vel_nft_vreg005 vel_cvmd_vreg005 best_of_n \
    --total-rollouts 9600 --batch-size 64 --ode-steps-train 40 --rank 8 --num-eval 512 --lr-prior 1e-3 --lr-vel 2e-4 --tag qm9_v1

  # x-only Prior-LoRA HGP QED check
  /home/groups/btrippe/diamant/miniforge/envs/g2pt/bin/python flow_matching/flowmol_qm9/run_qm9_benchmark.py \
    --task qed --active-modalities x --output-scale 0.5 --methods hgp_t035_lam001 hgp_t035_lam0003 \
    --total-rollouts 6400 --batch-size 64 --ode-steps-train 40 --rank 8 --num-eval 512 --lr-prior 1e-3 --tag qm9_v1_xonly

  # Anchored native CV-MD-CE & RW-CE QED positive control
  /home/groups/btrippe/diamant/miniforge/envs/g2pt/bin/python flow_matching/flowmol_qm9/run_qm9_benchmark.py \
    --task qed --methods base vel_cvmdce_vreg025 vel_cvmdce_vreg005 vel_rwce_vreg1 vel_cvmdce_full_vreg025 \
    --total-rollouts 9600 --batch-size 64 --ode-steps-train 40 --rank 16 --num-eval 512 --lr-vel 1e-4 --tag qm9_v1_ce_anchored
  ```
- **Figure provenance**: Quantized PNGs copied from `/scratch/users/diamant/flowmol_hgp/outputs/{qm9_v1_rg,qm9_v1_ce_anchored_qed}/`.

# Related Notes

- [CIFAR-10 Flow Matching Prior-LoRA HGP benchmark](cifar10-prior-lora-hgp-benchmark.md): Establishes Prior-LoRA HGP and the `v_base` Path-KL Jacobian fix on 2D images before extending to 3D molecules.
- [WVS pluralistic alignment pilots](../2026-12-18/wvs-pilot-results.md): Related distributional calibration and mirror-descent comparison.

# Open Questions

- How does `vel_cvmdce` (with exact OT alignment and native CE + `x` MSE) perform on **`rg`** compared to `Prior-LoRA HGP` — does OT alignment fix the `18.22 kcal/mol` MMFF94 strain increase seen with unaligned `vel_cvmd`?
- Can `Prior-LoRA HGP` also minimize **3D MMFF94 conformational strain / energy** (`-E_strain`, closer to the differentiable energy benchmarks in Adjoint Matching)?
- On purely discrete combinatorial FM (such as Gaussian-prior Sudoku Flow Reasoning Models), how do `Prior-LoRA HGP`, `CV-MD-CE`, and trajectory-level RL compare?

# Sources

- FlowMol v0.1 source & pretrained weights: `https://github.com/Dunni3/FlowMol` (tag `v0.1`), `https://bits.csb.pitt.edu/files/FlowMol/trained_models/qm9_gaussian/`
- Raw experiment JSONs & checkpoints: `/scratch/users/diamant/flowmol_hgp/outputs/{qm9_v1_rg,qm9_v1_qed,qm9_v1_xonly_qed,qm9_v1_ce_anchored_qed}/`
