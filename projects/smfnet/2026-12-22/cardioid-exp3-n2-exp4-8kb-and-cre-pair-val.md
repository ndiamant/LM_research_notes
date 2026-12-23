---
title: "Cardioid Exp 3 (n_sets>=2 + 0.25 bg, 1 kb, W&B xfl01bab) evaluation (+8.3/+10.9 pp R^2 on 2..8 lineage peaks, beats Exp 2 on both val sets, trades off kept_n10 diff r 0.145->0.107), Exp 4 (8 kb SMF + +-3.5 kb jitter, 40 ep, W&B uvkxxe0u) launch, and held-out chr8+chr20 1-7 kb CRE-pair validation benchmark (19,996 clean pairs, 15,879 in 2-7 kb, 604 p<0.01 positives, pooled SH=0.067 / ceiling ~0.354, Same-Disjoint gap +0.093 at 2-4 kb and +0.056 at 4-7 kb)"
date: 2026-12-22
project: smfnet
agent: Antigravity
status: draft
sources:
  - Prior note: projects/smfnet/2026-12-21/cardioid-1mb-ag-and-bm-ablations.md
  - Prior note: projects/smfnet/2026-12-20/scatac-vs-fiberseq-accessibility-and-cardioid-cellstate-coupling.md
  - Prior note: projects/smfnet/2026-11-16/long-range-evaluation-suite.md
  - Code branch: kundajelab/SMFNet-dev branch nd_condition commit a34b489 (detached worktree $SCRATCH/src/SMFNet_condition_train3)
  - W&B runs: Exp 3 (xfl01bab, Slurm 56638525), Exp 4 (uvkxxe0u, Slurm 56746591)
  - Training scripts: $SCRATCH/smfnet_condition/train_cardioid_cond_1mb_ag_bm_n2_bg25_scratch_100ep.sbatch, $SCRATCH/smfnet_condition/train_cardioid_cond_8kb_1mb_ag_bm_n2_bg25_scratch_40ep.sh
  - Region sets: $SCRATCH/smfnet_condition/regions_ci_v1/{kept_n2_bg25,kept_n2_bg25_8kb_sp4096}/kept_windows.bed
  - Eval & val-pair outputs: $SCRATCH/smfnet_condition/{eval_1mb_bm_n2_v1,cre_pairs_val_8kb}/
  - Archived scripts: cardioid-exp3-n2-exp4-8kb-and-cre-pair-val/scripts/
tags: [smfnet, fiberseq, cardioid, long-range, 8kb, cre-pairs, cell-state, ablation, labelling-efficiency, alphagenome]
---

# Summary

Completed three milestones on the day-3.5 cardioid conditional Fiber-seq series (`002_3` father vs `002_1` proband, `chr8 + chr20` val, `chr1/3/6` test untouched):

1. **Controlled Experiment 3 (`1 Mb AG + clamped pooled b_m + kept_n2_bg25`, 1 kb SMF, 100 epochs, W&B `xfl01bab`, Slurm `56638525`) — completed & evaluated:**
   - Expanded active training windows from `ci_n10` (`n_sets >= 10`, `1:1` bg, `272.6k` train) to `ci_n2` (`n_sets >= 2`, `--exclude-peaks ci_consensus_500bp.bed`, `--background-ratio 0.25`, `372.2k` train, `145.4k` steps, `11 h 23 m` on H100; best ckpt `epoch99-step145400.ckpt`).
   - **Beats Exp 2 on BOTH held-out val sets** in the 2×2 likelihood matrix (`kept_n10`: `0.15983 -> 0.15982`, `xent_m0.8-1.0: 0.22965 -> 0.22948`, CRE condition gain `+0.1143 -> +0.1175`; `kept_n2_bg25`: `0.15610 -> 0.15606`, `val/loss_cre: 0.18370 -> 0.18363`).
   - **Large gains on `1,500` clean lineage-specific peaks (`2 <= n_sets <= 8`):** between-region `core vs p_b0` **`R² = 0.497 -> 0.580 (+8.3 pp)`**, `π_e vs pi_mix` **`R² = 0.286 -> 0.395 (+10.9 pp)`**, 9-lineage average NNLS `Pr = 0.965 -> 0.974`, per-element RAW `d_pb0` `+0.066 -> +0.083` (`w=1`) / `+0.092 -> +0.106` (`CFG w=3`), and best RAW `dex_CFG w=3` 28-cluster shift (`r = +0.904, p = 4.1e-11`).
   - **Trade-off & amplitude finding:** diluting `kept_n10` from `100%` to `46%` of active windows lowered `kept_n10` differential `r(core)` (`0.145 -> 0.107` at `CFG w=3`) and 10-region PDF contrast (`6–7/9` right sign vs `8/9` in Exp 2), and confirmed that the `~4×` amplitude shrinkage of `w=1.0` lineage shifts (`slope = 0.21–0.28`, rising to `0.54–0.59` at `CFG w=3`) is *not* caused by missing `2..9` peaks.
2. **Controlled Experiment 4 (`8 kb` SMF scaling of Exp 3, 40 epochs, W&B `uvkxxe0u`, Slurm `56746591`) — launched on H100:**
   - Strictly incremental step (`1 kb -> 8 kb` SMF): exact Exp 3 model (`1 Mb AG` `strand` + clamped pooled `b_m` per-level FiLM + `condition` FiLM, `dna_flank = 512`, `model_input_length = 9216`, `72 × 128 bp` bins), thinned `kept_n2_bg25` to `>= 4,096 bp` spacing (exact 50% max overlap at 8 kb; `179,711` train / `18,863` val passing `min_read_fraction = 0.75` and `>= 10` reads/condition), plus `region_length = 16384` (`±3.5 kb` jitter, `jitter_retries = 3`) to avoid center-position bias.
   - `bs=64` hit OOM at `76.6 / 79.1 GiB` during inductor backward compile; **`bs=32, reads=32`** (matching 1 kb's `8.4M` sites/step, `47.1 GiB` VRAM, `90%` H100 util) runs at `~27 min/epoch` (`~18 h` for 40 epochs; `checkpoint_every_n_epochs=5` to compare epoch 24 vs epoch 39). 1-hour check-in: `ep 0 -> 1` `val/loss: 0.14536 -> 0.14296`.
3. **Held-out `chr8 + chr20` `1–7 kb` Cardioid CRE-pair validation benchmark (`pairs_val_1to7kb.tsv`) — built on CPU:**
   - **`19,996` clean (`n_sets >= 2`, 100% excluded from `b_m`) pairs** (`15,879` strictly in **`2–7 kb`**), median `69` pooled (`002_3 + 002_1`) spanning molecules, `831` (`4.2%`, `604` in `2–7 kb`) `p < 0.01` positives using **cubic global `b_m` + condition indicator** (`r_b3_pool`, avoiding `cre_pairs.py`'s local `level` bias).
   - Pooling lifted split-half reliability `3.2×` (`Sp = 0.021 -> 0.067`, theoretical ceiling `~0.354`, matching GM12878's `~0.33`).
   - Strong, statistically clean `Ci_*` Jaccard `Same (J >= 0.5) - Disjoint (J = 0)` co-accessibility gap in every distance band on held-out `chr8 + chr20`: **`+0.097` (`1–2 kb`, `p=1.1e-3`)**, **`+0.093` (`2–4 kb`, `p=1.0e-5`)**, **`+0.056` (`4–7 kb`, `p=2.2e-3`)**, and **`+0.071` (`2–7 kb`, `p=2.8e-7`)**, with a balanced `1,561`-pair sampling panel and ready-to-run scorer ([score_cardioid_cre_pairs_8kb.py](cardioid-exp3-n2-exp4-8kb-and-cre-pair-val/scripts/score_cardioid_cre_pairs_8kb.py)).

![Exp 3 lineage-peak accuracy gain and chr8+chr20 1-7 kb CRE-pair Jaccard staircase](cardioid-exp3-n2-exp4-8kb-and-cre-pair-val/exp3_and_val_cre_pairs_8kb.png)

*Left (A): Exp 3 (`n_sets >= 2`, `0.25` bg) delivers a sharp jump in between-region accessibility `R²` (`+8.3 pp` core, `+10.9 pp` `π_e`) and per-element differential accuracy on `1,500` held-out `2 <= n_sets <= 8` lineage peaks. Right (B): The new pooled `chr8 + chr20` `1–7 kb` CRE-pair val set (`19,996` clean pairs) exhibits a clear `Ci_*` Jaccard `c_cell` co-accessibility staircase across `1–2 kb`, `2–4 kb`, and `4–7 kb`.*

# Key Points

## 1. Exp 2 (`kept_n10`) vs Exp 3 (`kept_n2_bg25`) apples-to-apples comparison

| Benchmark / Metric (`chr8 + chr20`, `b_m = 0.0`) | Exp 2 (`kept_n10`, ep 96) | **Exp 3 (`kept_n2_bg25`, ep 99)** |
| --- | ---: | ---: |
| `val/loss` on `kept_n10` (`28,512` reg) / `xent_m0.8-1.0` | `0.15983` / `0.22965` | **`0.15982` / `0.22948`** |
| `val/loss` on `kept_n2_bg25` (`39,365` reg) / `val/loss_cre` | `0.15610` / `0.18370` | **`0.15606` / `0.18363`** |
| CRE condition gain (`kept_n10` / `kept_n2_bg25`, mnats) | `+0.1143` / `+0.0824` | **`+0.1175` / `+0.0859`** |
| **`1,500` `2..8` lineage peaks:** `core vs p_b0` `Pr / R²` | `0.788 / 0.497` | **`0.809 / 0.580`** (`+8.3 pp`) |
| **`1,500` `2..8` lineage peaks:** `π_e vs pi_mix` `Pr / R²` | `0.734 / 0.286` | **`0.753 / 0.395`** (`+10.9 pp`) |
| **`1,500` `2..8` peaks:** per-elem RAW `d_pb0 r` (`w=1` / `CFG w=3`) | `+0.066` / `+0.092` | **`+0.083` / `+0.106`** |
| **`1,500` `2..8` peaks:** 28-cl RAW `dex_CFG w=3` vs all `2..8` `d_pi` | `+0.852` | **`+0.904`** (`p=4.1e-11`) |
| **`1,500` `2..8` peaks:** 9-lin NNLS `avg Pr` / `Δcore` (`w=1` / `w=3` slope) | `0.965` / **`+0.972` (`0.28`→`0.59`)** | **`0.974`** / `+0.786` (`0.21`→`0.54`) |
| **`2,500` `kept_n10`:** partial `r(core)` / `r(win)` (`CFG w=3`) | **`+0.1450` / `+0.1407`** | `+0.1066` / `+0.1275` |
| **`2,500` `kept_n10`:** `20q/8q` `dom - nondom` (`w=1` / `CFG w=3`) | **`+0.0067` / `+0.0160`** | `+0.0037` / `+0.0108` |
| 10-region comparison PDF right absolute sign | **`8 / 9`** | `6–7 / 9` |

## 2. Exp 4 (`8 kb`, 40 epochs) design & read-depth audit
- **Why `min_read_fraction = 0.75` is required at 8 kb (`chr20.molecules.npz` audit):**
  - `002_3` median read length `11,435 bp` (`70.9% >= 9,282 bp`); `002_1` median `13,080 bp` (`78.3% >= 9,282 bp`).
  - Full-span `9,282 bp` median depth is only `15` (`002_3`) / `17` (`002_1`) — dropping half the genome at `>= 32` pooled. With `min_read_fraction = 0.75` (`>= 6,144 bp` of the `8,192 bp` SMF window), median depth jumps `2.3×` to `38` / `34` (`94.2% >= 16` per condition), and **`179,711 / 181,578` (`99.0%`)** of thinned train windows pass `>= 32` pooled and `>= 10` per condition.
- **Window thinning (`kept_n2_bg25_8kb_sp4096`):** Greedy thinning of `kept_n2_bg25` (active prioritized, then background `>= 4,096 bp` from kept active/bg) yields `255,378` windows (`181,578` train: `148,408` active + `33,170` bg [`18.3%`]; `18,926` val) — exact 50% max overlap at 8 kb.
- **Steps & plateau check:** `179,711 / 32 = 5,616` steps/epoch (`3.86×` Exp 3's steps/ep because `bs` dropped `8×` while windows dropped `2×`). Thus **25 epochs (`140k` steps)** matches Exp 3's optimizer updates (`145k`), and running **40 epochs (`225k` steps, `checkpoint_every_n_epochs=5`)** tests whether long-range coupling plateaus at epoch 25 or keeps climbing.

## 3. Held-out `chr8 + chr20` `1–7 kb` CRE-pair validation benchmark (`pairs_val_1to7kb.tsv`)

| Distance band | Total val pairs | Sampling panel | Positive (`p < 0.01`) | Med pooled mols | Split-half `Sp` | `Lin-Lin J=0` vs `J>=0.5` (`r_b3_pool`) | `Same - Disjoint` gap (`p`) |
| --- | ---: | ---: | ---: | ---: | ---: | --- | --- |
| `1–2 kb` | `4,117` | `326` | `227` | `89` | `0.077` | `+0.0638` (`761`) vs `+0.1605` (`41`) | **`+0.0968 ± 0.0541`** (`1.1e-3`) |
| `2–4 kb` | `6,429` | `498` | `301` | `77` | `0.072` | `+0.0489` (`1,478`) vs `+0.1418` (`70`) | **`+0.0929 ± 0.0385`** (`1.0e-5`) |
| `4–7 kb` | `9,450` | `737` | `303` | `57` | `0.059` | `+0.0412` (`1,940`) vs `+0.0975` (`99`) | **`+0.0563 ± 0.0352`** (`2.2e-3`) |
| **All `2–7 kb`** | **`15,879`** | **`1,235`** | **`604`** | `64` | `0.064` | `+0.0445` (`3,418`) vs `+0.1159` (`169`) | **`+0.0713 ± 0.0262`** (`2.8e-7`) |

- Overall `Lin-Lin` `J` staircase across `1–7 kb` (naturally distance-matched at `med_dist = 3.75–3.88 kb`): `J = 0` (`r_b3 = +0.048`, `OR = 2.07`) → `0 < J < 0.35` (`+0.068`, `OR = 2.27`) → `0.35 <= J < 0.70` (`+0.100`, `OR = 3.07`) → `J >= 0.50` (`+0.125`, `OR = 3.81`) → `J >= 0.70` (`+0.145`, `r_open = +0.187`, `OR = 7.32`). `Lin-Const`: `+0.061` (`OR = 1.10`); `Const-Const`: `+0.102` (`OR = 2.17`).

# Details

## Commands and provenance

All commands used the shared pixi env (`--manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml`, `PIXI_CACHE_DIR=$SCRATCH/pixi-cache`, `CONDA_OVERRIDE_CUDA=12.0`) and detached worktree `$SCRATCH/src/SMFNet_condition_train3` (`a34b489`):

```bash
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH
export PIXI_CACHE_DIR=$SCRATCH/pixi-cache CONDA_OVERRIDE_CUDA=12.0
PIXI="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
S=projects/smfnet/2026-12-22/cardioid-exp3-n2-exp4-8kb-and-cre-pair-val/scripts

# 1. Build kept_n2_bg25 (Exp 3) & submit 100-ep H100 run (Slurm 56638525, W&B xfl01bab)
sbatch /scratch/users/diamant/smfnet_condition/train_cardioid_cond_1mb_ag_bm_n2_bg25_scratch_100ep.sbatch

# 2. Evaluate Exp 3 vs Exp 0/1/2 (2x2 val loss, 2,500 kept_n10, 1,500 2..8 peaks, 10-page PDF)
PYTHONPATH=$HOME/repos/SMFNet_condition/src $PIXI python $S/eval_exp3_all.py
PYTHONPATH=$HOME/repos/SMFNet_condition/src $PIXI python /scratch/users/diamant/smfnet_condition/eval_1mb_bm_n2_v1/plot_val_examples_1mb_bm_n2.py

# 3. Launch Exp 4 (8 kb, 40 ep, +-3.5 kb jitter, bs=32, H100 job 56746591, W&B uvkxxe0u)
bash /scratch/users/diamant/smfnet_condition/train_cardioid_cond_8kb_1mb_ag_bm_n2_bg25_scratch_40ep.sh

# 4. Build chr8+chr20 1-7 kb CRE-pair val set (CPU, 153 s) & score Exp 4 checkpoints when ready
PYTHONPATH=$HOME/repos/SMFNet_condition/src CUDA_VISIBLE_DEVICES="" $PIXI python $S/build_cardioid_cre_pairs_val.py
PYTHONPATH=$HOME/repos/SMFNet_condition/src $PIXI python $S/score_cardioid_cre_pairs_8kb.py \
  --checkpoint <ckpt> --out-prefix $SCRATCH/smfnet_condition/cre_pairs_val_8kb/scores_<tag> --reads 128
```

# Related Notes

- [Controlled 1 kb cardioid conditional ablations (Exp 0 -> Exp 1 -> Exp 2)](../2026-12-21/cardioid-1mb-ag-and-bm-ablations.md): Direct predecessor establishing Exp 0–2 baselines, the `n_sets` threshold audit, and the `1,500`-peak lineage benchmark extended to Exp 3 here.
- [scATAC vs b_m-controlled Fiber-seq accessibility and cardioid cell-state coupling](../2026-12-20/scatac-vs-fiberseq-accessibility-and-cardioid-cellstate-coupling.md): Source of `elements_19autosomes.pkl`, the cubic global `b_m` (`r_b3`) methodology, the `n_sets = 1` `b_m` catch, and the 19-autosome `Ci_*` Jaccard `c_cell` finding turned into our val CRE-pair benchmark here.
- [Long-range evaluation suite for 16 kb models](../2026-11-16/long-range-evaluation-suite.md): Source of the GM12878 `cre_pairs.py` noise-masking protocol, jitter/position-bias findings, and epoch-5..25 plateau check applied to Exp 4.

# Open Questions

- **Exp 4 plateau & `2–7 kb` coupling (pending ~18 h training):** Compare `periodic/epoch24.ckpt` vs `epoch39` on `score_cardioid_cre_pairs_8kb.py` (broken down by `1–2 kb`, `2–4 kb`, `4–7 kb`) to test (a) whether Exp 4 learns genuine `2–7 kb` `c_cell` Jaccard co-accessibility in both partner-hiding likelihood and `b_m = 0` generated reads, and (b) whether long-range coupling plateaus by epoch 25.
- **Next hygiene upgrades after Exp 4:** Filter out unlabelled / low-`b_m` molecules (`min_molecule_rate = 0.02`), optionally refit `cardioid_pooled_eff` masking `n_sets >= 1` (`ci_consensus_500bp.bed`), and evaluate whether `short_smf_lengths` is needed if evaluating the 8 kb checkpoint at 1 kb.

# Sources

- Checkpoints (90-day scratch purge risk):
  - Exp 3: `$SCRATCH/smf_models/cardioid_002_cond_fiberseq_figwig_alphagenome_1mb_bm_n2_bg25_unet_attn_muon_ema_k9_dilated_scratch_floor85_100ep/epoch99-step145400.ckpt`
  - Exp 4 (training): `$SCRATCH/smf_models/cardioid_002_cond_fiberseq_figwig_8kb_alphagenome_1mb_bm_n2_bg25_jitter_unet_attn_muon_ema_k9_dilated_scratch_floor85_40ep/`
- Scratch evaluation & val-pair artifacts: `$SCRATCH/smfnet_condition/eval_1mb_bm_n2_v1/`, `$SCRATCH/smfnet_condition/cre_pairs_val_8kb/pairs_val_1to7kb.tsv`.
- Archived scripts: [scripts/](cardioid-exp3-n2-exp4-8kb-and-cre-pair-val/scripts/).
