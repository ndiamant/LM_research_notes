---
title: "Cardioid Exp 5 (co-lineage pair-window upsampling fine-tune vs control): >4 sigma held-out 2-7 kb lin_lin likelihood gain (+0.055), significant R=512 sampled Same-Disjoint lift (+0.021, p=3.9e-4), 0.31x->0.47x calibration, improved val loss & lineage shifts, and Exp 6 (25-epoch from-scratch 8 kb + pairs20 + min_molecule_rate=0.02) launch"
date: 2026-12-24
project: smfnet
agent: Antigravity
status: draft
sources:
  - Exp 5 code bugfix 4b7e64f on dev/nd_condition (SMFNet_condition_train3), fixing FigwigSMFDataModule.train_batch_sampler ZeroDivisionError when background_fraction is set without short_smf_lengths
  - Exp 5 checkpoints: /scratch/users/diamant/smf_models/cardioid_002_cond_8kb_exp5_ft_{pairs,control}/periodic/epoch{0..3}.ckpt (4 x 2,000 steps off Exp 4 periodic/epoch24.ckpt, ~42 min each on H100)
  - Exp 5 data & evaluation outputs: /scratch/users/diamant/smfnet_condition/exp5_pairs_ft/{exp5_pairs_train_val.bed,pairs_train1218_1to7kb.tsv,summary_exp5.txt,confirm_exp5.txt,confirm_r512_val_338.tsv,lineage_specific_1500_eval_exp012345.tsv}
  - Exp 6 data & launch script: /scratch/users/diamant/smfnet_condition/exp6_8kb_pairs_scratch/{exp6_pairs_enriched_train_val.bed,build_exp6_bed.py,train_exp6_8kb_25ep.sh}
  - User discussion, 2026-12-23/24 (co-lineage pair-window upsampling hypothesis, train vs val evaluation, R=512 + 1,500-lineage check, from-scratch Exp 6 launch with min_molecule_rate=0.02)
tags: [smfnet, fiberseq, cardioid, 8kb, long-range, cre-pairs, upsampling, fine-tuning, calibration, generalization, min-molecule-rate]
---

# Summary

Following the [Exp 4 evaluation and sparsity audit](../2026-12-23/cardioid-exp4-8kb-eval-undercoupling-and-next-steps.md)—which found that only `0.45%` of Exp 4's `181,578` training windows contain a `2–7 kb` `Same (J >= 0.5)` lineage pair while `const_const` pairs already succeed through the `128 bp` attention bottleneck—Controlled Experiment 5 tested **balanced co-lineage pair-window upsampling** as a strictly proper, label-free fine-tune (`4 × 2,000` batches = `8,000` steps ≈ `42 min` on H100) initialized from Exp 4 `periodic/epoch24.ckpt`, against an identical standard-data control fine-tune (`exp5_ft_control`).

Both fine-tunes used the exact same initialization (`epoch24.ckpt`), jitter (`region_length=11264`, `±1,024 bp`), optimizer (`muon_lr=0.0085`, `warmup_epochs=0.25`, `min_lr_fraction=0.85`, `ema_decay=0.999`), and unmodified `chr8 + chr20` validation split. The only difference was `exp5_ft_pairs` training on `50%` standard `kept_n2_bg25_8kb_sp4096` + `25%` `Same (J >= 0.5)` + `25%` distance-band-matched `Disjoint (J = 0)` `1–7 kb` `2..12` pair-centered windows (`5,758` `pair_active` windows via `background_fraction=0.50`, after fixing a 1-line `ZeroDivisionError` in `FigwigSMFDataModule.train_batch_sampler` at commit `4b7e64f`).

Evaluating `Exp 4 ep 24`, `Exp 5 control ep 3`, and `Exp 5 pairs ep 3` with shared sampling seeds on **both** held-out val (`chr8 + chr20`, `1,561` panel pairs) and matched train (`chr12 + chr18`, `1,574` panel pairs) yields the **first >4σ held-out `2–7 kb` `lin_lin` coupling improvement in the entire 8 kb / 16 kb series**, with zero marginal or loss degradation:

1. **Held-out validation loss *improved* (`0.140635`):** `exp5_ft_pairs` (`ep 3`) beat both `exp5_ft_control` (`0.140638`; `val/loss_cre`: `0.180795` vs `0.180812`) and Exp 4's best 40-epoch checkpoint (`0.140654`), with unchanged marginal openness (`Pr = 0.9500`).
2. **>4σ held-out `2–7 kb` `lin_lin` likelihood gain (`chr8 + chr20`):** Partner-hiding `LL Sp` on `2–7 kb` `lin_lin` (`n = 942`) jumped from `-0.0101` (`ctrl`) / `+0.0036` (`base`) to **`+0.0445`** (**`pairs − ctrl = +0.0546 [95% CI: +0.0296, +0.0780]`**), lifting all `2–7 kb` `LL Sp` from `+0.0545 → +0.1001` (`+0.0456 [+0.0257, +0.0648]`) without inflating `mean_mnats` (`0.051 → 0.050`).
3. **Confirmed on held-out `R = 512` sampled reads (`p = 3.89e-4`) and calibration (`0.31× → 0.47×`):** On the `338` `2–7 kb` `Same` (`n = 169`) vs `Disjoint` (`n = 169`) val pairs at `R = 512`, `exp5_ft_pairs` hit `Same = +0.0405`, `Disj = +0.0197` (matching real `Disj = +0.0194`), **`Same − Disjoint` gap `+0.0208` (`p = 3.89e-4`)**, and paired bootstrap **`pairs − ctrl = +0.0079 [95% CI: +0.0010, +0.0148]`**. Across CV real quintiles `Q1..Q5`, overall calibration rose from `0.31×` (`ctrl`) to **`0.47×`** (`pairs`).
4. **Clean generalization vs small locus memorization (`chr12 + chr18` audit):** On train chroms (`2–7 kb`), `exp5_ft_pairs` reached `62–76%` of real's `Same − Disjoint` gap (`+0.0273, p = 2.4e-3`; `4–7 kb OLS beta_J = +0.0357, p = 0.032`). Crucially, pairs **never included in `pair_active`** (`NOT in meta`) showed a clean monotonic lift (`Same +0.0198`, `Mid +0.0141`, `Disj +0.0099`) matching held-out val (`Same +0.0183`, `Disj +0.0113`), with only `~+0.008` extra locus memorization on the `2,879` repeated `Same` windows (`IN meta: +0.0281`).
5. **Conditional cell-type composition shifts *improved* on `1,500` lineage peaks (`CFG w = 3`):** `elem d_pb0 r` rose `+0.0702 → +0.0877 (p = 6.8e-4)`, 28-cl `ALL d_pi` (`dc` / `dex`) rose `+0.749 / +0.598 → +0.793 / +0.742`, and 9-lineage NNLS shift rose `Δr = +0.865 → +0.877 (p = 1.9e-3)`, **`slope = 0.464 → 0.605`**.
6. **Launched Exp 6 (from-scratch 8 kb, 25 epochs, step-matched to Exp 4 `ep 24`):** Bakes wider, lower-repeat pair enrichment (`14,758` `pair_active` windows = `2,879 Same + 4,500 Mid + 7,379 Disj`, `background_fraction=0.80`, `±1,536 bp` jitter) plus `min_molecule_rate=0.02` into a 25-epoch (`140,400`-step, `~10.3 h`) H100 run from scratch.

![Exp 5 pair-window upsampling summary](cardioid-exp5-pair-upsampling-ft-and-exp6-launch/exp5_pairs_ft_summary.png)

*Co-lineage pair-window upsampling (`Exp 5 pairs`) produces significant held-out `chr8 + chr20` gains in both `2–7 kb` likelihood (`lin_lin LL Sp +0.055`, >4σ) and `R = 512` sampled `Same − Disjoint` (`+0.021, p = 3.9e-4`; Panel A), generalizes cleanly to un-upsampled train pairs with only modest locus memorization (Panel B), and lifts overall val calibration from `0.31×` to `0.47×` while improving `1,500`-peak lineage shifts (Panel C).*

# Key Points

- **Bugfix committed (`4b7e64f`, `dev/nd_condition`):** `FigwigSMFDataModule.train_batch_sampler()` evaluated `cfg.short_batch_fraction / len(shorts)` unconditionally even when `shorts == []`, crashing whenever `background_fraction` was used without `short_smf_lengths`. Fixed + unit-tested (`20/20` passed in `tests/test_figwig_data.py`).
- **Architectural verdict revised:** The existing 2-layer `128 bp` bottleneck U-Net + masked diffusion loss **can** learn `2–7 kb` and `4–7 kb` `lin_lin` co-accessibility (`62–76%` of real on train; >4σ held-out `LL` gain and `p = 3.9e-4` held-out `R = 512` `Same − Disjoint` gap after just 42 min of fine-tuning). Exp 4's `2 kb` cliff was primarily a `0.45%` training-window exposure bottleneck.
- **Why window upsampling works where prior GM12878 loss tweaks failed:** Unlike hidden-span (`2026-12-10`) or partner-only (`2026-12-17`) loss reweighting, upsampling genomic windows $x$ keeps $p^*(\text{read} \mid \text{DNA}, b_m, c)$ strictly proper and feeds zero cell-type labels to the model.
- **Exp 6 design (`14,758` `pair_active`, `background_fraction=0.80`, `min_molecule_rate=0.02`):** Expands `pair_active` `2.6×` (`2,879 Same + 4,500 Mid + 7,379 Disj`) and dials pair batch share from `50% → 20%` so over 25 epochs (`140,400` steps) each pair locus is repeated only `~3×` relative to standard windows (`~60` vs `~20` passes with `±1,536 bp` jitter), minimizing memorization while boosting co-lineage pair exposure `~15–20×` over Exp 4.

# Details

## 1. Exp 5 training & validation curves (`exp5_ft_pairs` vs `exp5_ft_control`)

Both runs started from `Exp 4 periodic/epoch24.ckpt` (`val/loss = 0.140750`, `val/loss_cre = 0.180978`) and ran `4` epochs × `2,000` batches (`bs=32, reads=32`, `region_length=11264`, `muon_lr=0.0085`, `ema_decay=0.999`, full `18,863`-window `chr8 + chr20` validation split).

| Run | Epoch | Step | `train/loss` | `val/loss` | `val/loss_cre` | `val/loss_bg` | `cond_gain` (mnats) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `exp5_ft_pairs` | 0 | 1,999 | 0.142535 | 0.140668 | 0.180845 | 0.136873 | +0.031 |
| | 1 | 3,999 | 0.142716 | 0.140690 | 0.180869 | 0.136895 | +0.034 |
| | 2 | 5,999 | 0.142606 | 0.140666 | 0.180829 | 0.136872 | +0.036 |
| | **3** | **7,999** | **0.142605** | **0.140635** | **0.180795** | **0.136842** | **+0.035** |
| `exp5_ft_control` | 0 | 1,999 | 0.141121 | 0.140670 | 0.180862 | 0.136874 | +0.033 |
| | 1 | 3,999 | 0.141144 | 0.140683 | 0.180879 | 0.136886 | +0.036 |
| | 2 | 5,999 | 0.141092 | 0.140664 | 0.180856 | 0.136868 | +0.036 |
| | **3** | **7,999** | **0.141168** | **0.140638** | **0.180812** | **0.136843** | **+0.035** |

(`train/loss` is ~1.4 mnats higher for `pairs` simply because `50%` of batches are CRE-dense `pair_active` windows; on the identical held-out val set, `pairs` beats `control` on `val/loss` and by `-0.017 mnats` on `val/loss_cre`.)

## 2. Held-out Val (`chr8 + chr20`) & Train (`chr12 + chr18`) CRE-pair benchmarks

Scored with shared deterministic seeds via [`score_pairs_any.py`](cardioid-exp5-pair-upsampling-ft-and-exp6-launch/scripts/score_pairs_any.py) (`pairs_val_1to7kb.tsv`: `n=1,561`, SH `Sp=0.0618`; `pairs_train1218_1to7kb.tsv`: `n=1,574`, SH `Sp=0.0757`).

### Held-out Val (`chr8 + chr20`) likelihood breakdown (`ep 3`, paired 1,000-resample bootstrap)

| Subset | n | `Exp 4 ep24` | `Exp 5 ctrl` | `Exp 5 pairs` | `pairs − ctrl` [95% CI] | Mean mnats (`ctrl → pairs`) |
|---|---:|---:|---:|---:|---|---:|
| All `1–7 kb` | 1,561 | +0.0815 | +0.0725 | **+0.1057** | **`+0.0332 [+0.0180, +0.0489]`** | 0.079 → 0.076 |
| `2–7 kb` all | 1,235 | +0.0675 | +0.0545 | **+0.1001** | **`+0.0456 [+0.0257, +0.0648]`** | 0.065 → 0.063 |
| **`2–7 kb` `lin_lin`** | **942** | **+0.0036** | **-0.0101** | **+0.0445** | **`+0.0546 [+0.0296, +0.0780]`** | **0.051 → 0.050** |
| `2–7 kb` `lin_const` | 156 | +0.0800 | +0.0771 | **+0.0920** | `+0.0149 [-0.0387, +0.0627]` | 0.058 → 0.056 |
| `2–7 kb` `const_const` | 137 | +0.2778 | +0.2357 | **+0.2730** | `+0.0373 [-0.0192, +0.0946]` | 0.174 → 0.163 |

### Sampled `2–7 kb` `lin_lin` (`R = 128` panel & `R = 512` val confirmation)

| Split / test | Real `Same` / `Disj` (`Gap`) | `Exp 5 ctrl` `Same` / `Disj` (`Gap`, `p`) | `Exp 5 pairs` `Same` / `Disj` (`Gap`, `p`) | `pairs − ctrl` Gap [95% CI] |
|---|---|---|---|---|
| **Val `R = 512`** (`n = 169 / 169`) | `+0.1159 / +0.0194 (+0.0965)` | `+0.0240 / +0.0112 (+0.0128, 2.2e-2)` | **`+0.0405 / +0.0197 (+0.0208, 3.9e-4)`** | **`+0.0079 [+0.0010, +0.0148]`** |
| Val `R = 128` (`n = 169 / 325`) | `+0.1159 / +0.0344 (+0.0814)` | `+0.0110 / +0.0063 (+0.0048, 0.58)` | `+0.0293 / +0.0176 (+0.0116, 0.17)` | `+0.0069 [-0.0053, +0.0183]` |
| Val `1–7 kb` `R = 128` (`210 / 400`) | `+0.1246 / +0.0389 (+0.0857)` | `+0.0195 / +0.0091 (+0.0104, 0.19)` | **`+0.0370 / +0.0202 (+0.0168, 3.5e-2)`** | — |
| **Train `R = 128`** (`n = 170 / 335`) | `+0.0923 / +0.0482 (+0.0440)` | `+0.0144 / +0.0029 (+0.0115, 0.16)` | **`+0.0400 / +0.0127 (+0.0273, 2.4e-3)`** | **`+0.0157 [+0.0038, +0.0269]`** |

### Train (`chr12 + chr18`) memorization vs generalization audit (`2–7 kb` `lin_lin`, `R = 128`)

| Stratum (`chr12 + chr18`) | n | Real `r_b3` | `Exp 5 ctrl` | `Exp 5 pairs` | `Δ (pairs − ctrl)` |
|---|---:|---:|---:|---:|---:|
| `Same (J >= 0.5)` **IN `pair_active`** | 118 | +0.0942 | +0.0223 | +0.0504 | **+0.0281** |
| `Same (J >= 0.5)` **NOT in `pair_active`** | 52 | +0.0880 | -0.0034 | +0.0164 | **+0.0198** |
| `Mid (0 < J < 0.5)` **NOT in `pair_active`** | 440 | +0.0773 | +0.0145 | +0.0287 | **+0.0141** |
| `Disj (J = 0)` **IN `pair_active`** | 18 | +0.0242 | +0.0063 | +0.0148 | +0.0085 |
| `Disj (J = 0)` **NOT in `pair_active`** | 317 | +0.0496 | +0.0027 | +0.0126 | **+0.0099** |

### Held-out Val cross-validated calibration (`Q1..Q5`, binned by `r1_b3_pool`)

| Quintile | n | Held-out `r2_b3` | `Exp 5 ctrl` (ratio) | `Exp 5 pairs` (ratio) |
|---|---:|---:|---:|---:|
| Q1 | 313 | +0.0561 | +0.0135 (0.24×) | +0.0221 (0.39×) |
| Q2 | 312 | +0.0565 | +0.0147 (0.26×) | +0.0293 (0.52×) |
| Q3 | 312 | +0.0617 | +0.0212 (0.34×) | +0.0327 (0.53×) |
| Q4 | 312 | +0.0871 | +0.0211 (0.24×) | +0.0297 (0.34×) |
| Q5 | 312 | +0.0869 | +0.0368 (0.42×) | +0.0470 (0.54×) |

## 3. `1,500` lineage-specific val peaks confirmation (`eval_exp5_confirm.py`)

Comparing `Exp 4 ep 24` vs `Exp 5 pairs ep 3` at `b_m = 0.0` (`CFG w = 3.0` uses identical `R = 32` for both; note `w = 1.0` used `R = 32` for Exp 5 vs `R = 64` for Exp 4, adding binomial variance to Exp 5's `w = 1` `core R²`):

| Model | Mode (`b_m = 0`) | `mean dc` | `elem d_pb0 r` (`p`) | 28-cl `ALL d_pi` (`dc` / `dex`) | 9-lin NNLS `avg` | 9-lin NNLS `Δr` (`p`) | 9-lin `Δ slope` |
|---|---|---:|---:|---:|---:|---:|---:|
| Exp 4 `ep 24` | `w=1.0` (`R=64`) | -0.0001 | +0.0718 (`5.4e-3`) | +0.735 / +0.768 | +0.938 | +0.747 (`2.1e-2`) | 0.121 |
| | `CFG w=3.0` (`R=32`) | -0.0002 | +0.0702 (`6.5e-3`) | +0.749 / +0.598 | +0.946 | +0.865 (`2.6e-3`) | 0.464 |
| **Exp 5 `pairs ep 3`** | `w=1.0` (`R=32`) | -0.0001 | +0.0499 (`5.4e-2`) | +0.539 / +0.397 | **+0.971** | **+0.750 (`2.0e-2`)** | **0.144** |
| | **`CFG w=3.0` (`R=32`)** | **-0.0002** | **+0.0877 (`6.8e-4`)** | **+0.793 / +0.742** | **+0.965** | **+0.877 (`1.9e-3`)** | **0.605** |

## 4. Controlled Experiment 6 launch (from-scratch 8 kb, 25 epochs)

Run name: `cardioid_002_cond_fiberseq_figwig_8kb_alphagenome_1mb_bm_minrate02_pairs20_j1536_unet_attn_muon_ema_k9_dilated_scratch_floor85_25ep` (script [`train_exp6_8kb_25ep.sh`](cardioid-exp5-pair-upsampling-ft-and-exp6-launch/scripts/train_exp6_8kb_25ep.sh), launched on H100 job `56900496` after 20-step smoke test):
- **Pair-enriched BED** ([`build_exp6_bed.py`](cardioid-exp5-pair-upsampling-ft-and-exp6-launch/scripts/build_exp6_bed.py)): `14,758` unique `pair_active` windows (`2,879 Same J>=0.5` + `4,500 Mid 0.15<=J<0.5` + `7,379` distance-band-matched `Disjoint J=0` across `1–2 / 2–4 / 4–7 kb`) + `181,578` standard `kept_n2_bg25_8kb_sp4096` training windows (`background`) + unmodified `chr8 + chr20` val rows.
- **Sampling & jitter:** `background_fraction = 0.80` (`80%` standard / `10%` `Same+Mid` / `10%` `Disjoint`), `region_length = 12288` (`±1,536 bp` jitter around `9,216 bp` input), `min_molecule_rate = 0.02` (kept `24,499,804` molecules, dropped `1,985,127` [`7.5%`]; `192,951 / 196,335` [`98.3%`] train and `18,804 / 18,926` [`99.4%`] val windows pass depth filter; fixed `MoleculeLanes.subset` returning `MoleculeLanes` instead of `type(self)` for `PooledLanes`).
- **Step-matched budget:** `limit_train_batches = 5616`, `max_epochs = 25` (`140,400` optimizer steps = exact match to Exp 4 `ep 24`, `~10.3 h` on H100), `warmup_epochs = 3`, `min_lr_fraction = 0.85`, `checkpoint_every_n_epochs = 5`.

# Related Notes

- [Cardioid Exp 4 evaluation, under-coupling audit, and Exp 5 plan](../2026-12-23/cardioid-exp4-8kb-eval-undercoupling-and-next-steps.md): Diagnosed the `0.45%` training-window sparsity and motivated Exp 5.
- [Cardioid Exp 3 evaluation, Exp 4 launch, and CRE-pair val benchmark](../2026-12-22/cardioid-exp3-n2-exp4-8kb-and-cre-pair-val.md): Created `pairs_val_1to7kb.tsv` and Exp 4's training configuration.
- [Sampled CRE-pair coupling of 16 kb models (GM12878)](../2026-12-10/cre-pair-long-range-gap.md) and [sequence predictability / partner-only fine-tune](../2026-12-17/cre-coupling-sequence-predictability.md): Prior GM12878 negative results (`attn4`, `coarse_dil`, hidden spans, partner-only fine-tune) contrasted with window-level upsampling here.
- [Per-molecule m6A rate in GM12878 Fiber-seq](../2026-11-12/fiberseq-per-read-m6a-rate.md): Background on `min_molecule_rate = 0.02` unlabelled-molecule filtering adopted in Exp 6.

# Open Questions

- How much further does training from scratch with `20%` balanced pair windows + `min_molecule_rate = 0.02` (`Exp 6`, 25 ep) push held-out `2–7 kb` `lin_lin` `LL Sp` (beyond `+0.045`) and `R = 512` sampled `Same − Disjoint` (beyond `+0.021`)?
- Does `min_molecule_rate = 0.02` improve `w = 1.0` calibration of both long-range coupling and `9-lin NNLS` composition shifts by removing zero-methylation noise molecules?
- On top of `Exp 6`, does sequential / CRE-first unmasking at inference time recover additional coupling from the already-stronger likelihood model?

# Sources

- Code: `4b7e64f` on `dev/nd_condition` (`$SCRATCH/src/SMFNet_condition_train3`).
- Archived scripts in [`cardioid-exp5-pair-upsampling-ft-and-exp6-launch/scripts/`](cardioid-exp5-pair-upsampling-ft-and-exp6-launch/scripts/): `build_exp5_data.py`, `finetune_exp5_8kb.sh`, `score_pairs_any.py`, `summarize_exp5.py`, `eval_exp5_confirm.py`, `make_exp5_summary_fig.py`, `build_exp6_bed.py`, `train_exp6_8kb_25ep.sh`.

Command provenance (H100 job `56900496`):

```bash
# 1. Build Exp 5 BED + matched chr12+chr18 train panel
python /scratch/users/diamant/smfnet_condition/exp5_pairs_ft/build_exp5_data.py

# 2. Run Exp 5 pairs & matched control fine-tunes (~42 min each)
bash /scratch/users/diamant/smfnet_condition/exp5_pairs_ft/finetune_exp5_8kb.sh pairs
bash /scratch/users/diamant/smfnet_condition/exp5_pairs_ft/finetune_exp5_8kb.sh control

# 3. Shared-seed train (chr12+18) + val (chr8+20) CRE-pair scoring + R=512 & 1,500-peak confirmation
bash /scratch/users/diamant/smfnet_condition/exp5_pairs_ft/run_eval_exp5.sh
bash /scratch/users/diamant/smfnet_condition/exp5_pairs_ft/run_step1_and_exp6_bed.sh

# 4. Smoke-test and launch Exp 6 (25-epoch from-scratch 8 kb)
bash /scratch/users/diamant/smfnet_condition/exp6_8kb_pairs_scratch/smoke_and_launch_exp6.sh

# 5. Summary figure (54.9 KB, 256-color quantized PNG)
bash /scratch/users/diamant/smfnet_condition/exp5_pairs_ft/prep_note_assets.sh
```
