---
title: "Cardioid Exp 4 (8 kb SMF, 40 ep, W&B uvkxxe0u) evaluation, under-coupling audit, Option A diagnostics, and unsupervised next steps"
date: 2026-12-23
project: smfnet
agent: Antigravity
status: draft
sources:
  - Exp 4 training run (W&B uvkxxe0u, 40 ep, 16 h 24 m on H100, code a34b489 in $SCRATCH/src/SMFNet_condition_train3), /scratch/users/diamant/smf_models/cardioid_002_cond_fiberseq_figwig_8kb_alphagenome_1mb_bm_n2_bg25_jitter_unet_attn_muon_ema_k9_dilated_scratch_floor85_40ep/{periodic/epoch24.ckpt,epoch38-step219024.ckpt,csv/metrics.csv}
  - Held-out chr8+chr20 1–7 kb CRE-pair panel ($SCRATCH/smfnet_condition/cre_pairs_val_8kb/pairs_val_1to7kb.tsv) and Exp 4 ep24/ep38 scores (scores_exp4_ep{24,38}_{likelihood,sampled}.tsv)
  - Option A evaluation outputs ($SCRATCH/smfnet_condition/eval_exp4_8kb_v1/{test1_steps128_2to7kb.tsv,lineage_specific_1500_eval_exp01234.tsv,kept_n10_800_exp4_ep24.tsv})
  - Training-chromosome co-lineage pair density audit on $SCRATCH/smfnet_condition/cardioid_cellstate_eval/elements_19autosomes.pkl and $SCRATCH/smfnet_condition/regions_ci_v1/kept_n2_bg25_8kb_sp4096/kept_windows.bed
  - User discussion, 2026-12-23 (under-coupling mechanisms, unsupervised preference over external supervision, co-lineage pair window upsampling)
tags: [smfnet, fiberseq, cardioid, 8kb, long-range, cre-pairs, calibration, cell-type-composition, under-coupling, upsampling, conditional-generation]
---

# Summary

Controlled Experiment 4 scaled Experiment 3 (`1 Mb` strand-specific AlphaGenome + clamped pooled `b_m` + `ci_n2` active peaks + `0.25` GC-matched background) from `1 kb` to **`8,192 bp` SMF** (`model_input_length=9216`, `dna_flank=512`, `region_length=16384`, `±3.5 kb` jitter, `min_read_fraction=0.75`, `kept_n2_bg25_8kb_sp4096`, `bs=32`, 40 epochs, W&B `uvkxxe0u`). Training finished cleanly in `16 h 24 m` (`best val/loss = 0.140654` at epoch 38, `step 219,024`).

Evaluating `periodic/epoch24.ckpt` (`~10.5 h`) vs `epoch38-step219024.ckpt` on the held-out `chr8 + chr20` `1–7 kb` CRE-pair benchmark (`1,561` panel pairs) and running Option A diagnostics (`128` sample steps, `1,500` `2..8` lineage peaks, `800` stratified `kept_n10` differential regions) establish five results:

1. **Epoch 24 is already the long-range peak.** From epoch 24 to 38, `val/loss` drops only `-0.096 mnats` (`0.140750 → 0.140654`), while every sampled CRE-pair metric peaks at epoch 24 (`All Sp +0.0951 vs +0.0878`; `2–7 kb Sp +0.0876 vs +0.0722`; `lin_lin` matched-OLS Jaccard slope `beta_J` drops `+0.0205 → +0.0021` even as likelihood `beta_J` ticks up `+0.0494 → +0.0580 mnats`). Future 8 kb runs can safely stop at **25 epochs (`~10.5 h`)**.
2. **Marginal lineage accessibility and average cell-type composition are well learned; conditional shift magnitude is softer at `w=1`.** On `1,500` clean `2 <= n_sets <= 8` val peaks (`b_m = 0.0`), Exp 4 `ep 24` hits `core R² = 0.543` (`Pr = 0.799`, beating 100-ep 1 kb Exp 2's `0.497` and close to Exp 3's `0.580`), zero residual `b_m` bias (`mean dc = -0.0001`), 9-lineage mean NNLS composition `r = +0.938` (`w=1`) / `+0.946` (`CFG w=3`), and Proband − Father composition shift direction `r = +0.747` (`w=1`) / **`+0.865` (`CFG w=3, p = 2.6e-3`)** — though raw `w=1` shift amplitude is compressed (`slope = 0.121`, rising to `0.464` at `CFG w=3`). On the stratified `800`-region `kept_n10` differential set, `CFG w=3` recovers `80%` of Exp 3's non-domain differential signal (`partial r(core) = +0.1181, p = 1.1e-3`; `dom − nd = +0.0104`).
3. **Overall sampled coupling is uniformly attenuated at `~0.34×` (unlike GM12878's top-decile-only compression).** Across cross-validated real quintiles (`Q1..Q5` binned by half-1 `r1_b3_pool`), Exp 4 `ep 24` stays at `0.26–0.42×` of held-out `r2_b3_pool` (`mean_samp = +0.0233` vs `mean_real = +0.0685`, ratio `0.340`), with identical attenuation across all distance bands (`1–2 / 2–4 / 4–7 kb` overall).
4. **The `2–7 kb` lineage-specific (`lin_lin`) collapse is a pair-class & extreme-sparsity cliff, not a generic bottleneck failure.** At `2–7 kb`, **`const_const` (`n=137`) already succeeds** through the exact same `128 bp` attention bottleneck (`LL = +0.167 mnats, Sp = +0.278`; `Samp Sp = +0.144 [ep24] / +0.177 [ep38]`, matching GM12878's `0.13–0.17`), and `lin_const` hits `ratio = 0.71, Sp = +0.159`. By contrast, **`lin_lin` (`Same J >= 0.5 − Disjoint J = 0`) drops sharply right at `2 kb`**: `0.42×` of real at `1–2 kb` (`+0.0428` vs `+0.1024`, `p = 0.033`) down to `<0.04×` at `2–7 kb` (`+0.0021` vs `+0.0814`, n.s.), even though likelihood partner-hiding still detects a tiny significant `2–7 kb` Jaccard effect (`beta_J = +0.043 mnats, p = 0.038` at ep 24; `+0.051 mnats, p = 0.017` at ep 38).
5. **128 sample steps recovers only a small fraction; the root cause is extreme training-window sparsity (`~0.45%`), making co-lineage pair-window upsampling the cleanest unsupervised Exp 5.** Increasing `sample_steps` `32 → 128` nudges the `2–7 kb` `Same − Disjoint` gap from `+0.0059 → +0.0167` (`OR 1.27 → 1.62`, `Sp +0.026 → +0.141`, still `p = 0.25` and `<18%` of real `+0.0965`). Auditing `kept_n2_bg25_8kb_sp4096` (`181,578` train windows) shows only **`826` windows (`0.45%`)** contain a `2–7 kb` `Same (J >= 0.5)` `2..8` lineage pair (`~0.8–1.0%` at `2..12`), meaning **only `~0.02–0.03%` (~1 in 4,000) of training reads** ever contain two co-open `2–7 kb` same-lineage CREs.

![Exp 4 8 kb evaluation summary](cardioid-exp4-8kb-eval-undercoupling-and-next-steps/exp4_8kb_eval_summary.png)

*Exp 4 (`8 kb`, `ep 24`) preserves marginal openness and lineage composition shifts (Panel C) and captures `const_const` coupling at `2–7 kb`, but attenuates overall coupling uniformly at `~0.34×` (Panel B) and loses `lin_lin` `Same − Disjoint` specificity past the `2 kb` convolutional horizon even at `128` sampling steps (Panel A).*

# Key Points

- **Training efficiency:** Stop 8 kb runs at **25 epochs (`~140k` steps, `~10.5 h` on H100)**; epochs 25–39 save `<0.1 mnats` val loss and slightly degrade sampled `lin_lin` coupling (consistent with [late-training annealing drift](../2026-12-02/covariation-decline-annealing.md)).
- **Bottleneck proof-of-life:** `const_const` pairs (`2–7 kb`) achieve `LL Sp = +0.278` and `Samp Sp = +0.144–0.177` via the existing 2-layer `128 bp` bottleneck attention, matching GM12878 (`0.13–0.17`). And prior GM12878 ablations ([2026-12-10](../2026-12-10/cre-pair-long-range-gap.md), [2026-12-17](../2026-12-17/cre-coupling-sequence-predictability.md)) already ruled out `attn4`, `unet_coarse_dilations=[2,4,8,16]`, hidden-CRE span masking (`w1/w8`), and partner-only fine-tuning.
- **Why `lin_lin` lags `const_const` by `~10×`:** Only `0.45%` of Exp 4's `181,578` training windows contain a `2–7 kb` `Same (J >= 0.5)` `2..8` pair (and `±3.5 kb` jitter + `4,096 bp` single-peak thinning misses >50% of training `Same` pairs). Within those rare windows, both CREs are co-open in only `~3%` of reads (`~10×` rarer than `const_const`).
- **Leading unsupervised Exp 5 (user proposal):** **Upsample pair-centered `Same (J >= 0.5)` 8 kb windows paired 1:1 with `Disjoint (J = 0)` pair-centered windows** (tighter jitter `±1.5 kb` so both `p` and `q` remain in the 8 kb SMF span), tested first as a fast **3–5 epoch fine-tune off `ep 24` (`~2 h`)** vs a matched standard-data control. Window reweighting keeps $p^*(\text{read} \mid \text{DNA}, b_m, c)$ strictly unbiased and feeds zero cell-type labels to the model.

# Details

## 1. Exp 4 40-epoch training curve

Run: `cardioid_002_cond_fiberseq_figwig_8kb_alphagenome_1mb_bm_n2_bg25_jitter_unet_attn_muon_ema_k9_dilated_scratch_floor85_40ep` (W&B `uvkxxe0u`, code `a34b489`, `181,578` train windows, `5,616` steps/epoch at `bs=32, reads=32`, `~24.6 min/ep` on H100). From `csv/metrics.csv`:

| Epoch | Step | `train/loss` | `val/loss` | `val/loss_cre` | `val/loss_bg` | `val/loss_uncond` | `cond_gain` (mnats) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 5,615 | 0.155989 | 0.145361 | 0.187295 | 0.141401 | 0.145430 | +0.069 |
| 4 | 28,079 | 0.142571 | 0.141648 | 0.182223 | 0.137816 | 0.141687 | +0.039 |
| 9 | 56,159 | 0.141723 | 0.141075 | 0.181429 | 0.137263 | 0.141107 | +0.032 |
| 14 | 84,239 | 0.141409 | 0.140905 | 0.181197 | 0.137100 | 0.140934 | +0.029 |
| 19 | 112,319 | 0.141345 | 0.140801 | 0.181043 | 0.137000 | 0.140835 | +0.034 |
| **24** | **140,399** | **0.141214** | **0.140750** | **0.180978** | **0.136951** | **0.140784** | **+0.034** |
| 29 | 168,479 | 0.141101 | 0.140701 | 0.180911 | 0.136903 | 0.140736 | +0.035 |
| 34 | 196,559 | 0.141095 | 0.140680 | 0.180877 | 0.136884 | 0.140716 | +0.036 |
| **38 (best)** | **219,023** | **0.141089** | **0.140654** | **0.180844** | **0.136858** | **0.140689** | **+0.035** |
| 39 | 224,639 | 0.141025 | 0.140660 | 0.180842 | 0.136864 | 0.140695 | +0.035 |

No overfitting (`val − train = -0.44 mnats` at epoch 38); `98%` of the epoch `0 → 38` validation loss drop occurs by epoch 24.

## 2. Held-out `chr8 + chr20` `1–7 kb` CRE-pair benchmark (`ep 24` vs `ep 38`)

Scored via [`score_cardioid_cre_pairs_8kb.py`](cardioid-exp4-8kb-eval-undercoupling-and-next-steps/scripts/score_cardioid_cre_pairs_8kb.py) on the balanced `1,561`-pair panel (`1,235` in `2–7 kb`; panel split-half `Sp = 0.0618` / noise-free ceiling `0.3413`; `2–7 kb` split-half `Sp = 0.0443` / ceiling `0.2913`). Likelihood scores hide target `p` (`±150 bp`) with partner `q` visible vs hidden (`ll_delta_nats`); sampled scores generate `R = 128` unconditional reads at fixed `b_m = 0.0` (`32` steps).

### Overall & pair-class breakdown (`2–7 kb`)

| Subset | n | Real `r_b3` | ep24 Samp `r` (ratio) | ep24 Samp Sp | ep38 Samp Sp | ep24 LL (mnats) | ep24 LL Sp | ep38 LL Sp |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| All `1–7 kb` | 1,561 | +0.0685 | +0.0233 (0.340×) | **+0.0951** (`1.7e-4`) | +0.0878 (`5.1e-4`) | — | **+0.0815** (`1.3e-3`) | +0.0715 (`4.7e-3`) |
| All `2–7 kb` | 1,235 | +0.0638 | +0.0215 (0.337×) | **+0.0876** (`2.1e-3`) | +0.0722 (`1.1e-2`) | — | **+0.0675** (`1.8e-2`) | +0.0596 (`3.6e-2`) |
| `2–7 kb` `const_const` | 137 | +0.1065 | +0.0414 (0.389×) | +0.1441 | **+0.1765** | +0.167 | **+0.2778** | +0.2294 |
| `2–7 kb` `lin_const` | 156 | +0.0464 | +0.0330 (0.711×) | **+0.1587** | +0.1094 | +0.057 | +0.0800 | +0.0389 |
| `2–7 kb` `lin_lin` | 942 | +0.0605 | +0.0167 (0.276×) | +0.0641 | +0.0460 | +0.048 | +0.0036 | +0.0130 |

AUROC for `p_b3_pool < 0.01` positives (`r > 0`, `n = 90`, `63` in `2–7 kb`) vs `p > 0.20` negatives (`n = 1,073`):
- `ep 24`: `LL = 0.651` (`2–7 kb: 0.621`), `Samp = 0.563` (`2–7 kb: 0.570`).
- `ep 38`: `LL = 0.652` (`2–7 kb: 0.624`), `Samp = 0.581` (`2–7 kb: 0.581`).

### `lin_lin` `Ci_*` Jaccard staircase & matched-OLS slope `beta_J`

Controlling for `distance`, `log(distance)`, `p_b0_p + p_b0_q`, `p_b0_p * p_b0_q`, and `n_sets_p + n_sets_q`:

| Distance band (`lin_lin`) | Real `Same − Disj` (`beta_J`, `p`) | ep24 Samp `Same − Disj` (`beta_J`, `p`) | ep38 Samp `beta_J` (`p`) | ep24 LL `Same − Disj` (`beta_J`, `p`) | ep38 LL `beta_J` (`p`) |
|---|---|---|---|---|---|
| `1–2 kb` (`n=41/75`) | `+0.1024` (`+0.1655`, `9.7e-5`) | **`+0.0428`** (`+0.0611`, `3.6e-2`) | `+0.0389` (`1.8e-1`) | `+0.086 mn` (`+0.081`, `1.7e-1`) | `+0.094` (`1.1e-1`) |
| `2–4 kb` (`n=70/140`) | `+0.1013` | `+0.0040` | — | `+0.028 mn` (`p=0.22`) | `+0.028 mn` (`p=0.27`) |
| `4–7 kb` (`n=99/185`) | `+0.0677` | `+0.0008` | — | `+0.025 mn` (`p=0.19`) | `+0.028 mn` (`p=0.15`) |
| **`2–7 kb` (`n=169/325`)** | **`+0.0814`** (`+0.1292`, `4.6e-9`) | `+0.0021` (`+0.0110`, `4.2e-1`) | `-0.0065` (`6.3e-1`) | `+0.026 mn` (**`+0.0433`, `3.8e-2`**) | **`+0.0509` (`1.7e-2`)** |
| All `1–7 kb` (`n=1,161`) | (`+0.1367`, `2.6e-12`) | (`+0.0205`, `1.0e-1`) | `+0.0021` (`8.7e-1`) | (**`+0.0494`, `1.5e-2`**) | (**`+0.0580`, `4.6e-3`**) |

### Cross-validated calibration audit (uniform `~0.34×` attenuation)

Binning all `1,561` panel pairs into quintiles of half-1 `r1_b3_pool` and evaluating held-out half-2 `r2_b3_pool` against `ep 24` sampled `r`:

| Quintile (`r1` bin) | n | Mean `r1_b3` | Held-out `r2_b3` | ep24 Samp `r` | Ratio (`Samp / r2`) |
|---|---:|---:|---:|---:|---:|
| Q1 | 313 | -0.2243 | +0.0561 | +0.0149 | 0.265× |
| Q2 | 312 | -0.0496 | +0.0565 | +0.0199 | 0.352× |
| Q3 | 312 | +0.0597 | +0.0617 | +0.0225 | 0.364× |
| Q4 | 312 | +0.1801 | +0.0871 | +0.0224 | 0.257× |
| Q5 | 312 | +0.3626 | +0.0869 | +0.0367 | 0.423× |

Unlike GM12878 16 kb (which was `~0.77–1.03×` calibrated overall and compressed mainly in the top decile at `0.75×`), Cardioid Exp 4 produces the same absolute `~+0.023` mean sampled `r` as GM12878 against a `2.3×` larger real coupling (`+0.0685`), yielding a flat `~0.34×` ratio across every quintile and distance band—on top of the specific `2 kb` cliff for `lin_lin` `Same − Disjoint`.

## 3. Option A diagnostics (`eval_exp4_partA.py`, Exp 4 `ep 24`)

Executed via [`eval_exp4_partA.py`](cardioid-exp4-8kb-eval-undercoupling-and-next-steps/scripts/eval_exp4_partA.py) on H100 (`24.4 min` total, `b_m = 0.0`):

### Test 1: `sample_steps = 32` vs `128` on `2–7 kb` `Same (J >= 0.5)` (`n=169`) vs `Disjoint (J = 0)` (`n=169`)

| Setting | `Same (J>=0.5)` `r` (OR) | `Disj (J=0)` `r` (OR) | Gap (`p`) | `J>=0.70` `r` | `Sp(real)` |
|---|---:|---:|---:|---:|---:|
| Real (`r_b3_pool`) | +0.1159 (3.03) | +0.0194 (1.59) | **+0.0965** (`1.5e-8`) | +0.1103 | +1.0000 |
| `32 steps` (`R=128`) | +0.0140 (1.27) | +0.0081 (1.40) | +0.0059 (`0.56`) | +0.0499 | +0.0255 |
| `128 steps` (`R=64`) | +0.0218 (1.62) | +0.0051 (1.22) | +0.0167 (`0.25`) | +0.0212 | +0.1409 |

More sampling steps nudge `Same` up and `Disjoint` down (`OR 1.27 → 1.62`, `Sp +0.026 → +0.141`), confirming slight parallel-unmasking loss at 32 steps, **but still recover `<18%` of the real `2–7 kb` gap (`p = 0.25`)**.

### Test 2: `1,500` clean `2 <= n_sets <= 8` lineage-specific val peaks (Exp 2 vs Exp 3 vs Exp 4 `ep 24`)

| Model | `core R²` (`Pr`) | `pi R²` (`Pr`) | Mode (raw, `b_m=0`) | `mean dc` | `elem d_pb0 r` (`p`) | 28-cl `ALL d_pi` (`dc` / `dex`) | 9-lin NNLS `avg` | 9-lin NNLS `Δr` (`p`) | 9-lin `Δ slope` |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|
| Exp 2 (1 kb, `n10`, 100 ep) | 0.4965 (0.788) | 0.2859 (0.734) | `w=1.0` | -0.0010 | +0.0658 (`1.1e-2`) | +0.855 / +0.774 | +0.959 | +0.972 (`1.2e-5`) | 0.277 |
| | | | `CFG w=3.0` | -0.0020 | +0.0923 (`3.4e-4`) | +0.889 / +0.852 | +0.961 | +0.940 (`1.6e-4`) | 0.585 |
| Exp 3 (1 kb, `n2`, 100 ep) | **0.5796** (0.809) | **0.3950** (0.753) | `w=1.0` | -0.0019 | +0.0833 (`1.2e-3`) | +0.818 / +0.772 | +0.972 | +0.786 (`1.2e-2`) | 0.210 |
| | | | `CFG w=3.0` | -0.0049 | **+0.1064** (`3.6e-5`) | +0.882 / **+0.904** | +0.974 | +0.812 (`7.8e-3`) | 0.538 |
| **Exp 4 (8 kb, `n2`, ep 24)** | **0.5425** (0.799) | **0.3276** (0.740) | `w=1.0` | **-0.0001** | +0.0718 (`5.4e-3`) | +0.735 / +0.768 | +0.938 | +0.747 (`2.1e-2`) | **0.121** |
| | | | `CFG w=3.0` | **-0.0002** | +0.0702 (`6.5e-3`) | +0.749 / +0.598 | +0.946 | **+0.865** (`2.6e-3`) | **0.464** |

This directly answers whether cell-type composition shift is also underestimated: average lineage proportions are well calibrated (`r = 0.94–0.97`), and the Proband − Father shift direction is recovered (`r = +0.75` at `w=1`, `+0.87` at `CFG w=3`), **but raw `w=1` shift amplitude is compressed (`slope = 0.121` in Exp 4, `0.210` in Exp 3, `0.277` in Exp 2)** and requires `CFG w=3` to reach `~0.46–0.59`.

### Test 3: Stratified `800` `kept_n10` differential regions (`42` `20q/8q` domain + `758` non-domain)

| Model | Mode (`b_m=0`, `R=32`) | `dom` / `nd` (`dom − nd`) | Non-dom raw `r(core)` | Partial `r(core)` (`p`) | Partial `r(win)` | Partial `r(ex)` |
|---|---|---:|---:|---:|---:|---:|
| Exp 2 (1 kb, `n10`) | `w=1.0` | +0.0026 / -0.0047 (+0.0072) | +0.1121 | +0.0915 (`1.2e-2`) | +0.1217 | +0.0130 |
| | `CFG w=3.0` | +0.0039 / -0.0129 (+0.0168) | +0.1731 | +0.1578 (`1.3e-5`) | +0.1676 | +0.0805 |
| Exp 3 (1 kb, `n2`) | `w=1.0` | -0.0003 / -0.0044 (+0.0041) | +0.1081 | +0.0883 (`1.5e-2`) | +0.0769 | +0.0494 |
| | `CFG w=3.0` | -0.0008 / -0.0123 (+0.0115) | +0.1635 | +0.1460 (`5.5e-5`) | +0.1555 | +0.1157 |
| **Exp 4 (8 kb, ep 24)** | `w=1.0` | +0.0013 / -0.0025 (+0.0038) | +0.0495 | +0.0212 (`5.6e-1`) | +0.0829 | +0.0206 |
| | **`CFG w=3.0`** | **+0.0024 / -0.0080 (+0.0104)** | **+0.1458** | **+0.1181** (`1.1e-3`) | **+0.1163** | **+0.0896** |

## 4. Training-window sparsity audit & unsupervised next steps

Auditing the `181,578` training windows of `kept_n2_bg25_8kb_sp4096` (central `8,192 bp`) against `ci_n2.bed` and the `14` training autosomes in `elements_19autosomes.pkl`:

- **Any `ci_n2` peaks:** `44.3%` of windows have `>= 2` peaks (`mean = 1.53`).
- **Lineage (`2 <= n_sets <= 8`) peaks:** only `19.7%` of windows have `>= 2` lineage peaks (`mean = 0.86`).
- **`2–7 kb` `Same (J >= 0.5)` `lin_lin` pairs:**
  - Across the 14 training autosomes, there are `1,721` `2–7 kb` `Same` pairs (`2..8`, in `1,647` distinct 8 kb bins), rising to `2,735` (`2,584` bins) at `2..12` (and `~3,000–3,200` once adding `chr19, 21, 22, X, Y`), alongside `32,832–39,975` `Disjoint (J = 0)` pairs.
  - Yet in Exp 4's `kept_n2_bg25_8kb_sp4096`, only **`826` training windows (`0.45%`!)** contain `>= 1` `2–7 kb` `Same (J >= 0.5)` `2..8` pair (`1,260` or `0.69%` for `1–7 kb`), while `14,720` (`8.11%`) contain a `Disjoint` pair (`28.6%` of `Same` windows also contain a `Disjoint` pair).
  - Because each lineage peak is open in only `~10–16%` of reads (`~2–3%` co-open), **only `~0.02–0.03%` (~1 in 4,000) of Exp 4's training reads** ever show two co-open `2–7 kb` same-lineage CREs.

### Ranked next steps (respecting prior GM12878 negative results & unsupervised preference)

1. **Exp 5 (Primary, fast `~2 h` controlled test): Co-lineage pair-window upsampling (balanced 1:1 `Same` vs `Disjoint`) fine-tuned off Exp 4 `ep 24`.**
   - *Design:* Build pair-centered `8 kb` training windows covering 100% of training-chromosome `1–7 kb` `Same (J >= 0.5)` (`2 <= n_sets <= 12`, `~3,500` windows) plus matched `Disjoint (J = 0)` pair-centered windows, with tighter jitter (`±1.5 kb` so both `p` and `q` remain inside the `8,192 bp` SMF window). Mix into training batches (e.g. `50%` standard `kept_n2_bg25_8kb_sp4096` + `25%` `Same` + `25%` `Disjoint`, lifting `Same`-pair exposure `~30–50×`) and run `3–5` short epochs off `periodic/epoch24.ckpt` against a matched standard-data control fine-tune.
   - *Why first:* Statistically **100% proper** (window reweighting preserves exact $p^*(\text{read} \mid \text{DNA}, b_m, c)$), **fully unsupervised** (zero cell-type inputs/targets; evaluated on held-out `chr8 + chr20` from DNA alone), and directly tests the `0.45%` exposure bottleneck in `~2 h`. Evaluating on both train chroms (`chr12 + chr18`) and val chroms (`chr8 + chr20`) immediately separates exposure/underfitting from memorization or generalization failure.
2. **If window upsampling lifts train `Same − Disjoint` but saturates or still under-expresses at `2–7 kb`: Architectural / generative-process levers *not* yet tried in GM12878.**
   - Note that GM12878 (`2026-12-10`, `2026-12-17`) already showed **no gain** from `attn4`, `unet_coarse_dilations=[2,4,8,16]`, hidden-CRE span masking (`w1/w8`), or partner-only fine-tuning (which decoupled uniformly to `0.69×`).
   - Remaining untested unsupervised levers:
     - **Finer-scale or multi-scale attention / explicit per-read latent state:** e.g. a small continuous per-read latent $z_m$ (VAE / hierarchical diffusion) or cross-scale global read summary tokens that commit to a read's cell state *before* site-level unmasking locks individual CREs locally.
     - **Coarse-to-fine / block-structured sampling order** (unmasking CRE cores sequentially rather than in parallel across 8 kb) — testable at inference time on Exp 4 `ep 24` with zero retraining to measure how much of the `LL (+0.043 mnats, p=0.038)` vs `Samp (+0.011, p=0.42)` gap is pure parallel-unmasking interference!
3. **Training hygiene for next from-scratch 8 kb run:**
   - Stop at **25 epochs** (`~10.5 h` on H100).
   - Add `min_molecule_rate = 0.02` filtering (to remove unlabelled molecules, per user preference).
4. **Secondary / optional benchmark (not prioritized unless unsupervised levers plateau):**
   - Endogenous `5mCpG` (`C+m?`) read-level conditioning (`data_preparation` + extra read channel/summary), since Fiber-seq inherently measures CpG methylation on every molecule without external scATAC labels.

# Related Notes

- [Cardioid Exp 3 evaluation, Exp 4 launch, and 1–7 kb CRE-pair val benchmark](../2026-12-22/cardioid-exp3-n2-exp4-8kb-and-cre-pair-val.md): Defines the Exp 4 launch setup, `kept_n2_bg25_8kb_sp4096`, and the held-out `chr8 + chr20` `1–7 kb` CRE-pair validation benchmark scored here.
- [Controlled 1 kb cardioid ablations (Exp 0 → Exp 1 → Exp 2)](../2026-12-21/cardioid-1mb-ag-and-bm-ablations.md): Establishes the `1,500` lineage-peak and `kept_n10` differential baselines compared in Option A Tests 2 & 3.
- [scATAC vs b_m-controlled Fiber-seq accessibility and cardioid cell-state coupling](../2026-12-20/scatac-vs-fiberseq-accessibility-and-cardioid-cellstate-coupling.md): Supplies `elements_19autosomes.pkl`, the `Ci_*` Jaccard co-accessibility framework, and the endogenous 5mCpG concept.
- [Sampled CRE-pair coupling of 16 kb models (GM12878)](../2026-12-10/cre-pair-long-range-gap.md): Rules out `attn4`, `coarse_dil`, flow vs masked, and hidden-span CRE masking (`w1/w8`) on the 16 kb U-Net.
- [CRE-pair coupling sequence predictability and partner-only fine-tune (GM12878)](../2026-12-17/cre-coupling-sequence-predictability.md): Rules out partner-only fine-tuning (uniform `0.69×` shrinkage) and contrasts GM12878's top-decile-only compression (`0.75×`) with Cardioid Exp 4's uniform `0.34×` attenuation.
- [Covariation decline under LR annealing](../2026-12-02/covariation-decline-annealing.md): Explains why `ep 24` outperforms `ep 38` on sampled coupling despite `-0.096 mnats` lower validation loss.

# Open Questions

- Does **sequential / CRE-first unmasking** at inference time (unmasking `q` before `p`, or unmasking CRE spans coarse-to-fine) already unlock part of Exp 4's `2–7 kb` likelihood Jaccard signal (`beta_J = +0.043 mnats, p = 0.038`) without retraining?
- In Exp 5 (co-lineage pair-window upsampling balanced 1:1 `Same` vs `Disjoint`), does a 3–5 epoch fine-tune off `ep 24` lift `2–7 kb` `Same − Disjoint` on **both** `chr12 + chr18` (train) and `chr8 + chr20` (val), or does it overfit the `~3,000` training `Same` loci?
- Why is Exp 4's raw `w=1` 9-lineage composition shift slope (`0.121`) roughly half of 1 kb Exp 3 (`0.210`) — is it purely 24 epochs vs 100 epochs, or does `8×` wider context dilute the per-condition FiLM gradient?

# Sources

- Training script: `/scratch/users/diamant/smfnet_condition/train_cardioid_cond_8kb_1mb_ag_bm_n2_bg25_scratch_40ep.sh` (code `a34b489` on branch `nd_condition`, detached in `$SCRATCH/src/SMFNet_condition_train3`).
- Archived evaluation and plotting scripts:
  - [`score_cardioid_cre_pairs_8kb.py`](cardioid-exp4-8kb-eval-undercoupling-and-next-steps/scripts/score_cardioid_cre_pairs_8kb.py)
  - [`eval_exp4_partA.py`](cardioid-exp4-8kb-eval-undercoupling-and-next-steps/scripts/eval_exp4_partA.py)
  - [`make_exp4_summary_fig.py`](cardioid-exp4-8kb-eval-undercoupling-and-next-steps/scripts/make_exp4_summary_fig.py)

Command provenance (H100 compute node):

```bash
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH
export PIXI_CACHE_DIR=$SCRATCH/pixi-cache
export CONDA_OVERRIDE_CUDA=12.0
export PYTHONPATH=$SCRATCH/src/SMFNet_condition_train3/src
PIXI="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
M=/scratch/users/diamant/smf_models/cardioid_002_cond_fiberseq_figwig_8kb_alphagenome_1mb_bm_n2_bg25_jitter_unet_attn_muon_ema_k9_dilated_scratch_floor85_40ep

# 1. CRE-pair likelihood + sampled benchmark (ep24 & ep38)
$PIXI python /scratch/users/diamant/smfnet_condition/cre_pairs_val_8kb/score_cardioid_cre_pairs_8kb.py \
  --ckpt "$M/periodic/epoch24.ckpt" --tag exp4_ep24
$PIXI python /scratch/users/diamant/smfnet_condition/cre_pairs_val_8kb/score_cardioid_cre_pairs_8kb.py \
  --ckpt "$M/epoch38-step219024.ckpt" --tag exp4_ep38

# 2. Option A diagnostics (128 steps, 1,500 lineage peaks, 800 kept_n10 diff regions)
$PIXI python /scratch/users/diamant/smfnet_condition/eval_exp4_8kb_v1/eval_exp4_partA.py

# 3. Summary figure (52.8 KB, 256-color quantized PNG)
$PIXI python projects/smfnet/2026-12-23/cardioid-exp4-8kb-eval-undercoupling-and-next-steps/scripts/make_exp4_summary_fig.py \
  projects/smfnet/2026-12-23/cardioid-exp4-8kb-eval-undercoupling-and-next-steps/exp4_8kb_eval_summary.png
```
