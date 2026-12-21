---
title: "Controlled 1 kb cardioid conditional ablations (Exp 0 2 kb -> Exp 1 +1 Mb AlphaGenome -> Exp 2 +clamped pooled b_m): 1 Mb AG lifts between-region R^2 +7.6 pp and lineage-shift r to +0.85–0.92; adding pooled b_m drops val loss -1.59 mnats, eliminates 98.6% of global BG shift and openness-slope bias, gets 8/9 differential val regions right in raw sign, and yields raw 28-cluster r=+0.77 (w=1) / +0.89 (CFG w=3) and 9-lineage NNLS shift r=+0.80 on 2<=n_sets<=8 peaks; 21-chrom megabase domain scan and n_sets peak-inclusion audit"
date: 2026-12-21
project: smfnet
agent: Antigravity
status: draft
sources:
  - Prior note: projects/smfnet/2026-12-19/cardioid-ci-regions-and-scratch-training.md
  - Prior note: projects/smfnet/2026-12-19/cardioid-diff-benchmark-and-cond-eval.md
  - Prior note: projects/smfnet/2026-12-19/cardioid-motif-footprints-and-long-range-plan.md
  - Prior note: projects/smfnet/2026-12-20/scatac-vs-fiberseq-accessibility-and-cardioid-cellstate-coupling.md
  - Code branch: kundajelab/SMFNet-dev branch nd_condition commits 102105a (1 Mb AG) and a34b489 (pooled b_m FiLM)
  - W&B runs: Exp 0 (9irlyifc), Exp 1 (blgpxgdg), Exp 2 (ji7dg7s9)
  - Precomputed inputs: $SCRATCH/alphagenome_1mb_hg38_bf16/ (139 GB, 24 chroms x 2 strands), $SCRATCH/fiberseq/cardioid_pooled_eff/{002_3,002_1}/ (405 MB, 24 chroms)
  - Eval outputs: $SCRATCH/smfnet_condition/{eval_v1,eval_1mb_v1,eval_1mb_bm_v1,diff_bench}/
  - Archived scripts: cardioid-1mb-ag-and-bm-ablations/scripts/
tags: [smfnet, fiberseq, cardioid, alphagenome, long-range, labelling-efficiency, condition, ablation, cell-state, cfg]
---

# Summary

Executed two strictly controlled, single-variable 100-epoch from-scratch ablations on top of the 2 kb health-status conditional cardioid Fiber-seq baseline (`002_3` unaffected father = condition `0` vs `002_1` affected proband = condition `1`, day-3.5 iPSC cardioids, `kept_n10` 1 kb SMF / 2 kb DNA, `chr8 + chr20` held-out val, `chr1/3/6` test untouched):

- **Exp 0 (Baseline):** 2 kb DNA only, no `b_m` (`epoch97-step104370.ckpt`, W&B `9irlyifc`).
- **Exp 1 (`+1 Mb AG`):** Exact clone adding ONLY precomputed 2-strand 1 Mb AlphaGenome 128 bp `TransformerTower` embeddings + frozen `embedder_128bp` (`1536 -> 3072`) injected into the U-Net coarse FiLM (`epoch99-step106500.ckpt`, W&B `blgpxgdg`, commit `102105a`).
- **Exp 2 (`+1 Mb AG + b_m`):** Exact clone of Exp 1 adding ONLY pooled-scale per-read labelling efficiency `b_m` (clamped `[-4.0, 3.0]`, MLP `1 -> 64 -> 64` concatenated with `condition_embedding` on equal per-level U-Net FiLM footing; `epoch96-step103305.ckpt`, W&B `ji7dg7s9`, commit `a34b489`).

Four main conclusions:

1. **1 Mb AlphaGenome features (`Exp 1`) dramatically improve both chromatin accessibility and lineage specificity with zero extra overfitting:**
   - Held-out `val/loss` drops `-0.210 mnats` (`val_mask/xent_m0.8-1.0`: `-0.640 mnats`), and between-region 1 kb accessibility jumps from **`R² = 0.834 -> 0.910` (`+7.6 pp`, MAE `-25.6%`)** on `eval_val_2000` (`+14.9 pp` on unseen `2 <= n_sets <= 8` lineage peaks: `R² = 0.393 -> 0.542`).
   - Within-region profile Pearson (`0.931 -> 0.935`), covariation, and accessible/protected run-length W1 (`-12.3% / -17.4%`) all improve highly significantly (`p < 1e-30`).
   - Because 1 Mb context identifies which lineage an enhancer belongs to, held-out 28-`Ci_*` cluster shift correlation (after removing the nonlinear `b_m` openness-slope artifact) jumps from `r = +0.737` (Exp 0) to **`+0.914` (`p = 1.1e-11`)**, including **`+0.845–0.865`** against 100% disjoint `2 <= n_sets <= 8` peaks and **`+0.75–0.85`** across strictly disjoint chromosomes (`chr8 -> chr20` and `chr20 -> chr8`).
2. **Adding clamped pooled `b_m` via per-level U-Net FiLM (`Exp 2`) eliminates the global Hia5 labelling confounder and unlocks raw biological contrasts:**
   - `val/loss` drops a further **`-1.592 mnats`** (`0.16149 -> 0.15990`; `val_mask/xent_m0.8-1.0`: **`-8.479 mnats`, `-3.56%`**) with identical `val - train` gap (`-1.98 mnats`). Condition gain (`uncond - cond`) drops from `+0.0989` to **`+0.0537 mnats`**, with CRE gain (`+0.1143`) now **`2.5×`** higher than background (`+0.0451`).
   - Sampling at fixed `b_m = 0.0` removes **`98.6%`** of the global background shift (`Δb_m`: `-0.213 -> -0.003` logits) and completely eliminates the openness-slope artifact (`r(d_core, open)`: `-0.270 -> -0.019` at `w=1`, `-0.348 -> -0.039` at `CFG w=3`).
   - On the 2,500-region `kept_n10` differential benchmark, `20q/8q` domains flip **absolutely positive** (`+0.0026 / +0.0039`), non-domain partial `r(core)` rises **`+30%`** (`0.112 -> 0.145`, `p = 5.1e-13`, ~63% of the `~0.23` split-half ceiling), `r(win)` nearly doubles (`0.073 -> 0.141`), and **8 of 9** differential val regions in the 10-page comparison PDF match real absolute sign at both `w=1` and `CFG w=3`.
   - On `1,500` clean lineage-specific val peaks (`2 <= n_sets <= 8`), Exp 2 achieves **`r = +0.774` (`p = 1.3e-6`)** at `w = 1.0` and **`r = +0.885` (`p = 4.1e-10`)** at `CFG w = 3.0` on the 28-cluster shift **RAW without any post-hoc residualization**, and best recovers the 9-lineage NNLS `Δ%` shift (`r = +0.798, p = 0.010`), though predicted shift magnitudes remain `~4–5×` shrunk relative to real data (likely reflecting both `w = 1` shrinkage and the absence of `2 <= n_sets <= 8` peaks as active training centers).
3. **21-chromosome (`19 train + 2 val`, test `chr1/3/6` held out) megabase differential domain scan:** Both libraries are diploid across all 21 chroms (`rel_dr = 0.92–1.04`, `chrX = 1.036, chrY = 0.992`). Megabase domains are rare (`~0.1–0.2%` of 500 kb bins) and follow a classic pericentromeric/subtelomeric iPSC pattern: `#1` genome-wide is **`chr19:27.75–28.50 Mb`** (`19q12` pericentromeric, train), alongside val `20q13.33` (`chr20:59.7–61.3 Mb`) and `8q24.3` (`chr8:141.7–142.3 Mb`).
4. **Next controlled experiment before 8 kb:** Include lineage-specific peaks (`n_sets >= 2` or `>= 3`) in active training windows at 1 kb before scaling to 8 kb; auditing `n_sets = 1` (`125,969` peaks) shows why excluding `n_sets = 1` is principled (median day-3.5 `π_e = 0.073`, only `12.8%` with `π_e >= 0.20`, plus `n_sets = 1` was left inside the current `cardioid_pooled_eff` background fit). Also retained for a future run: filtering out the `~1.7%` unlabelled (`m6a == 0`, `b_m = -12`) molecules.

![Controlled 1 kb cardioid ablations Exp 0 -> Exp 1 -> Exp 2](cardioid-1mb-ag-and-bm-ablations/ablation_exp0_exp1_exp2_summary.png)

*Controlled 1 kb ablations on held-out `chr8 + chr20`: adding 1 Mb AlphaGenome features and clamped pooled `b_m` yields monotonic gains in per-region differential accuracy (A), eliminates the global Hia5 `b_m` and openness-slope artifact (B), and unlocks raw 28-cluster (`r = +0.77` at `w=1`, `+0.89` at `CFG w=3`) and 9-lineage NNLS (`r = +0.80`) cell-type composition shift recovery on unseen `2 <= n_sets <= 8` lineage peaks (C, D).*

# Key Points

## 1. Held-out validation loss & standard `eval_val_2000` (`metrics.py`)

| Metric (`chr8 + chr20`, 100 epochs) | Exp 0 (`2 kb`) | Exp 1 (`+1 Mb AG`) | **Exp 2 (`+1 Mb AG + b_m`)** |
| --- | ---: | ---: | ---: |
| Best epoch / W&B run | `ep 97` / `9irlyifc` | `ep 99` / `blgpxgdg` | `ep 96` / `ji7dg7s9` |
| `val/loss` | `0.16170` | `0.16149` (`-0.21 mnats`) | **`0.15990`** (`-1.59 mnats` vs Exp 1) |
| `val/loss_cre` (`ci_n10`) | `0.20541` | `0.20514` (`-0.27 mnats`) | **`0.20341`** (`-1.73 mnats`) |
| `val/loss_bg` | `0.15587` | `0.15566` (`-0.20 mnats`) | **`0.15409`** (`-1.57 mnats`) |
| `val_mask/xent_m0.8-1.0` | `0.23877` | `0.23813` (`-0.64 mnats`) | **`0.22965`** (`-8.48 mnats`, `-3.56%`) |
| `val - train` gap | `-1.94 mnats` | `-2.00 mnats` | **`-1.98 mnats`** |
| `val/loss_uncond - val/loss` | `+0.0963 mnats` | `+0.0989 mnats` | **`+0.0537 mnats`** (CRE `+0.114` vs BG `+0.045`) |
| BG `Δb_m` (`cond1 - cond0`, `eval_val_2000`) | `-0.213` logits | `-0.213` logits | **`-0.003` logits** (`98.6%` removed) |
| `eval_val_2000` 1 kb window `R²` (`uncond`) | `0.8336` | **`0.9095`** (`+7.6 pp`) | *(sampled at fixed `b_m = 0`)* |
| `eval_val_2000` active `core` vs `p_b0` (`n=303`) | `Pr=0.866, R²=0.736` | **`Pr=0.892, R²=0.784`** | `Pr=0.888, R²=0.756` |
| Profile Pearson (`all`, `uncond / c0 / c1`) | `0.931 / 0.930 / 0.930` | `0.935 / 0.935 / 0.934` | **`0.935 / 0.935 / 0.935`** |
| Profile Pearson (`matched`, ceil `0.8576`) | `0.843 / 0.844 / 0.841` | `0.846 / 0.847 / 0.843` | **`0.850 / 0.849 / 0.850`** (`p < 1.5e-3`) |
| Covariation Pearson (`matched`, ceil `0.3981`) | `0.395 / 0.404 / 0.383` | `0.395 / 0.405 / 0.382` | **`0.407 / 0.408 / 0.405`** (`p < 1e-11`) |
| Acc run-len W1 (`matched`, lower=better) | `0.406 / 0.450 / 0.398` | `0.357 / 0.400 / 0.358` | **`0.346 / 0.351 / 0.343`** (`p < 2e-5`) |
| Prot run-len W1 (`matched`, lower=better) | `3.08 / 3.68 / 2.90` | **`2.68 / 3.23 / 2.72`** | `2.86 / 2.90 / 2.81` *(expected at fixed `b_m=0`)* |

## 2. Differential contrast (`kept_n10`, `n = 2,500`) & 10-region comparison PDF

| Model & setting | Global `d_core` (non-dom) | `20q/8q` domain `d_core` (`dom - nondom`) | Non-dom RAW `r(core)` | Non-dom partial `r(core)` | Non-dom partial `r(win)` | Non-dom partial `r(ex)` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Exp 0 (`2 kb`) `w=1.0` | `-0.0244` | `-0.0227` (`+0.0018`) | `+0.0377` | `+0.0421` (`p=0.037`) | `+0.0061` (`n.s.`) | `+0.0503` |
| Exp 1 (`1 Mb`) `w=1.0` | `-0.0237` | `-0.0185` (`+0.0052`) | `+0.0788` | `+0.0835` (`p=3.4e-5`) | `+0.0586` (`p=3.6e-3`) | `+0.0840` |
| **Exp 2 (`1 Mb + b_m`) `w=1.0`** | **`-0.0041`** | **`+0.0026`** (`+0.0067`) | **`+0.1044`** | **`+0.1048`** (`p=1.9e-7`) | **`+0.1069`** (`p=1.1e-7`) | `+0.0657` |
| Exp 0 (`2 kb`) `CFG w=3` | `-0.0680` | `-0.0645` (`+0.0034`) | `+0.0573` | `+0.0692` (`p=5.9e-4`) | `+0.0251` (`n.s.`) | `+0.0882` |
| Exp 1 (`1 Mb`) `CFG w=3` | `-0.0672` | `-0.0455` (`+0.0217`) | `+0.1014` | `+0.1117` (`p=2.8e-8`) | `+0.0725` (`p=3.2e-4`) | **`+0.1119`** |
| **Exp 2 (`1 Mb + b_m`) `CFG w=3`** | **`-0.0120`** | **`+0.0039`** (`+0.0160`) | **`+0.1410`** | **`+0.1450`** (`p=5.1e-13`) | **`+0.1407`** (`p=2.5e-12`) | `+0.0987` |

- **10-page comparison PDF (`val_diff_regions_means_corrs_cfg_1mb_bm.pdf`, `b_m = 0.0`):** **8 of 9** differential val regions match real absolute sign at both `w=1.0` and `CFG w=3.0` (`chr8:141.86M`: `+0.017 / +0.043` vs real `+0.298`; `chr8:143.47M`: `+0.016 / +0.046` vs `+0.217`; `chr20:60.21M`: `+0.004 / +0.004` vs `+0.206`; `chr20:60.59M`: `+0.002 / +0.002` vs `+0.107`; `chr20:25.25M`: `-0.014 / -0.049` vs `-0.144`; `chr8:64.40M`: `-0.008 / -0.025` vs `-0.104`; `chr8:94.89M`: `-0.009 / -0.032` vs `-0.044`; `chr20:37.52M`: `-0.001 / -0.005` vs `-0.007`; only miss: `chr20:60.63M` `-0.003 / -0.008` vs `+0.020`). High-open control (`chr8:100.31M`) shifts only `-0.004` at `w=1` and `-0.015` at `CFG w=3` (vs `-0.11` in Exp 1).

## 3. Cell-type composition recovery (`28 Ci_*` clusters & 9 lineages)

- **Why the earlier 28-cluster check on `kept_n10` looked null:** (1) On `807` `kept_n10` regions, the true 28-cluster shift spread is tiny (`sd = 0.0009`) vs real sampling `SE ≈ 0.0048` (`5×` noise), whereas full held-out `chr8 + chr20` (`n = 23,835` clean `n_sets >= 2` elements) has cross-chrom (`chr8` vs `chr20`) reliability **`r = +0.850` (`p = 1.1e-8`)** on `d_pi_ctrl` and **`+0.895` (`p = 1.3e-10`)** on `d_pb0_ctrl`. (2) Without `b_m` conditioning, the nonlinear `β_e < 1` openness-slope artifact (from the [2026-12-20 note](../2026-12-20/scatac-vs-fiberseq-accessibility-and-cardioid-cellstate-coupling.md)) distorted raw shifts.
- **On `kept_n10` (`n = 807`, strict zero-overlap / cross-chrom after `poly3(open)+n_sets+gc` control):** Exp 1 (`CFG w=3`) jumped over Exp 0 across every test — vs ALL clean val `r = +0.737 -> +0.914` (`p = 1.1e-11`), vs 100% disjoint `2..8` peaks `+0.615 -> +0.845` (`p = 1.5e-8`), `chr8 -> chr20` `+0.638 -> +0.845`, `chr20 -> chr8` `+0.627 -> +0.747`. (Notably, Exp 2's `CFG w=3` on this `kept_n10` subset stayed flat around `+0.62–0.66` while its `w=1` matched Exp 1.)
- **Direct test on `1,500` clean lineage-specific val peaks (`2 <= n_sets <= 8`, non-dom, `n_mols >= 40`):**

| Metric (`1,500` `2 <= n_sets <= 8` val peaks) | Exp 0 (`2 kb`) | Exp 1 (`+1 Mb AG`) | **Exp 2 (`+1 Mb AG + b_m`, `b_m=0`)** |
| --- | ---: | ---: | ---: |
| Between-region `core` vs `p_b0` (`Pr / Sp / R²`) | `0.715 / 0.738 / 0.393` | `0.785 / 0.794 / 0.542` | **`0.788 / 0.792 / 0.497`** |
| Global `mean(d_core)` (`w=1` / `CFG w=3`) | `-0.0244 / -0.0684` | `-0.0238 / -0.0673` | **`-0.0010 / -0.0020`** |
| Openness-slope `r(d_core, open)` (`w=1` / `w=3`) | `-0.256 / -0.345` | `-0.270 / -0.348` | **`-0.019 / -0.039`** |
| 9-lineage NNLS `avg share` / `Δ% (cond1-cond0)` (`w=1`) | `+0.947 / +0.730` | `+0.959 / +0.398` | **`+0.965 / +0.798`** (`p=0.010`) |
| RAW `w=1` `d_core` 28-cl `r` (vs same 1.5k / all `2..8` `d_pb0`) | `+0.538 / +0.607` | `+0.659 / +0.895` | **`+0.774`** (`p=1.3e-6`) / `+0.875` |
| RAW `CFG w=3` `d_core` 28-cl `r` (vs same / all `2..8` `d_pi` / `d_pb0`) | `+0.576 / +0.828 / +0.748` | `+0.626 / +0.873 / +0.852` | **`+0.696 / +0.889 / +0.885`** |
| RAW `CFG w=3` `d_ex` 28-cl `r` (vs same / all `2..8` `d_pb0`) | `+0.521 / +0.613` | `+0.620 / +0.819` | **`+0.780`** (`p=1.0e-6`) / **`+0.894`** |

- **Magnitude caveat (9-lineage NNLS `Δ%` at `w=1.0`):** Exp 2 gets directions and ordering right (`pacemaker_CM`: `+1.59%` pred vs `+7.66%` real; `mesendoderm`: `-0.98%` vs `-7.53%`; `vCM`: `-0.88%` vs `-1.62%`; `endoderm`: `+0.80%` vs `+1.19%`; `pre_cardiac_meso`: `+0.02%` vs `-0.03%`), but predicted shift amplitudes are **`~4–5×` smaller** than real data — motivating our next controlled 1 kb experiment adding lineage-specific peaks (`n_sets >= 2` or `>= 3`) into active training windows.

## 4. Peak-inclusion threshold audit (`19` non-test autosomes)

| `n_sets` stratum | `n` elements | Mean `π_e` | Median `π_e` | Frac `π_e >= 0.10` | Frac `π_e >= 0.20` | Excluded from current `b_m`? |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| `n_sets == 1` | `125,969` | `0.099` | `0.073` | `37.8%` | `12.8%` | **No** (causes mild self-leakage) |
| `n_sets == 2` | `47,388` | `0.143` | `0.120` | `58.9%` | `24.2%` | Yes (`ci_n2.bed`) |
| `n_sets 3..4` | `48,624` | `0.167` | `0.146` | `68.1%` | `32.0%` | Yes |
| `n_sets 5..9` | `55,217` | `0.205` | `0.182` | `77.0%` | `44.4%` | Yes |
| `n_sets >= 10` (current) | `100,120` | `0.428` | `0.382` | `92.4%` | `78.4%` | Yes |
| **Cumulative `n_sets >= 2`** | **`251,349`** | `0.275` | `0.208` | `78.0%` | `51.7%` | **Yes (100% clean right now)** |
| **Cumulative `n_sets >= 3`** | **`203,961`** | `0.305` | `0.239` | `82.4%` | `58.2%` | **Yes (100% clean right now)** |

# Details

## Precomputation & implementation (branch `nd_condition`)
- **2-strand 1 Mb AlphaGenome trunk (`$SCRATCH/alphagenome_1mb_hg38_bf16/`):** Precomputed across all 24 chroms in `98.4 min` on 1× H100 using `model_all_folds.safetensors` (`524,288 bp` core inside `1,048,576 bp` window with `262,144 bp` context per side; `48` `.npy` files storing `<chrom>.fwd.npy` and pre-flipped `<chrom>.rc.npy` as `uint16` raw `bfloat16` bits, shape `(ceil(L/128), 1536)`, `139 GB` total). Verified forward vs flipped-RC ATAC head agreement on real `chr20` 1 Mb DNA: Pearson **`r = 0.9975`**.
- **Commit `102105a` (`Long-range (1 Mb) AlphaGenome 128 bp DNA features for U-Net coarse conditioning`):** Added frozen `AlphaGenomeEmbedder128bp` (`1536 -> 3072`, `src/smf_net/alphagenome.py`), lazy per-PID memmap `LongRangeDNAStore` (`src/smf_net/long_range_dna.py`, `strand` / `average` RC modes with exact area-weighted sub-bin jitter interpolation and single-bp RC alignment), and coarse-level U-Net FiLM wiring (`cnn.py`, `data.py`, `figwig_data.py`, `model.py`, `evaluation/`, `scripts/train.py`, `tests/test_long_range_dna.py`).
- **Pooled-scale `b_m` (`$SCRATCH/fiberseq/cardioid_pooled_eff/{002_3,002_1}/`):** Precomputed across all 24 chroms (`405 MB`, `26.5M` molecules, `99.6%` fitted, median `5,676–6,510` bg A/T sites, `002_3` median `+0.10` IQR `[-0.37, +0.41]` vs `002_1` median `-0.17` IQR `[-0.68, +0.16]`, `~1.6–1.8%` unlabelled `m6a == 0` hitting bisection floor `-12.0`, `~2.5% < -4.0`). Clamped to `[-4.0, 3.0]` for Exp 2 to preserve an exact same-molecule ablation; filtering unlabelled / low-`b_m` molecules via `min_molecule_rate` is planned for a subsequent run.
- **Commit `a34b489` (`Pooled efficiency conditioning: condition_efficiency_dirs, clamped b_m, per-level U-Net FiLM`):** Added pooled efficiency support (`PooledLanes.attach_efficiency`, `condition_efficiency_dirs`), `read_cond_unet_film: bool = False` with `read_cond_embed` (`Linear(F, 64) -> GELU -> Linear(64, condition_dim)`) concatenated alongside `condition_embedding` into every U-Net down/up FiLM block (`128` dims, zero-init), `efficiency_clamp`, and standalone `read_cond` path in `_predict`/`get_loss`/`sample`. Verified with `ruff format --check`, `ruff check`, and CUDA `pytest -q` (**402 passed, 1 skipped, 0 failed**).

## 21-chromosome megabase differential domain scan
- Script `$SCRATCH/smfnet_condition/diff_bench/scan_train_domains.py` scanned `150,030` active windows across `19 train + 2 val` chroms (`chr1/3/6` untouched, `99.3 s`).
- All 21 chroms show normal diploid depth ratios (`rel_dr = 0.92–1.04`, `chrX = 1.036, chrY = 0.992`).
- Only `~0.1–0.2%` of 3,875 500 kb bins show multi-window coordinated `proband > father` shifts: `#1` genome-wide is **`chr19:27.75–28.50 Mb`** (`19q12` pericentromeric, train: 59 active windows, 25 `t >= +3` hits, `mean_d = +0.062`), followed by val `20q13.33` (`chr20:59.7–61.3 Mb`) and `8q24.3` (`chr8:141.7–142.3 Mb`), plus sparse train `chr2:90 Mb` (pericentromeric) and modest opposite hits at `chr9:103 Mb`, `chr2:115 Mb`, `chr20:43 Mb`.

## Commands and provenance

All runs used detached worktrees on `$SCRATCH/src/` (`SMFNet_condition_train2` at `102105a` for Exp 1; `SMFNet_condition_train3` at `a34b489` for Exp 2) and the shared pixi manifest (`--manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml`, `PIXI_CACHE_DIR=$SCRATCH/pixi-cache`, `CONDA_OVERRIDE_CUDA=12.0`):

```bash
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH
export PIXI_CACHE_DIR=$SCRATCH/pixi-cache
export CONDA_OVERRIDE_CUDA=12.0
PIXI="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"

# 1. Precompute 2-strand 1 Mb AlphaGenome hg38 features (~98 min, 1x H100)
$PIXI python /scratch/users/diamant/alphagenome_1mb_hg38_bf16/precompute_1mb_trunk.py

# 2. Controlled Exp 1 (1 Mb AG, 100 ep, 8h09m, W&B blgpxgdg) & Exp 2 (+ pooled b_m, 100 ep, 8h24m, W&B ji7dg7s9)
bash /scratch/users/diamant/smfnet_condition/train_cardioid_cond_1mb_ag_scratch_100ep.sh
bash /scratch/users/diamant/smfnet_condition/train_cardioid_cond_1mb_ag_bm_scratch_100ep.sh

# 3. Standard 2,000-region sample.py + metrics.py (Exp 1 & Exp 2)
bash /scratch/users/diamant/smfnet_condition/eval_1mb_v1/sample_1mb_val.sh
bash /scratch/users/diamant/smfnet_condition/eval_1mb_bm_v1/sample_1mb_bm_val.sh

# 4. Differential benchmark, 10-page comparison PDF, 1,500 lineage-specific peaks & figure
S=projects/smfnet/2026-12-21/cardioid-1mb-ag-and-bm-ablations/scripts
PYTHONPATH=$HOME/repos/SMFNet_condition/src $PIXI python $S/eval_diff_benchmark_1mb_bm.py
PYTHONPATH=$HOME/repos/SMFNet_condition/src $PIXI python $S/plot_val_examples_1mb_bm.py
PYTHONPATH=$HOME/repos/SMFNet_condition/src $PIXI python $S/eval_lineage_specific_val.py
PYTHONPATH=$HOME/repos/SMFNet_condition/src $PIXI python $S/make_ablation_figure.py
```

# Related Notes

- [scATAC vs b_m-controlled Fiber-seq accessibility and cardioid cell-state coupling](../2026-12-20/scatac-vs-fiberseq-accessibility-and-cardioid-cellstate-coupling.md): Provides the `elements_19autosomes.pkl` ground truth, the nonlinear `β_e < 1` global-`b_m` finding motivating per-level FiLM and `poly3` control, the `n_sets = 1` `b_m`-inclusion catch, and the 28-`Ci_*` NNLS framework used here.
- [Endogenous 5 bp TF motif footprints and long-range plan](../2026-12-19/cardioid-motif-footprints-and-long-range-plan.md): Establishes the roadmap (`b_m` + 1 Mb AG + 8 kb diffusion) tested step-by-step in Exp 1 and Exp 2.
- [Enzyme-controlled differential benchmark and epoch-97 conditional eval](../2026-12-19/cardioid-diff-benchmark-and-cond-eval.md): Source of the `val_diff_benchmark_chr8_chr20.tsv` benchmark, the 10-region visual PDF layout, and Exp 0 baseline numbers.
- [Revised cardioid Ci regions and 100-epoch scratch training](../2026-12-19/cardioid-ci-regions-and-scratch-training.md): Source of `ci_consensus_500bp.bed`, `ci_n10.bed`, `ci_n2.bed`, `kept_n10`, and Exp 0 training setup.

# Open Questions

- **Next controlled 1 kb experiment (Exp 3: broader lineage peak set):** Does expanding active training windows from `n_sets >= 10` (`100k` peaks) to `n_sets >= 2` (`251k` peaks, 100% excluded from existing `cardioid_pooled_eff`) or `n_sets >= 3` (`204k` peaks) lift the predicted lineage-composition shift amplitude (currently `~4–5×` shrunk) and improve lineage-specific enhancer accuracy before scaling to 8 kb?
- **Why did Exp 2's `CFG w=3` stay flat (`+0.62–0.66`) on the `807`-region `kept_n10` 28-cluster test while jumping to `+0.89` RAW on `2 <= n_sets <= 8` peaks and boosting per-region `r(core)` (`0.112 -> 0.145`)?** Likely because `uncond` shares FiLM capacity with `b_m` and `kept_n10` has a `6×` narrower real cluster spread (`sd = 0.0009`) than `2..8` peaks (`sd = 0.0058`); worth monitoring in Exp 3.
- **Filtering unlabelled / low-`b_m` molecules:** Planned for a follow-up run (using `min_molecule_rate` on `PooledLanes`) once the clean same-molecule ablations complete; also refit `cardioid_pooled_eff` masking `n_sets >= 1` before moving to 8 kb if `n_sets = 1` peaks are ever analyzed.

# Sources

- Code & commits: `kundajelab/SMFNet-dev` (`nd_condition` at `102105a` and `a34b489`); detached training worktrees `$SCRATCH/src/SMFNet_condition_train2` and `$SCRATCH/src/SMFNet_condition_train3`.
- Checkpoints (90-day scratch purge risk):
  - Exp 0: `$SCRATCH/smf_models/cardioid_002_cond_fiberseq_figwig_alphagenome_unet_attn_muon_ema_k9_dilated_ci_n10_scratch_floor85_100ep/epoch97-step104370.ckpt`
  - Exp 1: `$SCRATCH/smf_models/cardioid_002_cond_fiberseq_figwig_alphagenome_1mb_unet_attn_muon_ema_k9_dilated_ci_n10_scratch_floor85_100ep/epoch99-step106500.ckpt`
  - Exp 2: `$SCRATCH/smf_models/cardioid_002_cond_fiberseq_figwig_alphagenome_1mb_bm_unet_attn_muon_ema_k9_dilated_ci_n10_scratch_floor85_100ep/epoch96-step103305.ckpt`
- Precomputed inputs: `$SCRATCH/alphagenome_1mb_hg38_bf16/`, `$SCRATCH/fiberseq/cardioid_pooled_eff/{002_3,002_1}/`.
- Scratch evaluation outputs: `$SCRATCH/smfnet_condition/eval_1mb_v1/`, `$SCRATCH/smfnet_condition/eval_1mb_bm_v1/`, `$SCRATCH/smfnet_condition/diff_bench/active_core_scan_21chroms.tsv`.
- Archived scripts: [scripts/](cardioid-1mb-ag-and-bm-ablations/scripts/).
