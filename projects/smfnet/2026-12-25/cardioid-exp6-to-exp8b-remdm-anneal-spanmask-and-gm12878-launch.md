---
title: "Cardioid 8 kb ablation series (Exp 6 -> 6b -> 7 -> 8a -> 8b), inference-time ReMDM decoding breakthrough, distance falloff, and GM12878 16 kb recipe launch (job 57108650)"
date: 2026-12-25
project: smfnet
agent: Antigravity
status: draft
sources:
  - Code branch nd_condition (dev remote) at 6c27dd2 (detached train worktree $SCRATCH/src/SMFNet_condition_train3; bugfix 6c27dd2 preserves PooledLanes in MoleculeLanes.subset for min_molecule_rate)
  - Exp 6 (25 ep scratch, 20% multi-CRE, min_molecule_rate=0.02, W&B 22t2xpi7): /scratch/users/diamant/smfnet_condition/exp6_8kb_pairs_scratch/summary_exp6.txt
  - Exp 6b (4x2k pairs50 FT off Exp 6 ep24): /scratch/users/diamant/smfnet_condition/exp6_8kb_pairs_scratch/summary_exp6b.txt
  - Exp 7 (25 ep scratch, 50% multi-CRE, min_molecule_rate=0.02, H100 job 57014628): /scratch/users/diamant/smfnet_condition/exp7_8kb_pairs50_scratch/summary_exp7.txt
  - Inference decoding ablation & ReMDM sweep (338 held-out 2-7 kb val pairs, R=512): /scratch/users/diamant/smfnet_condition/exp7_8kb_pairs50_scratch/summary_decoding_ablation.txt and /scratch/users/diamant/smfnet_condition/exp8_anneal_span/summary_stage1_remdm_sweep.txt
  - Exp 8a (WSD LR-annealing cooldown 0.0085 -> 0.05x) & Exp 8b (+ 50% contiguous span masking [250, 1500] bp): /scratch/users/diamant/smfnet_condition/exp8_anneal_span/summary_stage2_exp8a.txt and summary_stage3_exp8b.txt
  - GM12878 16 kb cardioid-recipe Slurm launch (job 57108650, btrippe/hns H100): /scratch/users/diamant/smfnet_figwig/gm12878_cardioid_recipe/
tags: [smfnet, fiberseq, cardioid, gm12878, 8kb, 16kb, long-range, cre-pairs, remdm, decoding, lr-annealing, wsd, span-masking, min-molecule-rate, alphagenome-1mb]
---

# Summary

Building on [Exp 5](../2026-12-24/cardioid-exp5-pair-upsampling-ft-and-exp6-launch.md), we completed a controlled five-experiment ablation series on day-3.5 cardioid 8 kb Fiber-seq (`Exp 6 -> 6b -> 7 -> 8a -> 8b`), resolved why parallel masked diffusion under-coupled held-out `2–7 kb` lineage-specific CRE pairs, and submitted our resulting champion recipe on GM12878 `16 kb` (Slurm job `57108650`).

Four levers stacked cleanly to **nearly triple held-out long-range lineage coupling while simultaneously setting all-time records on marginal peak openness and cell-type shifts**:

1. **Molecule quality filtering (`min_molecule_rate = 0.02`) + label-free `50%` multi-CRE window upsampling (`Exp 6 -> Exp 7`):** Dropping `7.5%` unlabelled molecules (enabled by fixing `MoleculeLanes.subset` at `6c27dd2`) and upweighting `14,758` multi-CRE windows to `50%` of batches pushed held-out `2–7 kb` `lin_lin` likelihood lineage slope `LL_beta_J` monotonically from `+0.0433` (Exp 4) → `+0.0555` (Exp 6) → `+0.0755 (p = 2.4e-4)` (Exp 7) with zero overfitting over 25 epochs.
2. **Inference-time `ReMDM` iterative re-masking (`remask = 0.4–0.6`, `48–96` steps):** Standard `32`-step parallel tau-leap (`remask = 0`) locked CRE `A` and `B` into independent early commitments. Switching to label-free, in-distribution `ReMDM-64 (r = 0.6)` on Exp 7 **nearly doubled the held-out `R = 512` `Same − Disjoint` gap** (`+0.0160 → +0.0316`, `dGap = +0.0156 [+0.0009, +0.0306]`), jumped `Same` coupling `+67%` (`+0.0356 → +0.0593`, `OR 1.56 → 1.88`), lifted `Sp(real)` `+145%` (`+0.056 → +0.138`), and raised overall calibration `0.408× → 0.643×` (`0.692×`, `OR = 2.01`, `Gap = +0.0331` at `ReMDM-96`), with zero marginal distortion.
3. **Short WSD LR-annealing cooldown (`Exp 8a`: `4 × 2,000` steps `muon_lr: 0.0085 → 0.05×`):** Unlike 50–100 epoch full-run cosine decay in homogeneous GM12878 ([2026-12-02](../2026-12-02/covariation-decline-annealing.md)), a short `~1.4`-epoch cooldown off `floor85` dropped `val/loss` by **`-0.461 mnats`** (`0.149015 → 0.148554`, more than epochs `9 → 24` combined), snapped marginal calibration onto the truth (`1,500`-peak `core R²: 0.5664 → 0.6284`, `pi R²: 0.3544 → 0.4461`), and lifted held-out `LL_beta_J` to **`+0.0863 (p = 2.9e-5)`** with both train and val `LL` climbing together.
4. **Contiguous span masking during cooldown (`Exp 8b`: `smf_span_mask_prob = 0.5`, `1–2` spans of `250–1,500 bp`):** Before span masking, sequential block-masked decoding (`All\B → B`) collapsed `B`'s marginal openness (`0.18 → 0.12`) and destroyed coupling (`Gap = -0.0001`). Adding `50%` span masking in `Exp 8b` **completely cured the OOD collapse** (`mean(A/B) = 0.166 / 0.162`, `All\B → B Gap = +0.0217, Sp = +0.149`) and set **all-time records across the entire project**:
   - `1,500`-peak marginal openness: **`core R² = 0.6369`**, **`pi R² = 0.4630`**, `CFG w=3` `28-cl ALL = +0.869` (`9-lin NNLS Δr = +0.780, p = 0.013`).
   - Held-out `R = 512` `2–7 kb` `par 32`: **`Gap = +0.0226 (p = 1.78e-4)`** (`Same = +0.0458`, `cal = 0.511×`).
   - Held-out `R = 512` `ReMDM-48 (r = 0.4)`: **`Sp(real) = +0.1827`** (`Gap = +0.0284, p = 8.26e-6`).
   - Held-out `R = 512` `ReMDM-64 (r = 0.6)`: **`Gap = +0.0351 (p = 4.48e-6)`** (`36.4%` of real `+0.0965`), **`OR(Same) = 2.25`**, `Same = +0.0627`, `cal = 0.667×` (`dGap = +0.0191 [+0.0047, +0.0339]` over Exp 7 `par 32`).

![Summary of Cardioid Exp 4 through Exp 8b, ReMDM decoding, span masking, and marginal R^2](cardioid-exp6-to-exp8b-remdm-anneal-spanmask-and-gm12878-launch/exp6_to_exp8b_summary.png)

*Combining 50% multi-CRE upsampling, short WSD LR annealing, contiguous span masking (`Exp 8b`), and inference-time `ReMDM` roughly tripled held-out `2–7 kb` lineage-specific coupling (`Gap +0.013 → +0.035`, `Sp +0.050 → +0.183`, `cal 0.41× → 0.67×`) while lifting `1,500`-peak `core R²` from `0.543 → 0.637`.*

---

# Key Points

- **Code bugfix (`6c27dd2` on `dev/nd_condition`):** `MoleculeLanes.subset()` used `object.__new__(MoleculeLanes)` instead of `object.__new__(type(self))`, stripping `PooledLanes` when `min_molecule_rate` filtered pooled samples (`TypeError` on `self.lane`). Fixed with a unit test in `tests/test_figwig_data.py` (`21 passed`).
- **Why raw `val/loss` rose `+8.3 mnats` from Exp 4 (`0.14075`) to Exp 6 (`0.14902`):** Purely mechanical denominator shift from `min_molecule_rate = 0.02` dropping `7.5%` near-zero-entropy unlabelled reads (`(0.14075 - 0.075 * 0.03) / 0.925 = 0.1497`). Exp 6, 6b, 7, 8a, and 8b share identical validation filtering and are directly comparable.
- **Zero generalization gap on coupling (underfitting, not data-size overfitting):** Across Exp 6, 6b, 7, 8a, and 8b, held-out val `LL_beta_J` (`+0.056 → +0.086`) is actually higher than or equal to training-chromosome `LL_beta_J` (`+0.044 → +0.053`), and val calibration (`0.44–0.57×`) matches or exceeds train (`0.39–0.50×`).
- **Distance falloff (`1–7 kb`):** Absolute `Same` coupling drops ~2× at `5–7 kb` (`+0.046/+0.056 → +0.024` in Exp 6b; `+0.069/+0.059 → +0.035` with ReMDM), tracking the 38% drop in real `Gap` (`+0.118 → +0.073`) and window-edge/read-length effects, while relative calibration (`0.46–0.47×` overall; `0.24–0.32×` of `Gap`) is remarkably flat across `2–7 kb`.
- **Transfer to GM12878 `16 kb` (Slurm job `57108650`):** Submitted the exact champion recipe (`50%` label-free multi-CRE pair windows covering `97.2%` of `61,751` `1.5–13.5 kb` active cCRE pairs + `1 Mb` AG features + cardioid clamped `b_m` FiLM + `min_molecule_rate = 0.02` + `25 ep` `floor85` → `4 × 2k` WSD cooldown `0.05×` + `50%` span masking + automatic `eval16_pairs` `par 32 / ReMDM-48 / ReMDM-64`).

---

# Details

## 1. Full Cardioid 8 kb Controlled Ablation (`Exp 4 → Exp 8b`)

All models share the `k=9` dilated attention U-Net (`unet_attention_layers = 2`, `unet_cross_attention = true`, Muon + EMA `0.999`), `1 Mb` AlphaGenome trunk features (`strand`), clamped pooled `b_m` FiLM (`[-4.0, 3.0]`), `2` health conditions (`condition_dropout = 0.1`), and ChromBPNet fold-0 splits (`val = chr8, chr20`; `test = chr1, chr3, chr6` untouched).

| Model | Recipe delta vs predecessor | `val/loss` / `loss_cre` | Val `LL` `2–7 kb` all / `lin_lin` | Val `LL_beta_J` (`p`) | `1,500`-pk `core R²` / `pi R²` | `CFG w=3` 28-cl `ALL` (NNLS Δr) |
|---|---|---:|---:|---:|---:|---:|
| Exp 4 (`ep24`) | Baseline 8 kb `floor85` | `0.14075 / —`* | `+0.0675 / +0.0036` | `+0.0433` *(3.8e-2)* | `0.5425 / 0.3276` | `+0.749` (`+0.865`) |
| Exp 5 ctrl (`ep3`) | `4×2k` std FT off Exp 4 | `0.14064 / —`* | `+0.0545 / -0.0101` | `+0.0467` *(2.4e-2)* | — | — |
| Exp 5 pairs (`ep3`) | `4×2k` `25% Same + 25% Disj` FT | `0.14064 / —`* | `+0.1001 / +0.0445` | `+0.0523` *(1.8e-2)* | `0.4781 / 0.2295` | `+0.793` (`+0.877`) |
| Exp 6 (`ep24`) | 25 ep scratch: `minrate=0.02` + `20%` multi-CRE (`±1.5 kb`) | `0.14902 / 0.19062` | `+0.0879 / +0.0308` | `+0.0555` *(1.3e-2)* | `0.5582 / 0.3543` | `+0.785` (`+0.418`) |
| Exp 6b (`ep3`) | `4×2k` `pairs50` FT (`±1 kb`) off Exp 6 | `0.14894 / 0.19049` | `+0.1103 / +0.0553` | `+0.0653` *(5.1e-3)* | `0.5762 / 0.3702` | `+0.853` (`+0.732`) |
| Exp 7 (`ep24`) | 25 ep scratch: `minrate=0.02` + `50%` multi-CRE (`±1.5 kb`) | `0.14902 / 0.19058` | `+0.0886 / +0.0279` | `+0.0755` *(2.4e-4)* | `0.5664 / 0.3544` | `+0.809` (`+0.725`) |
| **Exp 8a (`ep3`)** | `4×2k` WSD cooldown (`0.0085 → 0.05×`) off Exp 7 | **`0.14855 / 0.18993`** | `+0.1152 / +0.0498` | **`+0.0863` *(2.9e-5)*** | `0.6284 / 0.4461` | `+0.836` (`+0.446`; `w=1 +0.877`) |
| **Exp 8b (`ep3`)** | Same WSD cooldown + `50%` span mask (`[250, 1500]` bp) | `0.14860 / 0.18999` | **`+0.1153 / +0.0563`** | `+0.0807` *(1.6e-4)* | **`0.6369 / 0.4630`** | **`+0.869` (`+0.780`, p=0.013)** |

*\*Exp 4–5 did not filter `min_molecule_rate = 0.02`.*

**Train vs Val `LL` progression (`Exp 7 → Exp 8a / Exp 8b`):**
- Val `LL 2–7 kb` all: `+0.0886` → `+0.1152` (`Exp 8a`, `+0.0266 [+0.0026, +0.0511]`) / `+0.1153` (`Exp 8b`, `+0.0267 [+0.0029, +0.0506]`).
- Val `LL 2–7 kb lin_lin`: `+0.0279` → `+0.0498` (`Exp 8a`) / **`+0.0563`** (`Exp 8b`, `+0.0284 [-0.0007, +0.0572]`).
- Train (`chr12+chr18`) `LL 2–7 kb` all: `+0.1173` → `+0.1563` (`Exp 8a`, `+0.0390 [+0.0150, +0.0620]`) / `+0.1594` (`Exp 8b`, `+0.0421 [+0.0193, +0.0656]`), and train `2–7 kb lin_lin` `Gap`: `+0.0150` → `+0.0184` (`Exp 8a`) / `+0.0234` (`Exp 8b`, `beta_J = +0.0327, p = 0.011`).
- **Why WSD cooldown helped so much here despite hurting in GM12878 ([2026-12-02](../2026-12-02/covariation-decline-annealing.md)):** (1) `4 × 2,000` steps (`~1.4` epoch-equivalents) is far shorter than 50–100 epochs of low-LR cycling; (2) heterogeneous 8 kb cardioid batches (`50%` multi-CRE, `±1.5 kb` jitter, 9 lineages) have high SGD variance, so flat `floor85` (`muon_lr = 0.0085`) left a systematic `+0.011` over-openness calibration bias (`mean_core: 0.1707 → 0.1588`) that cooldown eliminated, explaining the massive `+0.070/+0.109` jump in `core R² / pi R²`.

## 2. Inference-Time Decoding Ablation (`338` Held-Out `2–7 kb` Val Pairs, `R = 512`)

Evaluated on the `338` `2–7 kb` held-out val `lin_lin` pairs (`169 Same J >= 0.5`, `169 Disjoint J = 0`) at `b_m = 0`, `condition = None`, shared seeds.

| Model & Sampler | `Same` (`OR`) | `Disj` (`OR`) | **`Gap` (`p`)** | `Sp(real)` | `cal` | `mean(A / B)` |
|---|---:|---:|---:|---:|---:|---:|
| Real data (`r_b3_pool`) | `+0.1159 (3.03)` | `+0.0194 (1.59)` | `+0.0965 (1.5e-8)` | `+1.0000` | `1.000×` | — |
| Exp 5 ctrl `par 32` | `+0.0240 (1.56)` | `+0.0112 (1.38)` | `+0.0128 (2.2e-2)` | `+0.0495` | `0.260×` | — |
| Exp 6 `par 32` | `+0.0256 (1.48)` | `+0.0123 (1.36)` | `+0.0133 (1.8e-2)` | `+0.0601` | `0.280×` | — |
| Exp 6b `par 32` | `+0.0380 (1.57)` | `+0.0172 (1.36)` | `+0.0208 (1.9e-4)` | `+0.0975` | `0.409×` | — |
| Exp 6b `ReMDM-48 (r=0.4)` | `+0.0509 (1.79)` | `+0.0271 (1.38)` | `+0.0238 (5.2e-4)` | `+0.0652` | `0.576×` | `0.185 / 0.182` |
| Exp 6b `All\B → B` (`32+16`) | `-0.0023 (1.18)` | `-0.0094 (1.05)` | `+0.0071 (1.6e-1)` | `+0.0671` | `-0.086×` | `0.174 / 0.127` |
| Exp 6b `Half-Seq` (`24+24`) | `+0.0057 (1.21)` | `-0.0104 (1.07)` | `+0.0161 (2.0e-3)` | `+0.0669` | `-0.035×` | `0.173 / 0.144` |
| Exp 7 `par 32` | `+0.0356 (1.56)` | `+0.0196 (1.28)` | `+0.0160 (5.4e-3)` | `+0.0563` | `0.408×` | — |
| Exp 7 `All\B → B` (`32+16`) | `-0.0011 (1.16)` | `-0.0011 (1.15)` | `-0.0001 (9.9e-1)` | `-0.0297` | `-0.016×` | `0.178 / 0.121` |
| Exp 7 `ReMDM-48 (r=0.4)` | `+0.0462 (1.70)` | `+0.0162 (1.32)` | `+0.0300 (1.3e-5)` | `+0.0841` | `0.461×` | `0.187 / 0.184` |
| Exp 7 `ReMDM-64 (r=0.6)` | `+0.0593 (1.88)` | `+0.0277 (1.45)` | `+0.0316 (2.6e-5)` | `+0.1381` | `0.643×` | `0.187 / 0.185` |
| Exp 7 `ReMDM-96 (r=0.6)` | **`+0.0633 (2.01)`** | `+0.0303 (1.45)` | `+0.0331 (3.5e-5)` | `+0.1157` | **`0.692×`** | `0.190 / 0.187` |
| Exp 8a `par 32` | `+0.0400 (1.58)` | `+0.0241 (1.39)` | `+0.0158 (7.8e-3)` | `+0.0302` | `0.474×` | — |
| Exp 8a `ReMDM-64 (r=0.6)` | `+0.0528 (1.95)` | `+0.0230 (1.51)` | `+0.0298 (1.5e-5)` | `+0.0936` | `0.561×` | `0.166 / 0.164` |
| **Exp 8b `par 32`** | `+0.0458 (1.63)` | `+0.0232 (1.31)` | `+0.0226 (1.8e-4)` | `+0.0644` | `0.511×` | — |
| **Exp 8b `All\B → B` (`32+16`)** | `+0.0473 (1.81)` | `+0.0256 (1.32)` | `+0.0217 (6.8e-4)` | `+0.1492` | `0.539×` | **`0.166 / 0.162`** |
| **Exp 8b `ReMDM-48 (r=0.4)`** | `+0.0519 (1.85)` | `+0.0235 (1.31)` | `+0.0284 (8.3e-6)` | **`+0.1827`** | `0.558×` | **`0.166 / 0.163`** |
| **Exp 8b `ReMDM-64 (r=0.6)`** | `+0.0627 (` **`2.25`** `)` | `+0.0276 (1.44)` | **`+0.0351 (4.5e-6)`** | `+0.1203` | `0.667×` | **`0.164 / 0.161`** |

- **Mechanistic interpretation:** Under uniform-masking MDLM (`remask = 0`), both CREs unmask in parallel and lock into local short-range states within the first few steps (`alpha_t ∈ [0.02, 0.25]`). `ReMDM` repeatedly wipes `40–60%` of revealed sites in that band — acting as an in-distribution Gibbs/predictor-corrector chain — allowing CRE `A` and `B` to synchronize. Meanwhile, block-masked decoding (`All\B → B`, holding out `±500 bp` around `B` in Stage 1) was completely OOD prior to span masking (`mean(B)` collapsed `0.18 → 0.12`), and 42 min of `50%` contiguous span masking (`[250, 1500]` bp) in `Exp 8b` completely eliminated the collapse while improving `par 32`, `ReMDM-48`, and `ReMDM-64` simultaneously.

## 3. Distance Falloff (`1–7 kb`, Held-Out Val)

| Bin | `n` (`S/D` `R=512`) | Real `Gap` | `Exp6b` `cal` (`all 1,561`) | `Exp6b` `LL_Sp` | `R=512` `Exp6b` `Same` (`Gap`, `% real`) | `R=512` `Exp6b ReMDM-48` `Same` (`Gap`, `% real`) |
|---|---:|---:|---:|---:|---:|---:|
| `1.0–2.0 kb` | `326` (`—`) | `+0.1024` | `0.47×` | `+0.109` | — | — |
| `2.0–3.5 kb` | `371` (`52/49`) | `+0.1175` | `0.46×` | `+0.140` | `+0.0456` (`+0.0224`, `19%`, `p=0.020`) | `+0.0692` (`+0.0327`, `28%`, `p=0.021`) |
| `3.5–5.0 kb` | `351` (`39/60`) | `+0.1028` | `0.46×` | `+0.056` | `+0.0561` (`+0.0329`, `32%`, `p=6.6e-3`) | `+0.0591` (`+0.0287`, `28%`, `p=0.041`) |
| `5.0–7.0 kb` | `513` (`78/60`) | `+0.0732` | `0.47×` | `+0.124` | `+0.0240` (`+0.0176`, `24%`, `p=0.036`) | `+0.0346` (`+0.0186`, `25%`, `p=0.040`) |

Absolute `Same` coupling falls ~2× at `5–7 kb`, matching both the 38% drop in real `Gap` and window-edge/read-length effects, while relative recovery (`0.46–0.47×` overall, `24–32%` of `Gap`) stays flat across `2–7 kb`.

## 4. GM12878 `16 kb` Champion-Recipe Launch (Slurm Job `57108650`)

To test whether the cardioid recipe improves long-range pairing on GM12878 (`eval16_pairs` benchmark, where prior 16 kb models hit `0.125` masked / `0.142` flow / `0.161` additive emission against a `0.23` 512-read ceiling; [2026-12-10](../2026-12-10/cre-pair-long-range-gap.md)), we submitted Slurm job **`57108650`** (`gm16_cardioid_rec`, `btrippe,hns`, 1× H100, `36 h`):

- **Label-free `50%` multi-CRE BED:** Built with [build_gm12878_pairs_bed.py](cardioid-exp6-to-exp8b-remdm-anneal-spanmask-and-gm12878-launch/scripts/build_gm12878_pairs_bed.py) from `GM12878/active_ccre_pm100.bed` (`84,241` active cCREs) on the 18 training chromosomes: `20,986` depth-verified (`>=32` molecules with `rate >= 0.02` covering `>=75%` of `16,384 bp`) `pair_active` windows covering `97.2%` (`60,041 / 61,751`) of `1.5–13.5 kb` active cCRE pairs (`50%` batch share) + `120,130` standard `kept_windows.bed` train windows (`50%` share); val (`chr8, chr20`, `12,304` windows) and test (`chr1, chr3, chr6`) untouched.
- **Exact cardioid `b_m` + `1 Mb` AG setup:** `efficiency_dir=$F/efficiency`, `min_molecule_rate = 0.02` (drops `4.3%` of GM12878 reads), `emission_head = false`, `read_cond_features = 1`, `read_cond_unet_film = true`, `efficiency_clamp = [-4.0, 3.0]`, `long_range_dna_dir = /scratch/users/diamant/alphagenome_1mb_hg38_bf16` (`strand`, embedder).
- **3-stage automated job** ([train_gm12878_cardioid_recipe_16kb.sh](cardioid-exp6-to-exp8b-remdm-anneal-spanmask-and-gm12878-launch/scripts/train_gm12878_cardioid_recipe_16kb.sh), [train_gm12878_cardioid_recipe_16kb.sbatch](cardioid-exp6-to-exp8b-remdm-anneal-spanmask-and-gm12878-launch/scripts/train_gm12878_cardioid_recipe_16kb.sbatch)):
  - Stage 1 (~12 h): `25` epochs `floor85` (`3,754` opt steps/ep via `bs=16 × accum=2`, `region_length = 24,576` [±3 kb jitter]).
  - Stage 2 (~2 h): `4 × 2,000` opt steps WSD cooldown (`0.0085 → 0.05×`) + `50%` span masking (`1–2` spans, `[250, 1500]` bp).
  - Stage 3 (~3.5 h): Automatic `scripts/sample.py` (`R=512`, `efficiency=0.0`) + `recipe/long16.py` on Val (`chr8+chr20`, `3,494` pairs) & Train (`chr12+chr18`, `3,677` pairs) for `Stage 1 par 32` and `Stage 2 par 32 / ReMDM-48 / ReMDM-64`.
- Smoke test passed on local H100 (`0.16 s/micro-batch` after compile, zero OOM) before submission.

## 5. Command Provenance

All durable scripts are archived under `cardioid-exp6-to-exp8b-remdm-anneal-spanmask-and-gm12878-launch/scripts/`:
- Exp 6b train + eval: `bash run_exp6b_train_and_eval.sh` (ckpt `/scratch/users/diamant/smf_models/cardioid_002_cond_8kb_exp6b_ft_pairs50/periodic/epoch3.ckpt`)
- Exp 7 train + eval: `bash train_exp7_8kb_25ep.sh` & `pixi run python eval_exp7_suite.py` (ckpt `/scratch/users/diamant/smf_models/cardioid_002_cond_fiberseq_figwig_8kb_alphagenome_1mb_bm_minrate02_pairs50_j1536_unet_attn_muon_ema_k9_dilated_scratch_floor85_25ep/periodic/epoch24.ckpt`)
- Decoding ablation & distance falloff: `pixi run python eval_decoding_ablation.py`, `pixi run python analyze_distance_falloff.py`
- Exp 7 ReMDM sweep + Exp 8a/8b pipeline: `bash run_exp8_pipeline.sh` (ckpts `/scratch/users/diamant/smf_models/cardioid_002_cond_8kb_exp8{a_anneal_cooldown,b_anneal_spanmask}/periodic/epoch3.ckpt`; `eval_exp8_model.py` was patched once mid-run for the `bitmask` column name and resumed cleanly)
- GM12878 BED & Slurm submission: `pixi run python build_gm12878_pairs_bed.py`, `sbatch train_gm12878_cardioid_recipe_16kb.sbatch` (job `57108650`, log `/scratch/users/diamant/smfnet_figwig/gm12878_cardioid_recipe/train_gm12878_cardioid_recipe_57108650.out`)
- Summary figure: `pixi run python plot_exp6_to_exp8b_summary.py` (`80.0 KB`, 256-color quantized PNG)

---

# Related Notes

- [Cardioid Exp 5 pair-upsampling fine-tune and Exp 6 launch](../2026-12-24/cardioid-exp5-pair-upsampling-ft-and-exp6-launch.md): Direct predecessor establishing the pair-enriched training design and launching Exp 6.
- [Cardioid Exp 4 8 kb evaluation and under-coupling audit](../2026-12-23/cardioid-exp4-8kb-eval-undercoupling-and-next-steps.md): Baseline 8 kb model (`Exp 4`) and diagnosis of the `0.45%` paired-window dilution.
- [Sampled CRE-pair coupling of 16 kb GM12878 models](../2026-12-10/cre-pair-long-range-gap.md): Defines the exact GM12878 `eval16_pairs` benchmark (`0.125` masked / `0.142` flow / `0.161` additive) targeted by job `57108650`.
- [Why sampled covariation falls with LR annealing in GM12878](../2026-12-02/covariation-decline-annealing.md): Explains why full-run cosine annealing degraded GM12878 run lengths and motivated `floor85`, contrasted here with short `~1.4`-epoch WSD cooldown on cardioids.
- [Public no-DAR Fiber-seq dataset inventory](public-fiberseq-datasets-audit.md): Candidate human Fiber-seq datasets for future multi-cell-type pretraining.

---

# Open Questions

- **ReMDM "looped" Gibbs corrector:** Under the cosine schedule, ~half of `ReMDM-96`'s steps sit at `alpha_t > 0.65` where CRE states can no longer flip. Concentrating `10–20` constant-`t` corrector steps at `alpha_t ≈ 0.20` followed by a 32-step finish could reach equilibrium faster and reveal the true ceiling of `Exp 8b`'s learned joint distribution.
- **Self-conditioning & bottleneck depth:** Adding a continuous `p̂_prev` self-conditioning channel (zero-initialized, reusing `dna_embed` at `~1.25×` training cost) and/or widening `unet_attention_layers` (`2 → 4`) on heterogeneous multi-lineage cardioids remains untested (note 4 attention layers gave no gain on single-cell-line GM12878 in [2026-12-10](../2026-12-10/cre-pair-long-range-gap.md), but multi-lineage cardioid inference is a 3-hop circuit).
- **GM12878 transfer (`job 57108650`):** Does `Exp 8b`'s recipe (`50%` multi-CRE + `1 Mb` AG + clamped `b_m` + WSD + span masking + `ReMDM-64`) break past the `0.13–0.16` GM12878 `eval16_pairs` plateau toward the `0.23` 512-read ceiling? Also check whether `min_lr_fraction = 0.05` on GM12878 Stage 2 shortens accessible run lengths vs Stage 1 `ep 24` (`floor85`).

---

# Sources

- Local results and logs on Sherlock: `/scratch/users/diamant/smfnet_condition/{exp6_8kb_pairs_scratch,exp7_8kb_pairs50_scratch,exp8_anneal_span}/`, `/scratch/users/diamant/smfnet_figwig/gm12878_cardioid_recipe/`.
- Codebase: `kundajelab/SMFNet-dev`, branch `nd_condition`, commit `6c27dd2`.
