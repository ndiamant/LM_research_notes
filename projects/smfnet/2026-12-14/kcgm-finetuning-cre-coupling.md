---
title: "Fine-tuning the 16 kb flow model for CRE-pair coupling (kCGM / MMD, a leave-one-out partial-r objective, REINFORCE, pathwise and weighted flow-matching gradients): MMD kernels fit marginals, not coupling; parameter-space gradient SNR is misleading and held-out descent checks are the right diagnostic; weighted flow matching (small-step MD-FM) is the best estimator; single-window training learns only 'more coupling everywhere'; equal-weight multi-region steps fit their own windows but do not transfer to val windows; the model's global coupling is already calibrated (the apparent under-coupling was window-selection bias) and its deficit is the strong-pair tail. Negative result for fine-tuning interaction strength"
date: 2026-12-14
project: smfnet
agent: Claude Code
status: draft
sources:
  - Code ~/repos/SMFNet_kcgm, branch nd_kcgm (dev remote kundajelab/SMFNet-dev), commits 0e31962, 6efb2aa, 4e59706, a546569, 01e813c, 7338727 (src/smf_net/kcgm.py, scripts/kcgm_pilot.py, tests/test_kcgm.py)
  - Flow e25 checkpoint /scratch/users/diamant/smf_models/GM12878_fiberseq_figwig_16kb_flank1024_alphagenome_unet_attn_muon_ema_k9_dilated_recipe85_25ep_b2095_flow/periodic/epoch24.ckpt (masked twin _masked)
  - Pair-dense samples and pair tables from the 2026-12-10 CRE-pair note ($SCRATCH/smfnet_figwig/eval16_pairs{,_train}/, long_range/cre_pairs_{val,train1218}/)
  - Run directory $SCRATCH/smfnet_figwig/kcgm/ (scripts, pilot/ outputs, seeds/, figs/); copies of scripts and result JSON in the companion folder
  - Slurm jobs 55691798 (seeds), 55718116, 55720209, 55720576, 55723013, 55724129, 55724468, 55725004, 55725648, 55766471, 55767538, 55767539
  - User's kCGM code ~/repos/cgm_final/cgm (cgm_distribution.py `_mmd_calibration_terms`) and MD-FM prototype ~/repos/SMFNet_public/flow_matching/ (README, mirror_descent_fm.py; untracked)
  - User discussion 2026-12-12/14 (featurization, kernels, LOO baseline, pathwise/ODE, equal weighting, MD-FM, transfer criterion)
tags: [smfnet, fiberseq, gm12878, 16kb, flow-matching, fine-tuning, kcgm, mmd, reinforce, pathwise, draft, md-fm, cre-pairs, co-accessibility, gradient-snr, descent-check, selection-bias, calibration, negative-result]
---

# Summary

**Question.** The [CRE-pair note](../2026-12-10/cre-pair-long-range-gap.md) found that the 16 kb
models score about 0.14 on the val CRE-pair benchmark, against a 0.33 noise-free ceiling. It also
found that neither hidden-span training nor more capacity helped. The
[SDE note](../2026-12-10/sde-sampler-16kb-flow.md) made the flow model's trajectories
likelihood-tractable at η > 0. This note asks whether fine-tuning the flow e25 model on a direct
CRE-coupling objective can make it learn pair interactions that transfer to unseen regions. It
tries the user's kCGM method (MMD calibration with per-read coefficients) and then direct
correlation objectives.

**The user's success criterion.** Fine-tuning is only worthwhile if the model has under-learned
*learnable* interactions and the fix transfers through interaction-relevant features. Fitting the
training windows alone doesn't count.

**Answer: no, for this model.**
- **MMD kernels on per-read CRE features fit the marginals, not the coupling.** In a real-target
  overfitting run the MMD fell to its noise floor in 25 steps, by matching CRE means and overall
  accessibility. Pair r did not move. Coupling enters MMD² only at second order.
- **A direct objective works on single windows.** The objective is the squared error of each CRE
  pair's partial r (given the read level). Each read's coefficient is its leave-one-out error times
  its jackknife influence. Three gradient estimators all find directions that lower a window's
  held-out objective, by 30–57% with a 2,048-read gradient:
  - REINFORCE on the η = 1 SDE;
  - pathwise backprop through the 16-step ODE;
  - the user's weighted flow matching (MD-FM in its small-step limit).
- **Parameter-space gradient SNR was the wrong diagnostic.**
  - REINFORCE's SNR was about 0 at every batch size up to 512 reads, yet 81% of its single
    128-read steps lowered the held-out loss.
  - The objective is sensitive in only a few parameter directions, so held-out descent checks
    against a random direction are the informative measure.
- **Weighted flow matching is the best estimator.** Parameter SNR 0.16 and half-cosine 0.91. It
  gives the same descent as full pathwise at about a third of the cost (7.3 s per 128 reads), with
  no exploding Jacobian.
- **Training on one window learns only "more coupling everywhere".** On a synthetic target where
  one pair's r was raised from about 0.09 to 0.47, the REINFORCE and pathwise runs raised every
  pair by about 0.05–0.1. The tilted pair gained no more than the rest, and pair-r MAE never
  improved.
- **Multi-region steps don't transfer.** The direction is summed over 16 training windows (equal
  weight per window, up to 16,384 reads) and scored on 8 unseen val windows. No estimator, step
  size or replicate count gives a consistent val improvement. The clearest case is weighted FM at
  R = 8, α = 0.03:
  - train windows −12.8%, with 75% improved;
  - val windows +4.2%, with 3 of 8 improved.
  That is window-specific fitting.
- **The model's coupling is already calibrated overall.** The under-coupling seen in every pilot
  window (model mean r 0.04–0.10 vs 0.14–0.18 observed) was a selection artifact. Those windows
  were ranked partly on observed coupling.
  - Over all 3,494 val pairs, with pairs selected on one half of the molecules and scored on the
    other, the model tracks the observed coupling.
  - The exception is the strongest tail. For the 16 pairs with half-1 p < 0.001, half 2 gives
    0.193 and the model 0.090.
  - A global coupling increase would over-couple most pairs. The remaining deficit is
    pair-specific by definition, and no estimator learned a pair-specific direction.

Also measured on the way (section 2):
- Independent sampling seeds show that a single 512-read benchmark run varies 0.096–0.156 with the
  seed alone. Corrected for noise, the model's pair signal correlates about 0.81 [0.62, 1.34] with
  the true coupling.
- Binarised 2×2 co-accessibility statistics are not less noisy than the partial r.

# Key Points

- **Negative result.** Fine-tuning flow e25 on per-region CRE-coupling objectives finds
  window-specific corrections but no shared, transferable interaction direction.
- **Don't select fine-tuning windows on observed coupling.** Regression to the mean inflates the
  targets and fakes global under-coupling. Rank windows only by CRE and molecule counts, or take
  targets from a held-out half of the molecules.
- **Calibration.**
  - Model mean pair r 0.025 vs observed 0.030 over all val pairs. Binned by the model's own r it is
    calibrated: 0.136 vs 0.154 for model r in (0.1, 0.2], 0.235 vs 0.195 above 0.2.
  - The deficit is the top roughly 0.5–2% of pairs, where the model captures about half the
    coupling.
- **Diagnostics for distribution-level fine-tuning objectives.**
  - Use held-out descent checks: step along the mean gradient, the per-replicate gradients and the
    multi-region sum. Score with common random numbers, compare against a random direction of the
    same norm, and include unseen windows.
  - Parameter-space SNR and half-cosine can say "no signal" when single steps reliably help.
- **Estimator ranking** (real target, 128 reads per gradient): weighted FM ≳ full pathwise >
  REINFORCE ≫ truncated pathwise (last 1–2 steps).
  - Full pathwise is exact but only holds for very small steps. Its 16-step Jacobian explodes near
    t = 1: the finite-difference ratio is 0.017 at ε = 1e-3.
  - REINFORCE single steps help reliably at small α but overshoot sooner.
- **Masked diffusion's score-function gradient is not better.** Its SNR was 0.005–0.017, against
  0.03–0.04 for flow at η = 1 (pair-energy and energy kernels, 64 reads). For flow, η = 0.5 gave
  SNR about 0, so REINFORCE needs η = 1.
- **The DNA projections get little gradient signal** under every estimator, while the read-side
  U-Net body gets most of it. Per-group SNR for weighted FM: DNA 0.009, body 0.15. Information
  about *which* pairs couple would have to enter through the DNA path.
- **Kernels.** If MMD is used on CRE features at all:
  - soft Tanimoto on split-sign level residuals and pair-energy are the least noisy;
  - quadratic and pair-product kernels are the worst;
  - donor missingness, where sampled reads copy observed reads' uncalled CREs, is required.

# Details

## 1. Setup and code

**Features.** For each window, each read is reduced to:
- its accessible share in ±100 bp around each CRE taken from the pair table;
- its level, the accessible share at least 300 bp from every CRE.

For the MMD kernels, CRE shares are level-residualised. Each CRE gets a linear fit on the window's
observed reads, and the residual is divided by its observed SD. Sampled reads inherit the
missingness of randomly drawn observed donor reads. Without donor missingness every kernel is
biased: the observed residual SD is 0.92 vs 1.07 for the model.

**Code** (`~/repos/SMFNet_kcgm`, branch `nd_kcgm`, pushed to dev; 7 unit tests in
`tests/test_kcgm.py`):
- `src/smf_net/kcgm.py`:
  - **Features and targets:** `window_matrix`, `shares`, `Residualizer`, `RegionTarget`.
  - **Kernels:** energy, RBF, soft Tanimoto (split-sign), pair-energy. `mmd_terms` reproduces
    kCGM's `_mmd_calibration_terms` LOO coefficients exactly (max difference 0.0).
  - **Cached DNA embeddings** (`RegionInputs`): the frozen AlphaGenome features are cached once per
    region. Only the trainable projections are rerun.
  - **Flow and masked policies:** rollout, trajectory log-probability, score gradient
    (`policy_*`).
  - **Correlation objective** (`correlation_terms`):
    - L = Σ_p w_p (r_p − r*_p)², with r_p the partial r given the level, computed from 10 moment
      sums.
    - Read *n*'s coefficient is (1/N) Σ_p w_p · 2(r_p^{−n} − r*_p) · (N−1)(r_p − r_p^{−n}). The
      jackknife influences sum to about 0, so they are their own baseline.
  - **Pathwise estimator** (`pathwise_correlation_gradient`, `soft_pair_terms`, `_ode_probs`):
    - Euler ODE matching `SMFNet._sample_flow`.
    - Shares come from the final probabilities, with the expected Bernoulli variance added to the
      squared terms. The objective is then the exact expectation over the call draw (unit-tested
      against Monte Carlo).
    - Two passes: one shared cotangent dL/d(sums), then a checkpointed backward per chunk.
    - Optional truncation to the last K steps, and an optional denoiser-KL regulariser.
  - **Weighted FM estimator** (`fm_correlation_gradient`):
    - −Σ_i c_i ∇L_FM(read_i), where c_i is the same LOO coefficient and L_FM is SMFNet's own
      flow-matching training loss on the ODE-sampled read at 4 fresh (t, noise) draws.
    - This is the small-step limit of the user's `finetune_md_fm_vel_reg`: w_i ∝ exp(−η g_i)
      linearises to w_i − 1/n ≈ −η (g_i − ḡ).
    - Replay buffer, ESS control, resampling and velocity regularisation were left out, because
      they shape training rather than a single step's direction.
- `scripts/kcgm_pilot.py`, with modes `snr` and `train`:
  - **Estimators:** `--estimator {score,pathwise,fm}`, `--backprop-steps`.
  - **Regions:** `--regions` (multi-region sum), `--pair-mean` (each window weighted 1/pairs).
  - **Checks:** `--descent-check`, `--descent-per-rep`, `--multi-descent`, `--fd-check`.
  - **Targets:** `--synthetic-pair` builds a synthetic target, 512 of 4,096 model reads resampled
    with weights exp(β z_i z_j).
  - **Training:** multi-region training (`--train-regions-file`).
  - **Export:** `--export-ckpt` writes a `.ckpt` that `sample.py` can load.
- **Parameters trained:** everything trainable in pretraining (`--params all`), which excludes the
  frozen AlphaGenome trunk.
- **Pilot windows:**
  - train: the top 16 of `regions_ranked.tsv`, chr12/chr18 training-chromosome pair-dense windows;
  - val: 8 chr8/chr20 windows from `regions_ranked_val.tsv`;
  - main single-window target: chr12:89846910-89865408, 10 pairs, 79 observed molecules.
  - Both rankings include observed coupling (`window_mean_r`, `table_mean_abs_r`); see section 7.

## 2. Noise in the benchmark itself (seeds, 2×2 statistics)

Four independent 512-read sampling seeds of flow e25 on the 1,000 pair-dense val windows
(`seed_analysis.py`, `results/seed_analysis.txt`):
- **Single-run score varies with the seed alone:** Spearman with observed 0.142, 0.137, 0.096 and
  0.156. The mean of 4 seeds gives 0.173. A single run can't resolve differences under about
  0.03–0.04, so model comparisons need shared seeds and several of them.
- **Per-pair noise:** model signal SD 0.035, noise SD 0.047, so single-run reliability is 0.36
  (0.25 by rank). Observed split-half reliability is 0.106 (Spearman–Brown).
- **The noise is a read count limit.** A correlation from N reads has SE ≈ 1/√N, about 0.044 at
  512 reads, the same size as the differences between pairs. Binning reduces per-read measurement
  noise, not this.
- **Disattenuated agreement:** corr(model noise-free pair signal, true coupling) ≈ 0.81, 95%
  bootstrap CI [0.62, 1.34] (Spearman-based). The Pearson-based value (0.90) is unstable because r
  is heavy-tailed.

**2×2 co-accessibility is not less noisy** (`binary_pairs.py`, `results/binary_pairs_thr0.3.txt`;
"open" means share > 0.3, about 21% of reads):

| Statistic | Observed split-half reliability | Model seed reliability | Score, mean of 4 seeds |
|---|---|---|---|
| partial r of shares | 0.073 | **0.257** | **0.157** |
| phi (partial on level) | 0.081 | 0.181 | 0.118 |
| Mantel–Haenszel log OR (level tertiles) | 0.740 | 0.482 | 0.515 |
| MH log OR with coupling shuffled away | 0.752 | 0.434 | 0.545 |

- Per-read CRE shares are smooth and skewed, not bimodal, so a threshold has no clean state to
  recover. The model matches the share histogram closely.
- The MH odds ratio's reliability is an artifact of the margins: its shuffled null is just as
  reliable and correlates 0.64 with it.

## 3. MMD kernel diagnostic and the kCGM overfitting pilot

`mmd_diag.py` uses 1,000 pair-dense val windows with flow and masked e25 samples, at 128 model
reads per window (`results/diag_val_donor.txt` with donor missingness; `diag_val.txt` without).
The z-scores are the mean over windows divided by its SE. The tests:
- **T1:** is the observed coupling visible from the target alone? Observed halves against a version
  with coupling shuffled within level quartiles.
- **T2:** model coupling against its shuffled version, measured relative to the observed reads.
- **T3:** flow vs masked.
- **coef_coupling:** how reproducible the coupling-specific part of each read's kCGM coefficient is
  between observed halves.

![Kernel diagnostic](kcgm-finetuning-cre-coupling/kernel_diagnostic.png)

*Soft Tanimoto and pair-energy on level residuals see the coupling best (T2 z 15.8 and 17.9) and
give the most reproducible coupling part of the per-read coefficient (0.15 and 0.11). Quadratic and
pair-product kernels are worse than useless. Even the best kernel's per-read coupling signal
reproduces at only about 0.15.*

- **T3 (flow vs masked) is about 0 for every kernel**, consistent with the tie on the benchmark.
- **Gradient SNR, REINFORCE at 64 reads** (`pilot/snr`, `snr_masked`):
  - flow at η = 1: energy 0.044, pair-energy 0.041, soft Tanimoto 0.034;
  - flow at η = 0.5: about 0;
  - masked: 0.005–0.017.
- **Real-target overfitting run** (pair-energy, η = 1, lr 5e-5, no KL; `overfit_pairenergy_eta1`):
  - The MMD fell from 9.5 to its noise floor by step 25–50, by fixing CRE means and accessibility.
    Residual means were off by up to 0.4 SD, and accessibility was 0.109 vs 0.099.
  - Pair-r MAE did not improve (0.095 → 0.10–0.11).
  - Without a KL term the model then random-walked: accessibility swung 0.094–0.143 and the KL to
    base reached 200–400 nats.
- **Synthetic pair-energy run** (lr 1e-5, λ 0.1, 128 reads; `synth2_pairenergy_lr1e-5_kl0.1`):
  - The tilted pair moved only 0.089 → 0.099 by step 50, with KL about 3 nats.
  - The MMD barely registered a 0.39 change in one pair's r: starting MMD 1.3 against per-batch
    swings of −0.5 to +1.4.

**Why.** The coupling error enters MMD² as about Δr², roughly 1% of the kernel scale. Once the
means match, it is far below the estimator noise. That motivated targeting the partial r directly.

## 4. The correlation objective: REINFORCE gradient SNR, and why it misled

**Parameter-space SNR**, REINFORCE at η = 1, one region, 16 replicates (`snr_corr_n*`, `snr_syn_n*`,
job 55718116; `snr_syn`, job 55720209). SNR is Σ(mean² − var/R)/Σvar.

| Reads | corr objective SNR (half-cos) | pair-energy SNR (half-cos) |
|---|---|---|
| 64 | −0.020 (0.05) | 0.041 (0.52) |
| 128 | −0.026 (−0.15) | 0.082 (0.53) |
| 256 | −0.029 (−0.16) | 0.209 (0.68) |
| 512 | −0.015 (−0.02) | 0.433 (0.72) |
| 1024 | +0.018 (0.25) | 0.71 (0.78) |

- On the synthetic target, where marginals match by construction, pair-energy's SNR at 128 reads
  is −0.002. Its real-target signal is therefore the marginal mismatch.
- The correlation objective's SNR on the synthetic target is −0.004 (128 reads) and −0.012
  (512 reads).
- **Multi-region SNR** (job 55720576): the gradient summed over the 16 train windows, 128 reads
  each (sum weighting). Correlation objective SNR 0.089, between-region alignment 0.27. The descent
  checks below show that this consistency does not mean transfer.

From these numbers I first estimated 200–1,000 GPU-h per region for REINFORCE. **That estimate
was wrong**, because parameter SNR does not govern progress here. The descent checks (section 5)
show that a single 128-read REINFORCE step lowers the held-out loss 81% of the time. The objective
is sensitive along a few parameter directions. Most gradient variance lies in directions it
ignores, so two gradients can be nearly orthogonal and still both help.

**Synth3** (REINFORCE, corr objective, synthetic pair (1, 3) at β 0.5, lr 1e-5, λ 0.1, 128 reads,
200 steps; 1,024 evaluation reads, SE about 0.03):

| Pair | 0 | 1 | 2 | 3 | 4 | **5 (tilted)** | 6 | 7 | 8 | 9 | mean |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Synthetic target | .18 | .16 | .25 | .06 | .08 | **.47** | .18 | .19 | .04 | .12 | .175 |
| Step 0 | .08 | .06 | .13 | .07 | .09 | **.09** | .03 | .09 | .03 | .04 | .066 |
| Step 200 | .18 | .12 | .23 | .14 | .16 | **.16** | .09 | .12 | .05 | .09 | .132 |

- The coupling rose uniformly, by about 0.07 per pair, including pairs with no gap.
- Tilting the reads toward one pair also raised its correlated neighbours, so "raise all pairs" is
  partly correct for this target.
- KL peaked at 14 nats, profile r stayed at 0.993, and one val-control pair rose 0.16 → 0.26.

## 5. Pathwise and weighted-FM estimators, and the descent checks

- **Pathwise through the ODE** (η = 0; job 55723013). Each read is a deterministic function of its
  start noise.
  - **The gradient is exact.** The finite-difference ratio is 0.97–1.02 through 2 steps.
  - **At 16 steps it explodes.** The gradient norm is 1112 (vs 10.5 at 2 steps), and the
    finite-difference ratio is 0.017 at ε = 1e-3.
  - **Cause:** the self-logit 2t·x/σ² ≈ 22 makes the final probabilities very steep near t = 1.
- **Weighted FM** (jobs 55767538, 55767539) never backpropagates through the sampler.

**Mean-gradient descent check.** The step is along the mean of 16 × 128-read gradients, scored on
1,024 fixed held-out reads. The table gives the held-out Δloss and the parameter SNR.

| Estimator | Real target: SNR (half-cos) | Real Δloss at α = 0.01 / 0.03 / 0.1 | Synthetic Δloss at α = 0.01 / 0.03 | Time per gradient |
|---|---|---|---|---|
| REINFORCE η = 1 | −0.026 (−0.15) | −0.039 / **−0.082** / +0.25 (base 0.270) | −0.024 / −0.029 (base 0.227) | 22 s |
| Pathwise, all 16 steps | 0.089 (0.67) | −0.068 / **−0.166** / +0.20 (base 0.289) | −0.037 / −0.054 (base 0.249) | 25 s |
| Pathwise, last 4 steps | 0.012 (−0.07) | −0.008 / −0.011 / −0.073 | — | 11 s |
| Pathwise, last 2 steps | 0.025 (0.32) | −0.005 / −0.012 / −0.057 | −0.001 / +0.008 | 6 s |
| Pathwise, last 1 step | 0.026 (0.31) | −0.006 / −0.012 / −0.049 | −0.000 / +0.009 | 5 s |
| **Weighted FM** | **0.161 (0.91)** | −0.056 / **−0.165** / worse | −0.001 / worse | **7.3 s** |
| Random direction | — | ≤ 0.001 | ≤ 0.001 | — |

**Per-replicate descent** (job 55724468; `descrep_*`). Each cell is a single 128-read gradient:
the mean held-out Δloss, with the share of the 16 steps that helped in brackets.

| Estimator | Real, α = 0.01 | Real, α = 0.03 | Synthetic, α = 0.01 | Synthetic, α = 0.03 |
|---|---|---|---|---|
| REINFORCE η = 1 | −0.014 (81%) | −0.021 (62%) | −0.010 (100%) | −0.011 (50%) |
| Pathwise, all steps | −0.030 (69%) | −0.075 (75%) | −0.004 (50%) | −0.036 (81%) |
| Pathwise, last 2 steps | +0.000 (38%) | −0.003 (56%) | +0.002 (25%) | — |
| Weighted FM | −0.022 (56%) | −0.070 (75%) | −0.008 (69%) | −0.018 (62%) |

How to read these:
- REINFORCE and pathwise are scored with their own samplers: SDE with hard calls vs ODE with
  expected moments. Compare patterns and hit rates, not the third decimal.
- Weighted FM's single steps fall into two clusters, about −0.15 or about 0. That suggests one
  nearly fixed direction, which a batch either catches or misses.
- On the synthetic target weighted FM's consistency disappears (SNR −0.026, half-cosine −0.02).
  *Inference:* its strong, consistent real-target direction is the global coupling correction. On
  these windows that correction was itself inflated by selection (section 7).

**Pathwise training on the synthetic target** (jobs 55724129 and 55725648; 300 steps, 128 reads;
`train_synth_pw_*.jsonl`):
- The loss fell about 30% (0.27 → 0.19), but through a broad rise in coupling. Full pathwise at
  lr 3e-6, step 0 → 300:
  - tilted pair 0.10 → 0.16 (target 0.47);
  - pair 3 0.16 → 0.21, although its target is 0.06;
  - pair-r MAE 0.085 → 0.088.
- lr 1e-5 briefly collapsed accessibility to 0.05 at step 200, then recovered.
- The denoiser KL at λ = 0.1 froze training: no change at step 50.
- K = 2 at λ = 0 reached mean r 0.166 at step 200 (target 0.175), with no MAE gain and
  accessibility drifting to 0.116 (observed 0.090).
- In all runs the rise carried over to one val-control window: pair Pearson 0.33 → 0.42, mean r
  0.044 → 0.06–0.07. That is one window, and the runs share the evaluation seed.

## 6. Multi-region descent: does a summed step transfer to unseen windows?

**Setup:**
- **Gradient:** the correlation objective summed over the 16 train windows, 128 reads each, then
  averaged over R replicates. R = 2 is 4,096 reads; R = 8 is 16,384 reads.
- **Scoring:** fresh held-out reads (512, fixed) in each train window and in 8 val windows the
  gradient never saw. The tables give the mean relative change, with the share of windows improved
  in brackets.

**Sum weighting** (job 55725004): no transfer. The 28-pair window chr12:56112835 dominated the
step. Its own loss fell by 0.40 while most others rose, and the regions' expected gradients were
nearly orthogonal (pathwise between-region alignment 0.03).

**Equal weighting**, each window's loss averaged over its pairs (`--pair-mean`; jobs 55766471 and
55767539). R = 8:

| Estimator | Train, α = 0.01 | Val, α = 0.01 | Train, α = 0.03 | Val, α = 0.03 |
|---|---|---|---|---|
| REINFORCE η = 1 | +5.0% (38%) | −1.8% (5/8) | +11.8% (38%) | −2.4% (5/8) |
| Pathwise, all steps | −0.9% (56%) | −1.7% (5/8) | +30% (38%) | +7.1% (4/8) |
| Weighted FM | −2.9% (56%) | −1.1% (4/8) | **−12.8% (75%)** | **+4.2% (3/8)** |
| Random direction | 0.0% | 0.0% | 0.0% | 0.0% |

- **R = 2 was no better.**
  - REINFORCE at α = 0.01 looked like transfer (val −5.8%, 6/8), but went to 0.0% (4/8) at
    α = 0.03.
  - Pathwise: val +9.5% (2/8) at α = 0.01, +16% (1/8) at α = 0.03.
  - Weighted FM: val +3.0% (3/8) at α = 0.01, +16% (3/8) at α = 0.03.
- **At α = 0.1 every run is worse on both train and val windows.**

![Multi-region transfer](kcgm-finetuning-cre-coupling/multiregion_transfer.png)

*Per-window relative change in held-out loss for the R = 8 equal-weight steps. The one direction
that improves most of its own train windows (weighted FM, α = 0.03) makes the unseen val windows
slightly worse. Val changes scatter ±20–50% around medians of about 0, and the windows that improve
differ between estimators.*

**Built-in control.** The val windows were selected the same way as the train windows, including
on observed coupling, so their targets are inflated by the same bias (section 7). A shared "more
coupling" step should therefore have helped them too, and it did not.

The planned follow-up was conditional on a val improvement, so it was not run: multi-region
training on 300 windows, then the val benchmark with 3 seeds (`transfer_bench.sbatch`).

## 7. Selection bias: the model is not globally under-coupled

The pilot windows came from `pick_regions_all.py`, which ranks by observed `window_mean_r` and
`table_mean_abs_r` as well as CRE and molecule counts. Their observed mean pair r was 0.14–0.18,
against 0.04–0.10 for the model. That gap is mostly regression to the mean.

`selection_check.py` covers all 3,494 val pairs, with the model averaged over seeds 1–3. Pairs are
selected on observed half 1 and evaluated on half 2:

| Pairs | n | Observed r, held-out half 2 | Model r |
|---|---|---|---|
| All (full data) | 3494 | 0.030 | 0.025 |
| half-1 r > 0.2 | 625 | 0.032 | 0.038 |
| half-1 r > 0.1 | 1231 | 0.038 | 0.033 |
| half-1 p < 0.01 | 84 | 0.071 | 0.047 |
| half-1 p < 0.001 | 16 | **0.193** | **0.090** |

Binned by the model's own r, observed coupling tracks it: 0.136 vs 0.154 for model r in
(0.1, 0.2], and 0.235 vs 0.195 above 0.2.

**Consequences:**
- The global coupling direction every estimator found easily was partly fitting targets inflated
  by selection. Applied globally, it would over-couple the many pairs that are correctly near 0.
- The pilot evaluations' "observed" mean r values are inflated the same way.
- The only measured deficit is the strong, replicable tail, and fixing it needs pair-specific
  learning. None of the experiments showed signs of pair-specific learning, on one window or
  across windows.

## Interpretation

*Inference:* the coupling the model misses is in a small set of strong pairs. The fine-tuning
gradients that reach it are specific to each window: they fit that window's 50–100 observed
molecules through the read-side body. They do not change shared features that predict which pairs
couple. That information would have to come through the DNA path, which gets little gradient
signal.

This agrees with the 2026-12-10 findings:
- hidden-span training and more capacity did not help;
- train and val chromosomes reach the same share of the ceiling.

Neither the training objective nor the architecture seems to be what holds the model back. The
likely limit is how much pair-specific signal the training data contain: about 10% per-pair
reliability with roughly 60–80 molecules per pair. This is not shown directly.

The negative result is about first-order transfer of fine-tuning steps from 16 windows to 8, at
step sizes up to α = 0.1 in parameter norm. A long multi-region run could in principle accumulate
a small shared direction that these checks can't resolve. With val changes centred on 0 for all
three estimators, I don't expect it to.

# Related Notes

- [Sampled CRE-pair coupling of 16 kb models](../2026-12-10/cre-pair-long-range-gap.md): defines
  the pair-dense benchmark, ceilings and pair tables used here. Its "models underfit pair coupling"
  conclusion is refined by the calibration result in section 7: the models are calibrated except
  for the strong tail.
- [SDE sampler of the 16 kb flow model](../2026-12-10/sde-sampler-16kb-flow.md): the η-stochastic
  sampler whose trajectory likelihood the REINFORCE estimator uses. It flagged the noisy set-level
  reward that motivated per-read kCGM coefficients.
- [Long-range evaluation suite](../2026-11-16/long-range-evaluation-suite.md): split-half
  ceilings and the reliability framework behind the seed analysis.
- [Covariation decline and annealing](../2026-12-02/covariation-decline-annealing.md): the e25
  recipe (85% LR floor) of the model fine-tuned here.

# Open Questions

- **Can the strong-tail pairs be learned at all from sequence?** One check: whether the top
  roughly 2% of pairs share features (CTCF, promoter–enhancer, distance) that the DNA path could
  represent. If they do, a supervised pair head on DNA features would test learnability without
  sampling.
- **Would unfreezing more of the DNA path, or training it alone, change transfer?** It gets the
  least signal now. This would only matter if such features exist.
- **Would long multi-region training show a small transferable effect the first-order checks
  miss?** It would cost about 300 windows × a few hundred weighted-FM steps (a few GPU-hours),
  with unbiased window selection. It was not run, given the results.
- **Weighted FM as a general fine-tuning estimator for SMFNet.** Its SNR and cost advantage over
  REINFORCE and pathwise should carry over to other distribution-level objectives where a global
  correction *is* wanted, for example the per-molecule level spread (flow 0.84 of observed).

# Sources

**Environment** for every run: an interactive L40S node (exclusive-process GPU, so runs there are
sequential) or Slurm arrays on `btrippe,hns,akundaje,owners` with `--requeue`.

```bash
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH PIXI_CACHE_DIR=$SCRATCH/pixi-cache CONDA_OVERRIDE_CUDA=12.0
export PYTHONPATH=$HOME/repos/SMFNet_kcgm/src PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
P="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
CK=/scratch/users/diamant/smf_models/GM12878_fiberseq_figwig_16kb_flank1024_alphagenome_unet_attn_muon_ema_k9_dilated_recipe85_25ep_b2095_flow/periodic/epoch24.ckpt
cd $HOME/repos/SMFNet_kcgm
```

**Code commits** on `nd_kcgm` (dev):
- 0e31962: MMD pilot, flow and masked policies.
- 6efb2aa: LOO partial-r objective.
- 4e59706: multi-region SNR, pathwise ODE gradient.
- a546569: pathwise training, denoiser KL, descent checks, multi-region training, checkpoint export.
- 01e813c: `--pair-mean`.
- 7338727: weighted FM estimator.

**Scripts and job IDs.** Scripts are copied to
[`kcgm-finetuning-cre-coupling/scripts/`](kcgm-finetuning-cre-coupling/scripts/). Run directory:
`$SCRATCH/smfnet_figwig/kcgm/`.

| What | Script | Job / run | Outputs (`$SCRATCH/smfnet_figwig/kcgm/`) |
|---|---|---|---|
| Independent seeds 1–3 | `seeds_sample.sbatch`, `seeds_common.sh`; `seed_analysis.py` | 55691798 | `seeds/` |
| 2×2 statistics | `binary_pairs.py` | CPU | `binary_pairs_thr0.3.txt` |
| Kernel diagnostic | `mmd_diag.py` (`DONOR=1`), `fig_kernels.py` | CPU | `diag_val{,_donor}.{tsv,txt}`, `figs/kernel_diagnostic.png` |
| MMD overfitting and synthetic runs, synth3 | `pilot_run.sh`, `corr_chain.sh` | interactive | `pilot/overfit_pairenergy_eta1`, `synth2_pairenergy_*`, `synth3_corr_*`, `snr_corr` |
| SNR vs batch size | `snr_batch.sbatch`, `snr_syn.sbatch` | 55718116, 55720209 | `pilot/snr_corr_n*`, `snr_syn_n*` |
| Multi-region SNR | `snr_multi.sbatch` | 55720576 | `pilot/snr_multi16_*` |
| Pathwise K sweep + REINFORCE, descent | `snr_pathwise.sbatch` | 55723013 | `pilot/snr_{real,syn}_*` |
| Per-replicate descent | `desc_rep.sbatch` | 55724468 | `pilot/descrep_*` |
| Synthetic pathwise training | `pw_train.sbatch`, `pw_full.sbatch` | 55724129, 55725648 | `pilot/synth_pw_*` |
| Multi-region descent, sum weighting | `multi_descent.sbatch` | 55725004 | `pilot/multidesc_{score_eta1,pw_kall}_r{2,8}` |
| Multi-region descent, equal weighting | `multi_descent_pm.sbatch`, `multi_descent_fm.sbatch` | 55766471, 55767539 | `pilot/multidesc_pm_*` |
| Weighted FM SNR and descent | `fm_diag.sbatch` | 55767538 | `pilot/descrep_{real,syn}_fm` |
| Selection-bias check | `selection_check.py` (run in `seeds/`) | CPU | inline output, section 7 |
| Window ranking | `pick_regions_all.py` | CPU | `regions_ranked{,_val}.tsv` |
| Transfer benchmark (prepared, not run) | `transfer_bench.sbatch` | — | `bench/` |

**Results.** Result JSON (`snr.json` per run, renamed to the run name), text summaries and training
logs (`train_*.jsonl`) are in
[`kcgm-finetuning-cre-coupling/results/`](kcgm-finetuning-cre-coupling/results/).

**Example command** (equal-weight multi-region descent, weighted FM, R = 8; region lists as in
`multi_descent_pm.sbatch`):

```bash
$P python scripts/kcgm_pilot.py snr --checkpoint $CK --samples $R/eval16_pairs_train/samples_flow_e25/samples.h5 \
  --pairs $R/long_range/cre_pairs_train1218/cre_pairs.tsv --region chr12:89846910-89865408 --regions <16 train windows> \
  --control-samples $R/eval16_pairs/samples_flow_e25/samples.h5 --control-pairs $R/long_range/cre_pairs_val/cre_pairs.tsv \
  --control-val <8 val windows> --out $L/multidesc_pm_fm_r8 --pair-mean --kernels corr --estimator fm --fm-draws 4 --etas 0 \
  --multi-descent --reads 128 --steps 16 --chunk 32 --reps 8
```

**Figures:**

```bash
cd $SCRATCH/smfnet_figwig/kcgm
$P python fig_kernels.py diag_val_donor.tsv figs/kernel_diagnostic.png
$P python fig_transfer.py pilot figs/multiregion_transfer.png
```

**External sources:**
- kCGM reference implementation: `~/repos/cgm_final/cgm/cgm/cgm_distribution.py`
  (`_mmd_calibration_terms`).
- MD-FM prototype: `~/repos/SMFNet_public/flow_matching/` (`README`, `mirror_descent_fm.py`).
