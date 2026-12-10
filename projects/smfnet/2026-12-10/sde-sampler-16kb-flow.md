---
title: "Stochastic (SDE / reverse-bridge) sampling of the 16 kb flow model: at eta 0.25-0.5 every metric stays within ~0.003 of the ODE, eta 1.0 costs occupied run lengths and per-molecule spread, and no noise level helps CRE-pair coupling; repeated runs show the model's own pair signal is weak; so the sampler is usable for RL (Flow-GRPO) rollouts, and the obstacle is a noisy set-level reward"
date: 2026-12-10
project: smfnet
agent: Claude Code
status: draft
sources:
  - 16 kb flow e25 model (code d79a770, nd_flow_matching), /scratch/users/diamant/smf_models/GM12878_fiberseq_figwig_16kb_flank1024_alphagenome_unet_attn_muon_ema_k9_dilated_recipe85_25ep_b2095_flow/periodic/epoch24.ckpt
  - Sampling array 55415354 (6 tasks, A100-80GB, ~1 h each), scoring array 55415363 (CPU, 12 min to 4.1 h), summary job 55415590; outputs in $SCRATCH/smfnet_figwig/eval16_sde/
  - ODE baselines from $SCRATCH/smfnet_figwig/eval16_matched/ (standard val windows) and eval16_pairs/ (pair-dense val windows)
  - Flow-GRPO (Liu et al., 2025, "Flow-GRPO: Training Flow Matching Models via Online RL", arXiv:2505.05470), from memory, not re-read for this note
  - User discussion, 2026-12-10 (SDE sampler and RL)
tags: [smfnet, fiberseq, gm12878, 16kb, flow-matching, sampling, sde, ddim, stochastic-bridge, reinforcement-learning, flow-grpo, long-range, cre-pairs, sampling-noise]
---

# Summary

**Question.** Flow-GRPO-style RL needs a stochastic sampler, so how do our evaluation metrics change
when the 16 kb flow model is sampled stochastically instead of with the deterministic ODE?

**Setup.**
- **Sampler:** the existing stochastic step (`sampling.remask` = η in `FlowSchedule.step`) at
  η = 0.25, 0.5 and 1.0. η = 0 is the ODE.
- **Settings:** 512 reads, 32 steps, the 1,000 standard val windows and the 1,000 pair-dense val
  windows of [the CRE-pair note](cre-pair-long-range-gap.md). Each η is paired with the ODE on the
  same regions.

**Results.**
- **Low noise costs nothing measurable.** At η ≤ 0.5, corr-of-corr, profile r, the cropped 2 kb
  metrics and binned co-accessibility all stay within about 0.003 of the ODE. The per-molecule
  level spread drops by 0.003–0.014.
- **η = 1.0 has real costs.**
  - The occupied run-length W1 worsens by 0.62 ± 0.06, as bad as the masked model.
  - The read-mean SD ratio falls from 0.844 to 0.789 of observed, away from the target.
  - Raw long-range co-accessibility falls slightly (0.122 → 0.116 at 2 kb).
  - Accessible runs shorten toward observed (mean 2.76 → 2.69; observed 2.56).
- **No noise level helps CRE-pair coupling.** Every η is at or below the ODE's 0.142, and the
  differences are not monotonic in η.
- **Repeated runs bound the model's own pair signal.** All runs share sampling seed 0, so per-pair
  sampled r agrees between the ODE and each SDE run at Pearson 0.36–0.37. That puts the model's
  reproducible pair-specific signal at SD ≤ about 0.035, and the per-pair sampling noise at SD ≥
  about 0.046 at 512 reads. Averaging four runs lifts the Spearman with observed only from 0.142 to
  0.153.

**Implications.**
- **For evaluation:** keep the ODE.
- **For RL:** the stochastic step is usable for rollouts at η ≈ 0.25–0.5. In Flow-GRPO the SDE is
  only for training rollouts, and the trained velocity field is sampled with the ODE, so the
  sampler's small costs wouldn't carry into evaluation. The obstacle is the reward:
  - our long-range targets are set-level statistics;
  - per-set sampling noise (about 0.09 per pair for a 128-read set) exceeds the model's pair
    signal;
  - the observed targets are themselves only about 10% reliable per pair.

![Read-mean spread and CRE-pair Spearman by sampler noise level](sde-sampler-16kb-flow/sde_eta_spread_pairs.png)

*More sampler noise lowers the per-molecule level spread (flow's main long-range advantage over
masked) and never improves CRE-pair coupling; bars are 95% bootstrap intervals over pairs.*

# Key Points

- **The stochastic step already exists and is exact Gaussian.** `FlowSchedule.step` with η > 0
  (code d79a770) moves x_t to time s by `x_s = s·x̂ + sqrt(σ_s² − τ²)·ẑ + τ·ε`, where:
  - x̂ = tanh(logit/2) = E[x₁ | x_t] per site;
  - ẑ = (x_t − t·x̂)/σ_t;
  - τ = η·σ_s·sqrt(1 − (t·σ_s)²/(s·σ_t)²).

  η = 1 is the exact reverse Gaussian bridge and η = 0 recovers the deterministic step; the
  marginal variance σ_s² is preserved. Every step therefore has a closed-form Gaussian density, and
  the final step is a Bernoulli draw from the logits with an exact log-probability.
- **Relation to Flow-GRPO.** *My understanding, not derived here:* this is the DDIM-η discretisation
  of the same family of marginal-preserving SDEs that Flow-GRPO discretises with Euler–Maruyama,
  `dx = [v + ½g²∇log p_t] dt + g dW`. For our path the score needs no retraining:
  ∇log p_t = (t·x̂ − x_t)/σ(t)².
- **The 16 kb result matches the 2 kb one.** On 2 kb ([2026-12-07 note](../2026-12-07/annealing-isolated-calls-exposure.md)),
  η = 1 changed corr-of-corr by +0.0013 and made reads slightly too smooth (switch rate −3%). At
  16 kb, η = 1's main cost is a lower per-molecule spread.
- **The CRE-pair metric is limited by the model, not by sampling noise.** The shared-seed agreement
  between runs is an upper bound on the model's reproducible signal. Even so, that signal is only
  about 0.035 SD, against 0.043 reliable SD in the observed pairs, and averaging four runs adds
  0.011 Spearman. More sampled reads alone will not change the picture much. This refines the
  "2,048 reads would raise the ceiling" suggestion in [the CRE-pair note](cre-pair-long-range-gap.md):
  the ceiling rises, but the model's score barely does.

# Details

## Full results (paired over the same val regions / pairs; masked e25 for reference)

Source: [results/summary.txt](sde-sampler-16kb-flow/results/summary.txt).

| | ODE (η = 0) | η = 0.25 | η = 0.5 | η = 1.0 | Masked e25 | Observed |
|---|---|---|---|---|---|---|
| Corr-of-corr, matched (full 16 kb) | 0.0380 | +0.0005 ± 0.0002 | +0.0006 ± 0.0002 | +0.0012 ± 0.0002 | −0.0080 | |
| Corr-of-corr, all reads (full 16 kb) | 0.1197 | −0.0001 ± 0.0001 | −0.0001 ± 0.0001 | −0.0006 ± 0.0001 | −0.0176 | |
| Profile r (full 16 kb) | 0.7671 | +0.0006 | +0.0004 | −0.0004 | −0.0041 | |
| Accessible run mean | 2.757 | 2.748 | 2.739 | 2.689 | 2.293 | 2.563 |
| Accessible run W1 | 0.234 | −0.004 ± 0.005 | −0.007 ± 0.005 | −0.015 ± 0.005 | +0.032 | |
| Occupied run W1 | 2.69 | −0.05 ± 0.05 | +0.05 ± 0.05 | +0.62 ± 0.06 | +0.65 | |
| Cropped 2 kb corr-of-corr, all reads | 0.4231 | +0.0003 ± 0.0006 | +0.0002 ± 0.0006 | −0.0007 ± 0.0006 | −0.0323 | |
| Cropped 2 kb profile r | 0.9354 | +0.0001 | −0.0005 | −0.0025 ± 0.0004 | +0.0004 | |
| Cropped 2 kb occupied run W1 | 2.56 | +0.09 ± 0.04 | +0.16 ± 0.04 | +0.61 ± 0.05 | +0.36 | |
| Read-mean SD ratio | 0.844 | 0.841 | 0.830 | 0.789 | 0.656 | 1 |
| Raw co-accessibility at 2 kb / 10 kb | 0.122 / 0.118 | 0.122 / 0.119 | 0.120 / 0.117 | 0.116 / 0.114 | 0.085 / 0.077 | 0.187 / 0.188 |
| Centred co-accessibility at 200 bp / 1 kb | 0.434 / 0.070 | 0.433 / 0.070 | 0.434 / 0.070 | 0.435 / 0.071 | 0.395 / 0.057 | 0.404 / 0.069 |
| Binned 100 bp, partial, trend removed, ≤500 bp | 0.512 | +0.001 | +0.000 | +0.001 | −0.011 | |
| Binned 100 bp, partial, trend removed, 0.5–2 kb | 0.209 | +0.000 | +0.002 | +0.003 ± 0.001 | −0.024 | |
| Binned 100 bp, partial >2 kb | 0.008 | +0.002 ± 0.001 | +0.001 | +0.001 | +0.000 | |

CRE pairs on the pair-dense windows: Spearman of sampled vs observed partial r, with the difference
from the ODE [95% paired bootstrap over pairs]:

| Pairs | ODE | η = 0.25 | η = 0.5 | η = 1.0 | Masked e25 |
|---|---|---|---|---|---|
| All (3,494) | 0.142 | 0.117 (−0.025 [−0.064, +0.016]) | 0.133 (−0.009 [−0.052, +0.029]) | 0.113 (−0.028 [−0.067, +0.011]) | 0.125 |
| ≥75 molecules (1,822) | 0.152 | 0.089 (−0.062 [−0.114, −0.004]) | 0.138 (−0.014 [−0.064, +0.038]) | 0.116 (−0.036 [−0.090, +0.021]) | 0.129 |
| 5–10 kb (1,661) | 0.176 | 0.125 (−0.050 [−0.106, +0.004]) | 0.163 (−0.012 [−0.067, +0.047]) | 0.089 (−0.087 [−0.150, −0.027]) | 0.127 |

The mean sampled partial r is about the same at every η (0.023–0.025, observed 0.030). The two
intervals that exclude zero are subsets out of nine comparisons, and their order in η is not
monotonic, so I read them as noise rather than a dose effect.

## Model-side sampling noise of the pair metric

[`pair_noise_check.py`](sde-sampler-16kb-flow/scripts/pair_noise_check.py) treats the four runs (ODE
and three SDE levels) as repeated samples of the same model. For two runs, cov(x, y) estimates the
signal variance and var − cov the noise variance. Source:
[results/pair_noise_check.txt](sde-sampler-16kb-flow/results/pair_noise_check.txt).

| Run pair | Pearson | Signal SD | Noise SD |
|---|---|---|---|
| ODE vs η = 0.25 / 0.5 / 1.0 | 0.36–0.37 | 0.035–0.036 | 0.046–0.047 |
| η = 0.5 vs η = 1.0 | 0.51 | 0.042 | 0.041 |
| η = 0.25 vs η = 0.5 | 0.68 | 0.049 | 0.034 |

**Caveat:** all runs use `sampling.seed=0` (`SamplingConfig.seed`), so they share the initial noise.
SDE runs at nearby η also share much of their trajectory, which is why η = 0.25 vs 0.5 agree
most. Shared noise inflates the covariance, so the signal SDs are upper bounds and the noise SDs
lower bounds. The ODE vs η = 1.0 pair, which shares the least, is the best estimate: signal SD at
most about 0.035, noise SD at least about 0.046, slightly above the 1/(N − 3) value (0.044) the
512-read ceiling assumes.

For comparison, the observed partial r has a reliable SD of 0.043 (split-half Pearson reliability
0.101). The model's pair-specific spread is therefore at most about 80% of the observed one.
Averaging the four runs gives a Spearman with observed of 0.153, against 0.142 for one run.

## Implications for RL (Flow-GRPO-style), partly inferred

- **Policy.** Rollouts at η ≈ 0.25–0.5 cost almost nothing on any metric. Each step's Gaussian and
  the final Bernoulli give exact log-probabilities, so the GRPO ratio and the KL to the base model
  are closed form. Evaluation can stay on the ODE.
- **Reward (the hard part).**
  - Long-range targets are set-level statistics: pair partial r, read-mean spread, corr-of-corr.
    A GRPO group would be G read sets for the same region, each scored as a set, with its
    log-probability summed over reads and steps.
  - At 128 reads per set, per-pair sampling noise is about 0.09 SD, more than double the model's
    pair signal (≤ 0.035). Within-group advantages would mostly be noise: REINFORCE stays unbiased
    but has very high variance.
  - Observed pair targets are about 10% reliable, so rewarding agreement with them on training
    regions risks fitting noise.
  - Mitigations: pair-dense windows with the reward averaged over pairs, high-molecule pairs, larger
    sets, a less noisy reward (raw long-range co-accessibility, read-mean spread), a KL penalty, and
    a held-out val check.
  - The likely failure mode is reward hacking by inflating per-molecule level variation, which the
    read-mean spread and centred decay curves would catch.
- **Compute (estimate).** About 10 SDE steps per rollout, G sets of 128 reads at 16 kb, plus a
  forward and backward pass per step for the log-probabilities. That's roughly an order of
  magnitude more than a training step per region, so a pilot would be a day or two of H100 time.
- **Ordering.** The hidden-span runs (jobs 55407693 and 55407694; see
  [the CRE-pair note](cre-pair-long-range-gap.md)) attack the same under-weighting of distal
  coupling through the loss, more cheaply. An RL pilot is the next lever if they don't move CRE-pair
  coupling.

# Related Notes

- [Sampled CRE-pair coupling and where the gap is](cre-pair-long-range-gap.md): defines the
  pair-dense windows, the sample-based CRE-pair metric and its ceilings, and the ODE baselines used
  here. It concludes the models underfit pair coupling, which motivates both hidden spans and RL.
- [Annealed models' isolated accessible calls](../2026-12-07/annealing-isolated-calls-exposure.md):
  the 2 kb sampler tests (η = 1 "remask1", 128 ODE steps) that this extends to 16 kb.
- [Covariation decline under annealing](../2026-12-02/covariation-decline-annealing.md): the masked
  model's ReMDM remasking tests, the discrete-diffusion analogue of adding sampler stochasticity.

# Open Questions

- Does an RL pilot with a set-level long-range reward improve held-out CRE-pair coupling without
  inflating per-molecule spread? Which reward is least noisy per unit of compute?
- With independent seeds, what is the model's true run-to-run pair agreement? The shared seed only
  gives bounds.
- Does η matter for the hidden-span models? It would if they learn sharper distal conditionals.

# Sources

Code:
- `FlowSchedule.step` in `src/smf_net/diffusion_schedule.py`, `SMFNet._sample_flow` in
  `src/smf_net/model.py` and `SamplingConfig.remask` / `seed` in `src/smf_net/evaluation/sampling.py`
  (SMFNet d79a770, nd_flow_matching, dev remote).
- Analysis scripts are copied into [sde-sampler-16kb-flow/scripts/](sde-sampler-16kb-flow/scripts/);
  the originals are in `$SCRATCH/smfnet_figwig/recipe/`.

Commands. The three jobs (array tasks 0–2 are the standard windows at η 0.25 / 0.5 / 1.0; tasks 3–5
the pair-dense windows):

```bash
cd $SCRATCH/smfnet_figwig/recipe
sbatch sde16_sample.sbatch                                   # 55415354
sbatch --dependency=aftercorr:55415354 sde16_score.sbatch    # 55415363
sbatch --wait --dependency=afterany:55415363 sde16_summary.sbatch   # 55415590, writes eval16_sde/summary.txt
```

What each script does:
- [`sde16_common.sh`](sde-sampler-16kb-flow/scripts/sde16_common.sh) holds the shared settings.
- [`sde16_sample.sbatch`](sde-sampler-16kb-flow/scripts/sde16_sample.sbatch) runs `scripts/sample.py`
  with `sampling.remask=$ETA`, 512 reads, 128 per chunk, 8 regions per batch.
- [`sde16_score.sbatch`](sde-sampler-16kb-flow/scripts/sde16_score.sbatch) runs `metrics.py`,
  `crop_compare.py` plus `residual_scan.py`, `long16.py` and `binned_cov.py` on the standard windows,
  and `long16.py` on the pair-dense windows.

The noise check and the figure, run through the shared environment:

```bash
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH PIXI_CACHE_DIR=$SCRATCH/pixi-cache CONDA_OVERRIDE_CUDA=12.0
P="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
$P python $SCRATCH/smfnet_figwig/recipe/pair_noise_check.py
$P python sde-sampler-16kb-flow/scripts/make_fig.py out.png   # quantized to 256 colours with Pillow
```

The figure is [sde_eta_spread_pairs.png](sde-sampler-16kb-flow/sde_eta_spread_pairs.png), made by
[`make_fig.py`](sde-sampler-16kb-flow/scripts/make_fig.py).
