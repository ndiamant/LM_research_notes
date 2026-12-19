---
title: WVS pluralistic alignment pilots - kCGM vs SFT, mirror descent, and training-free baselines on Qwen3-4B
date: 2026-12-18
project: cgm-distribution
agent: claude-code
status: draft
sources:
  - cgm_distribution/wvs/ (calibrate_wvs.py, finetune_wvs.py, mirror_descent_wvs.py, evaluate_wvs.py, prompt_baselines.py, reweight_baseline.py, diagnose_kernels.py, plot_wvs_results.py)
  - /scratch/users/diamant/wvs_runs/2026-12-17_lr_pilot_tf32
  - /scratch/users/diamant/wvs_runs/2026-12-17_lambda_sweep
  - /scratch/users/diamant/wvs_runs/2026-12-17_baselines
  - /scratch/users/diamant/wvs_runs/reference_tf32
tags:
  - wvs
  - pluralistic-alignment
  - kcgm
  - sft
  - mirror-descent
  - energy-distance
  - kernels
  - baselines
  - qwen3
---

# Summary

We fine-tune Qwen/Qwen3-4B-Instruct-2507 (LoRA r=32) to reproduce the joint
distribution of World Values Survey wave 7 US respondents' answers to the
"justifiable" battery (Q177-Q195, 1-10 scale). Training uses 11 items, and 8
items are held out. Methods are compared on KL to the base model against
distributional fit. All numbers are single-seed pilots.

The most important finding is about the base model. It is nearly
deterministic for a given prompt: its own completions average about -4.2 nats.
The apparent diversity of its answers comes from the random question order.
The same answer vector presented under a different order costs about 40 nats,
and real respondents' answers about 60 nats. Since KL is measured for each
prompt, any model that is population-like for each prompt sits tens of nats
from base. At λ=1 (KL about 2.5) all methods barely move. At λ=1e-3 they
reach KL 50-70.

At λ=1e-3, SFT reaches the respondent sampling floor on the training items at
KL 52, and it beats REINFORCE kCGM (energy distance, KL 66) on every metric.
SFT's KL is inflated by a target-format bug, since fixed. Mirror descent
(ported from flow_matching MD-FM) matches kCGM's correlation fit at KL 12, but
it had not converged after 60 outer steps. No method recovers correlations on
the held-out items. Persona prompting is the only method that improves them,
and only slightly.

# Key Points

- **Training is numerically sound.** Weights are fp32 with TF32 matmuls; bf16
  PEFT rounded small LoRA updates away. The KL estimated in training matches
  evaluation within about 0.4 nats in every run. The mean gap between the
  sampler's and recomputed log-probs is ≤ 0.002 in magnitude, and there were
  no negative or diverging KLs.
- **Invalid outputs.**
  - Scoring unparsable completions as a placeholder vector let energy kCGM
    *exploit* them: a far-away cluster adds spread to an underdispersed model.
  - The fix, now in `cgm` core: the constraint is the discrepancy on valid
    samples only plus a penalty times P(invalid), for both CGM and kCGM.
  - The estimator is unbiased because the valid-sample coefficients sum to
    zero. CGM needed a new leave-one-out baseline for this. Tests are in
    `tests/test_invalid_samples.py`.
- **Kernel analysis.**
  - Energy distance (L2) is blind to answer heaping at 5 and 10, and every
    kernel tried weights correlations weakly.
  - The base model answers items almost independently: mean within-block
    correlation is 0.06-0.10, against 0.46 for respondents.
  - Whitened energy wins only on its own metric. It loses on W1, TV and
    Spearman at both λ=1 and λ=1e-3, and at λ=1e-3 it makes correlations
    worse than base.
- **Metrics adopted** (user decision: heaping is a response style, not a value):
  - per-item 1-Wasserstein, the headline marginal metric;
  - RMSE of weighted Spearman correlations, for dependence separate from the
    marginals;
  - whitened energy distance, for the joint distribution;
  - TV as a secondary metric.
- **Learning rate.** All methods use 3e-5. At 1e-4, KL overshoots to about 8
  early and is still recovering at step 300.
- **Training-free baselines.**
  - Temperature does nothing.
  - Persona prompting improves marginals and correlations at a mixture KL of
    15-20 nats. It is the only method that improves held-out correlations.
  - Showing respondents in the prompt (few-shot) improves marginals at KL
    21-34.
  - Reweighting base samples (minimum-KL tilt) reaches the best train-item
    correlation (0.21) at KL about 5, but with an effective sample size of
    about 28 out of 7,500. It is degenerate.

![KL to base vs fit on training items](wvs-pilot-results/kl_vs_fit.png)

*Fit on the 11 training items against KL to base: only SFT at λ=1e-3 reaches
the respondent floor; λ=1 runs barely move. Mirror descent gets kCGM's λ=1e-3
correlation fit at about a fifth of the KL, and the training-free baselines
cluster at 5-35 nats with modest gains. In the right panel, the unlabeled gray
triangles near the mirror-descent point are persona and few-shot.*

# Details

## Setup

- **Data.** WVS-7 US complete cases: 1954 train and 489 test respondents,
  split 80/20 with seed 0. Survey weights (`W_WEIGHT`) are used everywhere.
  The license forbids redistribution, so raw data stays on `$SCRATCH`.
- **Items.** The 11 training items are Q177-Q179, Q181-Q185, Q187, Q188 and
  Q193. The 8 held-out items are Q180, Q186, Q189-Q192, Q194 and Q195, which
  include the whole violence group and the death penalty as a control.
- **Prompt.** Questions appear in a random order for each sample, and sampling
  uses pure temperature 1 (no top-k or top-p). The training prompt lists the
  11 training items. The evaluation "full prompt" lists all 19, so held-out
  items can be scored jointly.
- **Training.**
  - 300 steps at batch 128, warmup followed by cosine decay, gradient
    clipping at 1.
  - Loss weighting is normalized: λ/(1+λ)·KL + 1/(1+λ)·constraint.
  - The kCGM kernel is auto-scaled so the base model's discrepancy is 10, and
    the invalid-rate penalty is also 10.
- **Evaluation.** 2048 samples per prompt, metrics on valid completions only.
  The respondent floor scores train respondents against test respondents.

## λ=1 pilot (learning rate 3e-5)

| run | W1 train | TV train | Spearman train | KL |
|---|---|---|---|---|
| base | 1.66 | 0.48 | 0.296 | 0 |
| kCGM energy (raw) | 1.36 | 0.43 | 0.273 | 2.6 |
| kCGM energy (whitened) | 1.45 | 0.45 | 0.298 | 2.5 |
| kCGM mean matching (raw) | 1.39 | 0.46 | 0.267 | 3.4 |
| kCGM mean+cov ("moments", whitened) | 1.51 | 0.47 | 0.292 | 2.5 |
| SFT (old format) | 1.64 | 0.47 | 0.293 | 1.5 |
| floor | 0.20 | 0.07 | 0.059 | - |

## λ=1e-3 (nearly unregularized), seed 0

| run | W1 train | TV train | Spearman train | KL | W1 held-out | Spearman held-out |
|---|---|---|---|---|---|---|
| base | 1.66 | 0.48 | 0.296 | 0 | 1.17 | 0.140 |
| SFT (old spaced format) | **0.22** | **0.07** | **0.072** | 52 | **0.90** | 0.162 |
| kCGM energy (raw) | 0.46 | 0.23 | 0.238 | 66 | 0.99 | 0.238 |
| kCGM energy (whitened) | 0.86 | 0.48 | 0.383 | 71 | 0.89 | 0.292 |
| kCGM mean matching (whitened) | 0.87 | 0.42 | 0.338 | 56 | 1.04 | 0.225 |
| mirror descent, energy (raw), 60 outer steps | 0.99 | 0.37 | 0.240 | 12 | 1.17 | 0.163 |
| floor | 0.20 | 0.07 | 0.059 | - | 0.16 | 0.067 |

- **SFT.** It is maximum likelihood on complete respondent vectors, so it gets
  dense supervision of the joint distribution. REINFORCE kCGM gets one noisy
  scalar per sample, and its constraint was still falling at step 300 (1.46 →
  0.43). Inference: the comparison at low λ favors SFT partly because kCGM
  was under-trained.
- **SFT novelty.** It is 0.93, meaning 7% of samples exactly match a training
  respondent. Respondents themselves match each other more often (floor 0.89),
  so this isn't a memorization flag.
- **Held-out items.** Every fine-tuned method makes held-out correlations
  worse than base (0.14 → 0.16-0.29).

## Format and question-order effects on KL

- **Format.** The base model writes `3,1,10` in about 95% of samples. SFT
  targets were `3, 1, 10`, which costs about 13 nats of format KL.
  `WVSModel.encode_answers` now uses `","`. **All SFT results above used the
  old format and should be rerun.**
- **Question order.** The same answers under a fresh question order cost about
  40 nats under base. The reason: base is nearly deterministic for a given
  order, and its answers depend on the order.
- **Consequences.**
  - Any method that makes answers order-invariant pays tens of nats. SFT does
    this, since it randomizes the order of the target answers.
  - Matching the population for each prompt requires KL far above the λ=1
    regime, so the informative λ range is probably ≤ 0.1.
  - The mirror-descent projection therefore uses each resampled sample's own
    prompt, not a fresh order.

## Mirror descent (port of flow_matching MD-FM)

`wvs/mirror_descent_wvs.py` follows `finetune_md_fm_vel_reg`. Each outer step:

1. Sample 512 completions and add the valid ones to a decaying buffer (decay
   0.75, up to 8 batches).
2. Compute the energy-distance witness g against the buffer, with
   self-pairs excluded.
3. Tilt the buffer weights by exp(-η[g + λ log(p_j/p_base)]), with η chosen
   by bisection so ESS/ESS_buffer = 0.65.
4. Project with 16 SFT steps (batch 64) on resampled sequences.

The KL term is exact because LM log-densities are tractable, unlike in flow
matching.

Over the run, ESS held at 0.65 and η rose from 0.09 to 0.18. Validity went
from 94% to 100%. Training KL (12.05) matches evaluation (12.11). The constraint
and KL kept moving steadily:

| outer step | 0 | 20 | 40 | 59 |
|---|---|---|---|---|
| constraint (10 at base) | 10 | 7.0 | 3.9 | 2.75 |
| KL | 0 | 3.8 | 9.1 | 12.1 |

ESS-limited steps act as a trust region, so the run traces a slow path toward
the λ=1e-3 optimum. Early in the run it is not clearly better than REINFORCE:
constraint about 8.6 at KL 2, against about 6.2 at KL 2.5 for kCGM at λ=1. The
scales are estimated separately, so this comparison is rough.

## Training-free baselines

These use the base model only. For persona and few-shot, the model is a
mixture over prompts. Their KL is given as a bracket from scoring each
completion under 8 contexts that share the same question order: including the
sampled context gives an upper bound, and excluding it gives a lower bound.

| baseline | W1 train | Spearman train | KL | W1 held-out | Spearman held-out | novelty |
|---|---|---|---|---|---|---|
| temperature 0.7-2.0 | 1.64-1.66 | 0.29-0.30 | 0.2-4.9 | 1.16-1.17 | 0.14-0.15 | 1.00 |
| persona (demographics, ideology, religiosity) | 1.13 | 0.229 | 15-20 | 1.05 | **0.128** | 0.99 |
| few-shot, 5 respondents | 1.24 | 0.229 | 21-34 | 1.02 | 0.166 | 0.94 |
| few-shot, 20 respondents | 1.21 | 0.229 | 22-34 | 0.98 | 0.150 | 0.95 |
| reweight base samples to marginals (raking) | 0.83 | 0.385 | 5.4 | 1.01 | 0.288 | 0.89 |
| max-ent tilt to marginals + pairwise moments | 1.23 | 0.212 | 5.3 | 0.98 | 0.188 | 0.93 |

- **Persona.** Prompts use weighted-resampled train respondents' sex, age,
  marital status, education, income group, religion, importance of religion,
  left-right self-placement, race/ethnicity (US codes, matching the Ipsos
  KnowledgePanel scheme) and urban/rural. Party and region are omitted
  because their US codes are uncertain.
- **Few-shot.** Held-out answers in the shown respondents are replaced by "?".
- **Reweighting.** It uses an 8192-sample base pool. Matching marginals alone
  makes correlations worse; also matching pairwise moments keeps them.

## Kernel diagnostic

`wvs/diagnose_kernels.py` scores each kernel's discrepancy as a fraction of
the base model's. Two of the rows are synthetic versions of the respondents.

| kernel | correlations removed | heaping removed | base with marginals fixed |
|---|---|---|---|
| energy L2 | 0.06 | 0.003 | 0.04 |
| one-hot Tanimoto | 0.04 | 0.38 | 0.03 |
| energy on whitened answers | 0.11 | 0.004 | 0.08 |
| mean + covariance (quadratic) | 0.32 | 0.005 | 0.21 |

- Symmetrized (thermometer) Tanimoto equals (99 − L1)/(99 + L1), close to L1
  energy distance, so it mostly matches marginals.
- One-hot Tanimoto equals (11 − Hamming)/(11 + Hamming), which is categorical.
- Pairwise (ANOVA-2) kernels are still dominated by marginals.

Whitening looked more correlation-sensitive here, but in training it did not
help (see the λ=1e-3 table).

## Literature context (abstracts and summaries only)

- Closest fine-tuning baselines: per-question distribution fine-tuning (Cao et
  al. 2025, which uses WVS; Suh et al. 2025) and FR-LLM (2026, joint
  questionnaire coherence through a marginal model, a respondent model and IPF
  reweighting).
- Williams et al. (ACL Findings 2026): neither persona prompting nor
  demographic fine-tuning reproduces WVS correlations. This supports the
  Spearman metric.
- MaD-RL (2026) uses the same base model, with a group-frequency RL reward for
  a single categorical attribute.

# Related Notes

- [G2PT kCGM gradient SNR](../2026-07-29/g2pt-kcgm-gradient-snr.md): REINFORCE
  gradient SNR for kCGM is low and grows with batch size. That is consistent
  with kCGM being under-trained relative to SFT at λ=1e-3 here.

# Open Questions

- SFT needs a rerun with the corrected `3,1,10` format before its KLs are
  comparable.
- Where does the kCGM/SFT crossover sit? λ ∈ {0.01, 0.03, 0.1, 0.3} are the
  informative runs. Inference: λ ≥ 10 will sit at base.
- Should the sweep use raw rather than whitened energy? The evidence favors
  raw; the user has not decided yet.
- Would kCGM close the gap to SFT with more steps or a larger batch at small
  λ? Its constraint was still falling.
- A longer mirror-descent run (about 200 outer steps), with checkpoints
  evaluated along the way, would give its full KL-fit path and show where it
  converges.
- Held-out correlations: no fine-tuned method transfers them. Persona
  conditioning does slightly, which suggests a latent-persona structure is
  what's missing.
- The per-prompt near-determinism of base makes KL-to-base a harsh axis. Is
  KL conditional on question order the right regularizer, or should the
  order-marginal KL be considered? Open, not tested.

# Sources

Code, in the `cgm_distribution` repo. The WVS changes are uncommitted as of
this note.

- `wvs/calibrate_wvs.py`: kCGM. `--kernel {energy, energy_raw, dot, moments}`,
  where energy, dot and moments use whitened answers.
- `wvs/finetune_wvs.py`: SFT + λ·KL. `wvs/mirror_descent_wvs.py`: mirror descent.
- `wvs/evaluate_wvs.py`: metrics. `wvs/reevaluate_wvs.py`: recomputes metrics
  from saved samples.
- `wvs/prompt_baselines.py`, `wvs/reweight_baseline.py`: baselines.
  `wvs/diagnose_kernels.py`: kernel diagnostic.
- `wvs/plot_wvs_results.py`: the figure.
- `cgm/cgm.py`, `cgm/cgm_distribution.py`, `cgm/utils.py`: valid-sample
  discrepancy plus invalid-rate penalty. Tests: `tests/test_invalid_samples.py`,
  `wvs/test_wvs.py`.

Outputs, on Sherlock `$SCRATCH`. These are purged after 90 days without
modification.

- `/scratch/users/diamant/wvs_runs/reference_tf32`: base evaluation and
  respondent floor.
- `/scratch/users/diamant/wvs_runs/2026-12-17_lr_pilot_tf32`: λ=1 learning-rate
  pilot (jobs 56191858, 56203757, 56208873).
- `/scratch/users/diamant/wvs_runs/2026-12-17_lambda_sweep`: whitened λ=1 (job
  56249699), λ=1e-3 (job 56281248), and mirror descent (run interactively).
- `/scratch/users/diamant/wvs_runs/2026-12-17_baselines`: temperature, persona,
  few-shot, reweight and moments pilot.

Commands, run from `cgm_distribution/wvs`. Environment: `PYTHONPATH=..`,
`HF_HOME=/scratch/users/diamant/models`,
`PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True`, and Python
`/home/groups/btrippe/diamant/miniforge/envs/gemma/bin/python`.

```bash
sbatch submit_wvs_lr_pilot.sh                 # λ=1, 3 methods x 3 LRs
sbatch --array=2 submit_wvs_lambda_sweep.sh   # whitened energy, λ=1, lr 3e-5
sbatch submit_wvs_lambda_1e-3.sh              # energy (whitened, raw), dot, SFT at λ=1e-3
./run_baselines_chain.sh                      # prompt_baselines.py, then moments pilot (interactive GPU)
python reweight_baseline.py $SCRATCH/wvs_runs/2026-12-17_baselines/temperature/T-1.0 \
    $SCRATCH/wvs_runs/2026-12-17_baselines/reweight
python mirror_descent_wvs.py --kernel energy_raw --out_root $SCRATCH/wvs_runs/2026-12-17_lambda_sweep \
    --lambd 0.001 --lr 3e-5 --epochs 60 --batch_size 512 --seed 0
python reevaluate_wvs.py <run dirs>           # recompute metrics after metric changes
MPLCONFIGDIR=../.mplconfig python plot_wvs_results.py kl_vs_fit.png   # figure (then 256-color quantized)
```

Literature:

- Cao et al. 2025, [Specializing LLMs to simulate survey response distributions](https://arxiv.org/abs/2502.07068)
- Suh et al. 2025, [LM fine-tuning on scaled survey data](https://arxiv.org/html/2502.16761v1)
- Meister et al. 2025, [Benchmarking distributional alignment](https://arxiv.org/abs/2411.05403)
- Williams et al. 2026, [Beyond marginal distributions](https://arxiv.org/abs/2601.15755)
- [FR-LLM: Simulating respondents, not single questions](https://arxiv.org/abs/2609.34828)
- [Latent-predisposition personas](https://arxiv.org/abs/2611.29805)
- [MaD-RL](https://arxiv.org/abs/2609.31644)
- [The limits of simulated societies](https://arxiv.org/abs/2609.25760)
- Mohri et al. 2026, [Distributional alignment games](https://arxiv.org/abs/2604.27166)
- Korbak et al. 2022, [On RL and distribution matching](https://openreview.net/pdf?id=XvI6h-s4un)
