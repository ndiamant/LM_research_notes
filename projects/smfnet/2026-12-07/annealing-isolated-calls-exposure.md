---
title: "Why annealed SMFNet models generate too many isolated accessible calls: their conditionals are better calibrated on real reads, and the excess appears only as the model conditions on its own calls (compounding, not a loss-rewarded bias); flow matching's long accessible runs are in the learned flow, not the sampler"
date: 2026-12-07
project: smfnet
agent: Claude Code
status: draft
sources:
  - Generated and observed reads of the 2 kb GM12878 Fiber-seq scans (samples.h5, 1,000 val regions, chr8 and chr20) in /scratch/users/diamant/smf_models/
  - Neighbour-calibration and inpainting run, owners jobs 55096885 (smoke) and 55100538 (code 2429897), outputs in $SCRATCH/smfnet_figwig/calibration/
  - Flow-matching recipe runs and sampler tests started by another agent session (code f57da60, 9a0c11b), read only; $SCRATCH/smfnet_figwig/recipe/sampler_tests_beta2.sh
  - User discussion, 2026-12-07 (the smoothing / irreducible-noise hypothesis)
tags: [smfnet, fiberseq, masked-diffusion, flow-matching, annealing, covariation, run-length, calibration, exposure-bias, compounding, sampling, labelling-noise]
---

# Summary

This follows [the covariation-decline note](../2026-12-02/covariation-decline-annealing.md): deep LR
annealing raises likelihood but lowers the held-out co-variation of sampled reads and shortens
accessible runs. The user proposed that the root cause might be related to why biased,
over-clustered models scored better on the matched corr-of-corr: under irreducible (labelling)
noise, a biased, smoothed or hedged model might lower the loss. Three checks on 2 kb GM12878
Fiber-seq val regions (chr8, chr20; 1 = occupied, 0 = accessible):

- **Local switching of generated reads.** Every masked-diffusion checkpoint switches between
  occupied and accessible 5-7% more often than observed reads, so the models are locally too
  noisy, not too smooth. Annealing moves accessible calls out of runs into isolated calls inside
  occupied stretches (pattern 101: excess over observed +4% -> +8%), while the occupied fraction
  rises toward observed. A 25-epoch anneal branched off the constant-LR run reproduces the original
  run's epoch 100 -> 400 change on every statistic.
- **Calibration on real reads (one forward pass).** The annealed models are better calibrated, with
  lower log loss, in every neighbour context. Inside occupied stretches they predict *fewer*
  accessible calls (paired P(accessible) -0.19 +/- 0.01 x 10^-3 for anneal25 vs run A, -0.56 +/-
  0.02 for e400 vs e100, at a real rate of 0.040), and they remove the unannealed models'
  over-prediction of accessibility next to accessible sites (about +5 x 10^-3).
- **Inpainting from partial real reads.** The annealed models' excess of isolated accessible calls
  appears only as the model fills more of the read. It is negative when the model fills 20% of
  the calls, crosses zero at about 38% (anneal25) or 71% (e400), and reaches +1.05 +/- 0.03 and
  +0.42 +/- 0.04 per 1,000 sites at full generation.

**So the loss is not rewarding a bias that later shows up in samples.** On real context the annealed
conditionals are better and less noise-prone, which is what the masked-diffusion loss measures.
They are worse only when conditioning on the model's own calls, where errors compound. The
training loss never sees such contexts, so likelihood can improve while the generated joint drifts
(inferred: an exposure-bias account of the decline). The smoothing argument does fit flow
matching better, but there too the sampler is not to blame: integrating the learned ODE more
accurately (128 steps) lengthens accessible runs further (3.09 -> 3.19, observed 2.96).

# Key Points

- Masked diffusion samples each site from its predicted probability, so a hedged (shrunk)
  conditional adds random flips and shortens runs; it does not smooth them. The observed direction
  is the reverse of what a "regularized model smooths" story predicts: the high-LR run A (more
  implicit regularization) has accessible runs that are too long (3.14 by epoch 400), and the annealed model has
  runs that are too short (2.76).
- The per-site log loss is a proper scoring rule. A systematic bias could only lower held-out loss
  through a bias-variance trade-off, and here the less biased (annealed) model wins on loss *and*
  on real-context calibration.
- All masked models' over-switching arises mostly from compounding: when the model fills 20% of the
  calls the switch-rate excess at filled sites is +0.7 to +1.1 x 10^-3; at full generation it is
  +6 to +8 x 10^-3 (real rate 0.114).
- Earlier results that fit the compounding account: 32 -> 128 sampling steps did not change the
  masked model's decline (so it is not the parallel tau-leap factorization), and short-range
  coupling rises with annealing (the model responds more strongly to nearby calls, which in
  generation are its own). Linking these to compounding is inferred.
- Flow matching (another session's runs, read only): the deterministic 32-step ODE has nearly the
  observed switch rate. Its long accessible runs come from slightly too few isolated accessible
  calls and a lower occupied fraction. The stochastic bridge (remask1) is the only sampler that
  is genuinely too smooth (switch rate -3%). Its train-minus-val corr-of-corr gap (+0.010) is about
  four times the masked recipe's (+0.0024), with any sampler.

# Details

## Local switching statistics of generated reads

`flip_stats.py`: per region, over the reads' call sites (observed triples with a missing call are
skipped). The table gives the median over 1,000 val regions, with the paired mean difference from
observed in brackets (SE about 0.0001 for the isolated rates, 0.0003 for the switch rate, 0.0006
for the occupied fraction).

| Reads | Occupied fraction | Switch rate | Isolated occupied (010) | Isolated accessible (101) |
| --- | --- | --- | --- | --- |
| Observed | 0.871 | 0.1163 | 0.0182 | 0.0324 |
| Original e100 | 0.861 (-0.009) | 0.1245 (+0.0076) | 0.0202 (+0.0015) | 0.0342 (+0.0018) |
| Original e400 | 0.869 (-0.002) | 0.1226 (+0.0067) | 0.0192 (+0.0008) | 0.0349 (+0.0025) |
| Run A e125 (85% floor, held at peak) | 0.861 (-0.008) | 0.1226 (+0.0061) | 0.0198 (+0.0013) | 0.0337 (+0.0013) |
| anneal25 e25 (branched off run A e100) | 0.869 (-0.002) | 0.1229 (+0.0068) | 0.0191 (+0.0008) | 0.0349 (+0.0025) |
| Masked recipe e100 (100 ep, 85% floor) | 0.864 (-0.007) | 0.1220 (+0.0057) | 0.0196 (+0.0012) | 0.0338 (+0.0014) |
| Flow, ODE 32 steps | 0.866 (-0.004) | 0.1174 (+0.0010) | 0.0191 (+0.0006) | 0.0321 (-0.0003) |
| Flow, ODE 128 steps | 0.861 (-0.008) | 0.1191 (+0.0021) | 0.0197 (+0.0010) | 0.0320 (-0.0003) |
| Flow, remask1 (stochastic bridge) | 0.871 (+0.001) | 0.1132 (-0.0034) | 0.0182 (-0.0002) | 0.0307 (-0.0016) |

Flow rows are the AdamW beta2 0.95 flow run at epoch 100. In Fiber-seq, isolated accessible calls
inside occupied stretches are the most noise-like events (sporadic methylation inside
nucleosomes). Annealing takes accessibility out of contiguous runs and scatters some of it as these
single calls. That shortens accessible runs and weakens co-located accessibility, which is what the
corr-of-corr measures.

## Neighbour calibration on real reads and inpainting

`neighbour_calibration.py`, 2,000 val regions per checkpoint, the dataset's 32 reads per region,
seeded so every checkpoint sees the same reads and (in part 1) the same masks. A site's neighbours
are the read's previous and next called sites. bf16 autocast, as in sampling.

**Part 1, real context.** Training noise (a noise level per read, a mask per site). At masked called
sites whose two neighbours are visible: mean predicted P(accessible) minus the real accessible rate.
Paired checkpoint differences, pooled over noise levels t < 0.6, x 10^-3:

| Neighbours (real accessible rate) | anneal25 - run A: P(accessible) | log loss | e400 - e100: P(accessible) | log loss |
| --- | --- | --- | --- | --- |
| Both occupied, 11 (0.040) | -0.19 +/- 0.01 | -0.23 +/- 0.02 | -0.56 +/- 0.02 | -0.70 +/- 0.04 |
| Both accessible, 00 (0.73) | -5.59 +/- 0.09 | -1.20 +/- 0.15 | -3.72 +/- 0.12 | -3.10 +/- 0.26 |
| Mixed (0.39) | -4.85 +/- 0.06 | -1.26 +/- 0.12 | -4.51 +/- 0.09 | -3.26 +/- 0.20 |

Against the real rate (unpaired, t < 0.2): at 11 sites every model is within 0.8 x 10^-3 of 0.040
(run A +0.52, anneal25 +0.22, e100 +0.78, e400 +0.13, recipe +0.52; SE 0.23). At 00 sites the
unannealed models over-predict accessibility (run A +6.4, e100 +5.2, recipe +5.4; SE 1.8) and the
annealed ones do not (anneal25 +1.7, e400 +1.9).

**Part 2, inpainting.** Each called site of the real reads is masked with probability
cos(pi/2 (1 - t0)), the cosine schedule's masked share at noise level t0, and the masked called sites
are filled with the usual 32-step sampler from step (1 - t0) x 32 (only called sites generated, as
with donated missingness, which matched blanking afterwards in the earlier note). Statistics at
filled sites with two called neighbours, completed read vs real read. t0 = 1 is full generation.

| Share filled (t0) | 20% (0.125) | 38% (0.25) | 71% (0.5) | 92% (0.75) | 100% (1.0) |
| --- | --- | --- | --- | --- | --- |
| Isolated accessible (101), anneal25 - run A | -0.17 +/- 0.02 | -0.02 +/- 0.02 | +0.36 +/- 0.02 | +0.80 +/- 0.03 | +1.05 +/- 0.03 |
| Isolated accessible (101), e400 - e100 | -0.46 +/- 0.03 | -0.33 +/- 0.03 | -0.02 +/- 0.02 | +0.36 +/- 0.03 | +0.42 +/- 0.04 |
| Isolated occupied (010), anneal25 - run A | +0.25 | +0.21 | +0.10 | -0.20 | -0.48 |
| Accessible fraction, anneal25 - run A | -1.27 | -1.38 | -2.12 | -3.71 | -5.70 |
| Switch rate vs real, run A (real 0.114) | +0.68 | +0.73 | +0.90 | +2.36 | +6.27 |
| Switch rate vs real, anneal25 | +0.75 | +0.91 | +1.47 | +3.22 | +6.81 |

All values x 10^-3 per site. At full generation the excesses over the real reads match the
sample-based table above (e.g. switch rate +6.3 here vs +6.1 for run A's samples); the small
differences come from generating only called sites here.

![Isolated accessible calls, annealed minus not, vs the share of each read filled by the model](annealing-isolated-calls-exposure/inpainting_isolated_accessible.png)

*Annealing lowers isolated accessible calls when the context is mostly real and raises them once the
model generates most of the read; the 25-epoch anneal crosses over earlier and ends higher than the
original's 300-epoch anneal.*

The masked recipe (100 epochs, 85% floor) behaves like run A throughout (isolated accessible excess
vs real +0.53 at 20% filled, +1.44 at full generation; run A +0.48, +1.41).

## Flow-matching sampler tests (read only)

Another agent session trained flow-matching versions of the 100-epoch Fiber-seq recipe and ran
sampler tests on the beta2 0.95 run (`sampler_tests_beta2.sh`, `compare_sampler_tests.py`, copied
here). Val regions, paired vs the default 32-step deterministic ODE:

| Sampler | Corr-of-corr (all reads) | Profile r | Accessible run mean (observed 2.96) | W1 accessible | W1 occupied | train - val corr-of-corr |
| --- | --- | --- | --- | --- | --- | --- |
| ODE 32 steps (default) | 0.4382 | 0.9341 | 3.09 | 0.335 | 2.41 | +0.0103 |
| ODE 128 steps | +0.0005 +/- 0.0005 | +0.0003 | 3.19 | +0.056 +/- 0.009 | +0.02 | +0.0102 |
| remask1 (stochastic bridge) | +0.0013 +/- 0.0005 | -0.0005 | 3.11 | +0.020 | +0.19 | +0.0089 |
| Masked recipe e100 (for reference) | -0.0027 | +0.0009 | 2.97 | -0.034 | +0.06 | +0.0024 |

Integrating more accurately moves samples toward the learned ODE's limit, and that limit has
even longer accessible runs (training regions too: 2.85 -> 2.94, observed 2.72). The coarse default
partly hides the overshoot. Here the smoothing argument is plausible (inferred): a flow trained to
predict the clean read is rewarded for a hedged prediction at unpredictable (noise) sites, and with
an imperfect model the errors lean toward the smooth answer, which the ODE turns into
under-dispersed reads. No sampler changes flow's train-minus-val gap.

## Interpretation (inferred)

The masked-diffusion loss scores each conditional given a real partial read. During generation,
the context is increasingly the model's own calls. The annealed models fit real contexts better
(lower loss, better calibration everywhere, the occupied fraction corrected), but they respond
worse to contexts made of their own calls, where they over-produce isolated accessible calls and,
in the long run, fragment accessible runs. Small departures of the generated context from real
reads are amplified by a model whose conditionals rely more on nearby calls. This would explain
likelihood and sample covariation moving apart under annealing without inconsistent conditionals
or a sampler defect. It also suggests why an LR floor helps: the high-LR model is less tuned to fine
local context. None of these mechanisms is tested directly here.

# Related Notes

- [Sampled covariation falls late in training while likelihood improves](../2026-12-02/covariation-decline-annealing.md): Establishes the annealing-driven decline, the 25-epoch branch protocol, run A, the recipes, and the ruled-out causes (consistency, sampling steps, missingness) that this note builds on.
- [Train-set positional baselines and noise-matched corr-of-corr](../2026-09-29/positional-covariation-baselines-and-noise-matched-corr-of-corr.md): The matched-score inflation that motivated the user's smoothing hypothesis.
- [Per-molecule m6A rate in GM12878 Fiber-seq](../2026-11-12/fiberseq-per-read-m6a-rate.md): Background on labelling noise, the source of noise-like isolated calls.

# Open Questions

- Is the annealed model sensitive to off-distribution context in general, or to its own style of
  errors? Test: give anneal25 run A's generated reads as context (and the reverse) and repeat the
  real-context calibration at 11 sites. About 10 minutes on owners.
- Which generated features trigger the excess: earlier isolated calls, missing run structure, or
  mean shifts? Condition the part 1 calibration on generated context classes.
- Does SMF show the same with its occupied runs (annealing shortens them there)?
- Would a training-side fix for exposure help, e.g. fine-tuning on partially self-generated
  contexts, or scheduled remasking during training? Speculative.
- Does the flow model's over-long runs come from hedged x-predictions at noise sites, as argued
  above? A check would be the flow denoiser's calibration at low noise near isolated real calls.

# Commands

```bash
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH PIXI_CACHE_DIR=$SCRATCH/pixi-cache CONDA_OVERRIDE_CUDA=12.0
PIXI="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
M=/scratch/users/diamant/smf_models/GM12878_fiberseq_figwig_alphagenome_unet_attn_muon_ema_k9_dilated; S=samples_val_subset1000

# local switching statistics of existing samples (CPU; ~10 min for 8 sets)
$PIXI python $SCRATCH/smfnet_figwig/noise_flips/flip_stats.py \
  "original e100=$M/${S}_epoch99/samples.h5" "original e400=$M/${S}_epoch399/samples.h5" \
  "run A e125 (held)=${M}_lrfloor085/${S}_epoch124/samples.h5" "anneal25 e25=${M}_branchA100_anneal25/${S}_epoch24/samples.h5" \
  "masked recipe e100=${M}_recipe_floor85_100ep/${S}_epoch99/samples.h5" \
  "flow ode32=${M}_recipe_floor85_100ep_flow_beta2_095/${S}_epoch99/samples.h5" \
  "flow ode128=${M}_recipe_floor85_100ep_flow_beta2_095/${S}_epoch99_steps128/samples.h5" \
  "flow remask1=${M}_recipe_floor85_100ep_flow_beta2_095/${S}_epoch99_remask1/samples.h5" \
  > $SCRATCH/smfnet_figwig/noise_flips/flip_stats_val.txt

# neighbour calibration and inpainting (owners H100; code 2429897 via PYTHONPATH in the sbatch)
cd $SCRATCH/smfnet_figwig/calibration
sbatch --array=0 --time=00:20:00 --export=ALL,REGIONS=32 -J nbcal_smoke calibration.sbatch   # 55096885
sbatch --array=0-4 calibration.sbatch                                                        # 55100538, ~5 min per task
$PIXI python summarize.py 2000 > summary_r2000.txt
$PIXI python paired.py > paired_r2000.txt

# figure
$PIXI python ~/repos/LM_research_notes/projects/smfnet/2026-12-07/annealing-isolated-calls-exposure/make_fig.py

# flow sampler tests (other session; interactive H100), then its comparison
bash $SCRATCH/smfnet_figwig/recipe/sampler_tests_beta2.sh > $SCRATCH/smfnet_figwig/recipe/sampler_tests_beta2.out 2>&1
$PIXI python $SCRATCH/smfnet_figwig/recipe/compare_sampler_tests.py
```

Copies of the scripts and text outputs are in the companion folder
[annealing-isolated-calls-exposure/](annealing-isolated-calls-exposure/). Deviation: the smoke test
was planned for the local H100, which another session's job was using (exclusive-process mode), so
it ran on owners.

# Sources

- Scripts: [flip_stats.py](annealing-isolated-calls-exposure/flip_stats.py),
  [neighbour_calibration.py](annealing-isolated-calls-exposure/neighbour_calibration.py),
  [calibration.sbatch](annealing-isolated-calls-exposure/calibration.sbatch),
  [summarize.py](annealing-isolated-calls-exposure/summarize.py),
  [paired.py](annealing-isolated-calls-exposure/paired.py),
  [make_fig.py](annealing-isolated-calls-exposure/make_fig.py),
  [compare_sampler_tests.py](annealing-isolated-calls-exposure/compare_sampler_tests.py) (other session).
- Outputs: [flip_stats_val.txt](annealing-isolated-calls-exposure/flip_stats_val.txt),
  [summary_r2000.txt](annealing-isolated-calls-exposure/summary_r2000.txt),
  [paired_r2000.txt](annealing-isolated-calls-exposure/paired_r2000.txt).
- Checkpoints: `/scratch/users/diamant/smf_models/GM12878_fiberseq_figwig_alphagenome_unet_attn_muon_ema_k9_dilated{,_lrfloor085,_branchA100_anneal25,_recipe_floor85_100ep,_recipe_floor85_100ep_flow_beta2_095}/periodic/`.
- SMFNet code: branch nd_unet_figwig of kundajelab/SMFNet-dev, commit 2429897 (`SMFNet.tau_leap_sample_step`, `CosineDiffusionSchedule.alpha_t`).
