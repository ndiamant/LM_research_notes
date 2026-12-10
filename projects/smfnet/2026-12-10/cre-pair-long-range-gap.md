---
title: "Sampled CRE-pair coupling of 16 kb SMFNet models: a pair-dense, sample-based metric with ceilings; flow and masked are tied at ~40% of a ~0.35 ceiling; the gap is not labelling efficiency, not haplotype, and not generalisation (training chromosomes score the same), so the models underfit pair coupling; arbitrary binned grids carry almost no reliable signal beyond 2 kb; hidden-span training runs submitted"
date: 2026-12-10
project: smfnet
agent: Claude Code
status: draft
sources:
  - 16 kb matched masked/flow pair, epoch 25 (code d79a770, nd_flow_matching; jobs 55080242 masked, 55080244 flow), /scratch/users/diamant/smf_models/GM12878_fiberseq_figwig_16kb_flank1024_alphagenome_unet_attn_muon_ema_k9_dilated_recipe85_25ep_b2095_{masked,flow}/periodic/epoch24.ckpt
  - Val CRE pair table $SCRATCH/smfnet_figwig/long_range/cre_pairs_val/cre_pairs.tsv (chr8, chr20; 3,515 pairs) and training-chromosome table long_range/cre_pairs_train1218/ (chr12, chr18; 3,677 pairs)
  - Samples and scores in $SCRATCH/smfnet_figwig/eval16_pairs/ (val), eval16_pairs_train/ (train), eval16_matched/ (1,000 standard val windows), eval16_pairs/{efficiency,haplotype}/
  - Hidden-span training code 92d8fee (nd_hidden_spans, dev remote); jobs 55407693 (weight 1) and 55407694 (weight 8)
  - User discussion, 2026-12-09/10 (enzyme-level inflation of corr-of-corr; binning for power; CRE pairs, not CTCF; haplotype; whether to optimise for long range)
tags: [smfnet, fiberseq, gm12878, 16kb, long-range, co-accessibility, cre-pairs, flow-matching, masked-diffusion, ceiling, split-half, labelling-efficiency, haplotype, underfitting, hidden-spans]
---

# Summary

The question was whether flow matching learns long-range co-variation better than masked diffusion,
and then where long-range CRE-pair prediction can improve. The models are the 16 kb matched pair:
identical except for the generative process, 25 epochs, GM12878 Fiber-seq, val chr8/chr20.

The main tool is a new **sample-based CRE-pair metric**. The 16 kb
[long-range evaluation suite](../2026-11-16/long-range-evaluation-suite.md) scored pairs by
likelihood. This note scores the reads the models generate instead:
- **Windows:** 1,000 pair-dense 16 kb windows that cover 3,494 of the 3,515 val active-cCRE pairs
  2–15 kb apart.
- **Sampled side:** 512 generated reads per window. For each pair, the partial r of the two elements'
  accessible share (±100 bp, so each element is one 200 bp bin), given the read's level.
- **Score:** the Spearman of that sampled partial r against the observed partial r over pairs.
- **Ceilings:** split-half, for noise-free data and for a perfect model scored from 512 reads.

Findings:
- **Flow and masked are tied on CRE pairs.**
  - Val: flow 0.142, masked 0.125; difference +0.017 [−0.028, +0.057].
  - Train chromosomes: flow 0.128, masked 0.103.
  - The noise-free ceiling is about 0.33 (val). The ceiling for a perfect model scored from 512
    sampled reads is 0.23.
  - Flow's real long-range advantage is the per-molecule level. The spread of read means is 0.84
    of observed for flow, 0.66 for masked.
- **The gap is real coupling.** Removing labelling efficiency from the sampled reads changes the
  Spearman by −0.002 to −0.003. Removing haplotype lowers the ceiling 0.369 → 0.351, and the
  haplotype part of each pair's r is not reproducible (split-half r −0.001).
- **The gap is not generalisation.** On training chromosomes the models reach the same share of
  the ceiling as on val. *Inference:* they underfit pair coupling. The training objective barely
  rewards a coupling of r ≈ 0.05 when an element's own neighbouring calls predict it far better.
- **Binning an arbitrary grid does not give power at long range.** With 100 bp bins and the read
  level removed, the ceiling beyond 2 kb is about 0.06, and both models are near 0.009. The
  0.5–2 kb band is where grid metrics are well measured and have room: models 0.19–0.21 against
  a 0.34 ceiling.
- **Follow-up runs are submitted.** Two flow runs hide whole CREs, plus matched random spans, in
  50% of training reads, with a separate loss term weighted 1 or 8.

![Sampled CRE-pair Spearman by subset, train vs val](cre-pair-long-range-gap/pair_spearman_train_val.png)

*Both models reach about the same share of the ceiling on training chromosomes as on val, far below
it in every subset except the noisy 10–15 kb band. Points: Spearman; bars: 95% bootstrap over pairs;
dark tick: ceiling for a perfect model scored from 512 reads; light tick: noise-free ceiling.*

# Key Points

- **Metric.**
  - The metric is cheap once samples exist. Score it with
    [`long16.py`](cre-pair-long-range-gap/scripts/long16.py) and compare models with
    [`pairs_compare.py`](cre-pair-long-range-gap/scripts/pairs_compare.py).
  - It needs pair-dense windows. In standard val windows only about 1 pair falls inside each
    region.
  - It needs a ceiling that includes the model's own sampling noise. At 512 reads a perfect
    model's per-pair noise SD is 0.044, about the true spread of pair coupling.
- **Flow vs masked.**
  - On specific pairs, flow and masked are not distinguishable. The 5–10 kb band leans to flow
    (+0.049 [−0.012, +0.107]).
  - The two models' sampled pair r agree with each other at Spearman 0.22. They learned largely
    the same pair structure.
- **Ruled out.**
  - Labelling-efficiency mismatch between the observed and sampled covariates.
  - Haplotype (allele-specific accessibility).
  - Generalisation: train scores are no higher than val.
- **Room to improve.** CRE pairs are at roughly 40% of the noise-free ceiling, about 18% of the
  explainable variance. The 0.5–2 kb grid band is at about 60% of its ceiling.
- **Not useful.** At ≤500 bp the models are at about 84% of the ceiling. Arbitrary grid bins beyond
  2 kb have no measurable signal.

# Details

## 1. Sample-based CRE-pair metric

**Observed side.** These are the pair tables of
[the long-range suite](../2026-11-16/long-range-evaluation-suite.md)
(`smf_net.evaluation.cre_pairs.build_pair_table`, `scripts/build_cre_pairs.py`):
- **Pairs:** active cCREs of `candidates.bed`, 2–15 kb apart, with at least 50 molecules spanning
  both.
- **Per molecule:** the accessible share ±100 bp at each element.
- **Partial r:** given the level (accessible share over the span ±4 kb, outside ±300 bp of both
  elements) and the molecule's labelling efficiency b_m.
- **Split halves:** each pair's molecules are split in two, and the halves' partial r give the
  ceiling (Spearman-Brown).

**Windows.** [`build_pair_windows.py`](cre-pair-long-range-gap/scripts/build_pair_windows.py)
builds them:
- **Candidates:** three per pair (starting 200 bp before the first element, ending 200 bp after
  the second, and centred on the pair), kept if the loader's coverage rule passes (≥32 molecules
  covering 75% of the window).
- **Selection:** a greedy cover chooses up to 1,000 windows. It uses only positions and molecule
  counts, never correlations.
- **Coverage:**

  | | Pairs covered | With ≥75 molecules |
  |---|---|---|
  | Val | 3,494 of 3,515 | 1,822 |
  | Train (chr12, chr18; 994 windows) | 3,677 of 3,677 | 1,964 |

**Sampled side.** `scripts/sample.py`, 512 reads per window (128 per chunk, 8 regions per batch).
[`long16.py`](cre-pair-long-range-gap/scripts/long16.py) scores each pair at the first window that
holds both elements: the partial r across sampled reads of the elements' accessible share
(±100 bp), given the level (accessible share of the window outside ±300 bp of both). Summary:
Spearman with the observed partial r over pairs.

**Ceilings** ([`pairs_compare.py`](cre-pair-long-range-gap/scripts/pairs_compare.py)):
- **Noise-free:** sqrt of the Spearman-Brown corrected Spearman between the halves.
- **Perfect model at N reads:** additionally shrinks the reliable variance by the model's
  per-pair sampling noise, 1/(N − 3).

**Comparison:** a paired bootstrap over pairs (1,000 resamples) for model differences.

Val results ([results/pairs_compare_val.txt](cre-pair-long-range-gap/results/pairs_compare_val.txt)):

| Pairs | n | Ceiling (512 reads) | Masked | Flow | Flow − masked [95%] |
|---|---|---|---|---|---|
| All | 3,494 | 0.326 (0.231) | 0.125 | 0.142 | +0.017 [−0.028, +0.057] |
| ≥75 molecules | 1,822 | 0.365 (0.261) | 0.129 | 0.152 | +0.023 [−0.033, +0.076] |
| 2–5 kb | 1,557 | 0.343 (0.239) | 0.111 | 0.110 | −0.001 [−0.064, +0.056] |
| 5–10 kb | 1,661 | 0.274 (0.181) | 0.127 | 0.176 | +0.049 [−0.012, +0.107] |
| 10–15 kb | 276 | 0.476 (0.410) | 0.161 | 0.089 | −0.072 [−0.226, +0.065] |
| CTCF–other | 517 | 0.418 (0.330) | 0.213 | 0.201 | −0.012 [−0.102, +0.079] |
| CTCF–CTCF | 22 | 0 | — | — | uninformative |

**Sampling noise and spread.**
- **Model side:** the sampled r has SD 0.055 (masked) and 0.059 (flow). Of that, 0.044 is sampling
  noise, so the pair-specific spread is about 75–85% of the observed one. *This is an estimate:
  it subtracts the noise variance.*
- **Coupling strength:** the mean sampled partial r is 0.023 for both models, against 0.030
  observed.

**Resolving power.** 2,048 reads per window would raise the achievable Spearman from 0.23 to about
0.29, enough to resolve differences of about 0.03 (estimated from the same formula).

## 2. Per-site and binned corr-of-corr (1,000 standard val windows)

**Level-partial corr-of-corr.** This asks whether corr-of-corr is inflated by the molecule-wide
enzyme level. [`partial_cov.py`](cre-pair-long-range-gap/scripts/partial_cov.py) computes per-site
corr-of-corr two ways: raw (as `metrics.py`'s all-reads score), and as a partial correlation given
the read's level. A "_dt" variant also removes each sample's mean pair r per separation.

Removing the level does not reduce the scores; the generic nucleosome pattern inflates them. Flow's
local lead survives both corrections. Selected rows, from
[results/partial_cov_full.txt](cre-pair-long-range-gap/results/partial_cov_full.txt), with the split-half
ceiling in brackets:

| Metric | Ceiling | Masked | Flow − masked |
|---|---|---|---|
| raw ≤500 bp | (0.70) | 0.549 | +0.017 |
| partial, trend removed, ≤500 bp | (0.43) | 0.304 | +0.017 |
| partial, trend removed, 0.5–2 kb | (0.18) | 0.056 | +0.015 |
| partial >2 kb | (0.03) | 0.002 | −0.000 |

The analytic ceilings, from the (1 − r²)²/(n − 1) noise, are far above the split-half ones beyond
2 kb (0.44 vs 0.03). Measured noise is 25–30% above the analytic value and unreliable past 2 kb, so
the split-half ceilings are the ones to trust.

**Binned grid.** [`binned_cov.py`](cre-pair-long-range-gap/scripts/binned_cov.py) uses 50 or 100 bp
bins, each read's accessible share per bin, and the same raw/partial/_dt variants by band. Ceilings
are split-half (`ceil sh`) and measured noise (`ceil m`). 100 bp bins, from
[results/binned_cov.txt](cre-pair-long-range-gap/results/binned_cov.txt):

| Metric (100 bp) | Ceiling (sh / m) | Masked | Flow | Flow / ceiling |
|---|---|---|---|---|
| partial, trend removed, ≤500 bp | 0.61 / 0.62 | 0.505 | 0.512 | 84% |
| partial, trend removed, 0.5–2 kb | 0.33 / 0.34 | 0.189 | 0.209 | 63% |
| partial >2 kb | 0.06 / 0.05 | 0.009 | 0.008 | — |
| raw >2 kb | 0.16 / 0.10 | 0.034 | 0.052 | — |

Binning raises power at short range but not beyond 2 kb: most arbitrary bins there are not
regulatory, and their coupling given the level is noise. Placing the bins on CREs (section 1) and
pooling the observed molecules across the chromosome gives a ceiling of 0.33 instead of about 0.06.

Mean raw pair r beyond 2 kb is 0.078 for masked, 0.118 for flow, and 0.161 observed. With the level
removed, all three are about −0.01. Flow's raw long-range lead is the molecule level: the read-mean
SD ratio is 0.844 for flow and 0.656 for masked (+0.185 ± 0.002).

## 3. Is the gap labelling efficiency?

The observed partial r removes b_m, a per-molecule logistic offset fitted on background sites
outside ±500 bp of IDR ATAC peaks and active cCREs
(`data_preparation/fiberseq/molecule_efficiency.py`). The sampled r removed only the level.
[`pairs_efficiency.py`](cre-pair-long-range-gap/scripts/pairs_efficiency.py) fits b_m the same way on
each sampled read's background sites in the 16 kb window. Site intercepts come either from the full
observed pileup or from the model's own 512 reads; the two give identical b (r = 1.00, up to a
constant).

Checks and results:
- **Alignment:** the observed reads' per-site m6A fraction correlates 0.97 with the full pileup.
- **Efficiency tracks level:** b correlates 0.93–0.96 with the read level.
- **Spread of efficiency:** the SD of b across reads is 0.38 for masked, 0.58 for flow and 0.68
  observed (in-window fit for all). This mirrors the read-mean spread.
- **Effect on the metric** ([results/efficiency_summary.txt](cre-pair-long-range-gap/results/efficiency_summary.txt)):

  | Sampled covariates | Masked | Flow |
  |---|---|---|
  | level | 0.125 | 0.142 |
  | level + b | 0.123 | 0.139 |

## 4. Is the gap haplotype?

89% of molecules on chr8 and chr20 carry an HP tag, and heterozygous variants (GIAB HG001 v4.2.1)
fall about every 1.25 kb on chr20. [`pairs_haplotype.py`](cre-pair-long-range-gap/scripts/pairs_haplotype.py)
recomputes each pair on its tagged molecules with three covariate sets:
- **base:** level + efficiency;
- **hap:** base plus a haplotype indicator;
- **within:** separate fits per haplotype.

The recomputation reproduces the table's partial r exactly (max difference 3 × 10⁻¹⁶). Results on
3,151 pairs with at least 10 molecules per haplotype, from
[results/haplotype_summary.txt](cre-pair-long-range-gap/results/haplotype_summary.txt):

| Observed partial r | Reliability | Spearman ceiling | Masked | Flow |
|---|---|---|---|---|
| base | 0.132 | 0.369 | 0.119 | 0.144 |
| hap | 0.125 | 0.351 | 0.116 | 0.140 |
| within | 0.111 | 0.313 | 0.112 | 0.136 |

Why haplotype doesn't account for the gap:
- The haplotype component (base − hap) has SD 0.017, and its split halves correlate at −0.001,
  so it is noise.
- Base and hap correlate at 0.992.
- 5.7% of 2,986 elements show allelic imbalance at p < 0.05, against 5% by chance (median
  |hap1 − hap2| = 0.02), and 23 pairs have both elements nominally allelic.
- Model scores don't rise against the haplotype-removed target.
- The drop in the "within" ceiling reflects five covariates fitted on half the molecules.

**Caveat:** at about 35 molecules per haplotype, only large allelic differences can be detected per
element. The pair-level component is the direct test, and it is not reproducible.

## 5. Is the gap generalisation? (training chromosomes)

chr12 and chr18 (213 Mb, against 209 Mb for chr8 plus chr20) are in the models' `train_chrm`.
- The pair table has 3,677 pairs, with split-half reliability 0.104 and Spearman ceiling 0.282.
- 93% of the pairs lie inside at least one actual training region
  ([`pair_exposure.py`](cre-pair-long-range-gap/scripts/pair_exposure.py) on `kept_windows.bed`). By
  distance: 100% at 2–5 kb, 92% at 5–10 kb, 50% at 10–12 kb.
- Pipeline: [`run_train_pairs_local.sh`](cre-pair-long-range-gap/scripts/run_train_pairs_local.sh).
  The sampler is pointed at chr12/chr18 by relabelling them as its val split, which doesn't affect
  the models.

Results ([results/pairs_compare_train.txt](cre-pair-long-range-gap/results/pairs_compare_train.txt)):

| | Pairs | Ceiling (512 reads) | Masked | Flow | Masked / 512 ceiling | Flow / 512 ceiling |
|---|---|---|---|---|---|---|
| Train | 3,677 | 0.282 (0.184) | 0.103 | 0.128 | 56% | 70% |
| Val | 3,494 | 0.326 (0.231) | 0.125 | 0.142 | 54% | 61% |

- **Agreement:** the two models agree with each other at 0.21 (train) and 0.22 (val).
- **Other long-range metrics match val:** read-mean SD ratio 0.66 / 0.85, matching centred decay
  curves, and low raw long-range co-accessibility.
- **Unusable subsets:** 10–15 kb on train has 241 pairs and a ceiling of 0 (val: 0.48 on 276
  pairs). The ≥100-molecule and CTCF–CTCF subsets swing similarly.

*Inference (not tested):* the models underfit pair coupling even on the molecules they trained on.
The training loss gives almost nothing for capturing distal coupling of r ≈ 0.05:
- under independent per-site noise, an element's own visible calls predict it far better than a
  CRE kilobases away;
- the case "element hidden, partner visible" barely occurs in training.

The earlier 2 kb runs also showed small train−val gaps (0.007–0.01) and no gain from more passes
over each region.

## 6. Follow-up: hidden-span training (submitted)

The change is in code `92d8fee`, branch `nd_hidden_spans` (dev remote). The new `SMFNetConfig`
fields default to off: `hidden_span_read_fraction`, `hidden_span_cre_count`,
`hidden_span_random_count`, `hidden_span_length`, `hidden_span_loss_weight`. It is implemented for
flow matching only.

What it does during training:
- In the chosen reads, one CRE and one random 200 bp span are given to the network as no-calls.
  CREs come from `data.cfg.cre_bed`, here the active cCRE centres ±100 bp in
  `$SCRATCH/fiberseq/GM12878/active_ccre_pm100.bed`, 84,241 elements.
- The random spans stop a hidden span from signalling "CRE".
- The hidden calls are scored in a separate term, `train/loss_hidden`, normalised by all calls, so
  weight 1 counts a hidden call like any other.
- `train/xent_hidden_cre` and `train/xent_hidden_random` are logged separately.
- Validation and sampling are unchanged, so `val/loss` is comparable with the e25 run.

Runs ([`train16_hidden.sh`](cre-pair-long-range-gap/scripts/train16_hidden.sh)): the e25 flow
recipe, hidden spans in 50% of reads, weight 1 (job 55407693) and weight 8 (job 55407694). In the
30-step smoke test:
- the hidden term was 1.7% of the loss at weight 1, about 12% at weight 8;
- per-call loss on hidden CRE spans was 0.47, against 0.34 on random spans.

Planned evaluation:
- the block-masking pair score (`score_pairs`, `masking="block"`), which needs no sampling;
- the sampled CRE-pair Spearman of section 1 on the train and val pair-dense windows, at 2,048
  reads.

# Related Notes

- [Long-range evaluation suite for 16 kb models](../2026-11-16/long-range-evaluation-suite.md):
  defines the observed pair tables, split-half ceilings and likelihood-based pair score reused here.
  It also found that block masking was out of distribution for the 16 kb additive model, which
  motivates training with hidden spans.
- [16 kb pilot labelling efficiency](../2026-11-12/fiberseq-16kb-pilot-labelling-efficiency.md): the
  earlier finding that long-range structure is mostly a per-molecule factor, and the first
  haplotype check on CTCF–CTCF pairs (within-haplotype r +0.091 vs +0.093 overall), which section 4
  extends to pair-level variation.
- [Annealed models' isolated accessible calls](../2026-12-07/annealing-isolated-calls-exposure.md)
  and [covariation decline under annealing](../2026-12-02/covariation-decline-annealing.md): the
  2 kb recipe (85% LR floor, β2 0.95) that the 16 kb matched pair uses, and the flow-matching
  background.

# Open Questions

- Does hidden-span training raise the sampled CRE-pair Spearman, or the block-masking pair score,
  on train and val? Is weight 8 needed, or is the natural share enough?
- How much of the remaining ceiling (about 0.35) is predictable from sequence at all? Haplotype is
  ruled out; trans state and 3D contacts are not separable with these data.
- Would 2,048 sampled reads resolve the 5–10 kb flow lead (+0.049) now within noise?
- Does the masked model gain more from hidden spans than flow? That would need a masked
  implementation with a fixed weight instead of the 1/mask-rate ELBO weight.

# Sources

Code:
- Model training: SMFNet `d79a770` (nd_flow_matching) and `92d8fee` (nd_hidden_spans), dev remote.
- Pair tables: `src/smf_net/evaluation/cre_pairs.py` and `scripts/build_cre_pairs.py`.
- Analysis scripts are copied into
  [cre-pair-long-range-gap/scripts/](cre-pair-long-range-gap/scripts/); the originals are in
  `$SCRATCH/smfnet_figwig/recipe/`.

Commands (on a compute node). The environment setup:

```bash
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH PIXI_CACHE_DIR=$SCRATCH/pixi-cache CONDA_OVERRIDE_CUDA=12.0
export PYTHONPATH=$HOME/repos/SMFNet_flowmatching_runs3/src   # d79a770
P="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
R=$SCRATCH/smfnet_figwig; F=$SCRATCH/fiberseq/GM12878
```

Val pair-dense windows, samples and metric (`run_pair_windows_local.sh` samples and scores both
models):

```bash
$P python $R/recipe/build_pair_windows.py $R/long_range/cre_pairs_val/cre_pairs.tsv $R/eval16_pairs 1000
bash $R/recipe/run_pair_windows_local.sh
$P python $R/recipe/pairs_compare.py $R/eval16_pairs/long16_pairs_pairs_masked_e25.tsv \
    $R/eval16_pairs/long16_pairs_pairs_flow_e25.tsv 512
```

Training chromosomes, end to end:

```bash
bash $R/recipe/run_train_pairs_local.sh
```

Efficiency and haplotype checks:

```bash
bash $R/recipe/run_pairs_efficiency.sh
bash $R/recipe/run_pairs_haplotype.sh
$P python $R/recipe/summarize_haplotype.py $R/eval16_pairs/haplotype/pairs_haplotype.tsv \
    masked=$R/eval16_pairs/long16_pairs_pairs_masked_e25.tsv flow=$R/eval16_pairs/long16_pairs_pairs_flow_e25.tsv
```

Grid and per-site corr-of-corr on the standard val samples:

```bash
$P python $R/recipe/binned_cov.py $R/eval16_matched/binned_cov_100.tsv 100 \
    masked_e25=$R/eval16_matched/samples_masked_e25/samples.h5 flow_e25=$R/eval16_matched/samples_flow_e25/samples.h5
$P python $R/recipe/partial_cov.py $R/eval16_matched/partial_cov_full.tsv \
    masked_e25=$R/eval16_matched/samples_masked_e25/samples.h5 flow_e25=$R/eval16_matched/samples_flow_e25/samples.h5
```

Figure, and the hidden-span runs:

```bash
$P python cre-pair-long-range-gap/scripts/make_fig.py out.png   # quantized to 256 colours with Pillow
for L in 1 8; do sbatch -J hidden_w$L $R/recipe/train16_hidden.sbatch $L; done
```

The figure is [pair_spearman_train_val.png](cre-pair-long-range-gap/pair_spearman_train_val.png),
made by [`make_fig.py`](cre-pair-long-range-gap/scripts/make_fig.py).
