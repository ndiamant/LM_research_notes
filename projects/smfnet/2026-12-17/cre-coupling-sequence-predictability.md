---
title: "Is CRE-pair coupling predictable from sequence? A supervised pair predictor trained on 18 training chromosomes reaches val Spearman 0.13 from distance + frozen AlphaGenome element embeddings alone (0.19 with observed element accessibility; ceiling 0.33; generative flow e25 0.17), overlaps the generative model's signal, and shows the generative model under-couples the predicted-strong decile (75% of observed). Context: a partner-only fine-tune (target CRE predicted from one distant partner) shrank all sampled coupling uniformly by ~31% with no pair-specific component"
date: 2026-12-17
project: smfnet
agent: Claude Code
status: draft
sources:
  - Pair tables for the 18 training chromosomes, $SCRATCH/smfnet_figwig/long_range/cre_pairs_trainall_g{1..4}/ and cre_pairs_train1218/ (37,351 pairs); val table long_range/cre_pairs_val/ (chr8, chr20; 3,515 pairs)
  - Element embeddings $SCRATCH/smfnet_figwig/seqpair/emb.npz (37,448 elements; 295 MB, not copied), from the flow e25 checkpoint's frozen AlphaGenome trunk
  - Generative pair signal: flow e25 pair-dense val samples, seed 0 ($SCRATCH/smfnet_figwig/eval16_pairs/) and seeds 1-3 ($SCRATCH/smfnet_figwig/kcgm/seeds/)
  - Partner-only fine-tune code b2bff4a (branch nd_partner_only, dev remote); checkpoints /scratch/users/diamant/smf_models/GM12878_fiberseq_figwig_16kb_flank1024_alphagenome_unet_attn_muon_ema_k9_dilated_recipe85_25ep_b2095_flow_ft_{partner,control}/periodic/epoch3.ckpt; control job 55526538; evaluation jobs 55535098 (sampling), 55535109 (scoring)
  - User discussion 2026-12-11 and 2026-12-17 (partner-only idea; whether its effect on pairing shows value; option 1, testing learnability from sequence)
tags: [smfnet, fiberseq, gm12878, 16kb, cre-pairs, co-accessibility, alphagenome, supervised, learnability, calibration, flow-matching, fine-tuning, partner-only, negative-result]
---

# Summary

**Question.** The [CRE-pair note](../2026-12-10/cre-pair-long-range-gap.md) and the
[kCGM fine-tuning note](../2026-12-14/kcgm-finetuning-cre-coupling.md) found no training change
that improves the 16 kb models' CRE-pair coupling. The kCGM note also found the flow e25 model
calibrated overall, except for the strongest pairs. Its open question was whether the strong pairs
are learnable from sequence at all. This note answers that question directly, with a supervised
pair predictor and no sampling.

**Motivating result: the partner-only fine-tune (section 1).** Flow e25 was fine-tuned to predict a
CRE from one partner ≥ 2 kb away, with the rest of the read hidden. Against a matched standard
fine-tune it lowered the sampled CRE-pair Spearman by 0.030 on val and 0.036 on train. The change
was a uniform shrinkage of every pair's sampled coupling, to 0.69 × the control's, with no
pair-specific component left over. The objective did not carry useful pair information. It taught
the network to lean less on its own read.

**Main result (section 2).** Ridge and gradient-boosting predictors were trained on 37,351
training-chromosome pairs, with the observed partial r as the target. They were scored on the
3,515 val pairs, against a noise-free ceiling of 0.327:

| Predictor | Val Spearman [95%] |
|---|---|
| Distance + frozen AlphaGenome element embeddings (sequence only) | 0.129 [0.098, 0.162] |
| + ENCODE cCRE classes and CTCF labels | 0.143 [0.111, 0.173] |
| + observed element accessibility (not sequence) | 0.192 [0.157, 0.222] |
| Generative flow e25, mean of 4 sampling seeds | 0.173 [0.138, 0.206] |

- **Coupling is partly predictable from sequence alone,** at about 40% of the ceiling.
- **The predictor's signal overlaps the generative model's.** It adds a little beyond the model:
  rank partial correlation 0.09–0.14 given the model's ranks. A rank average with the model reaches
  0.175 (sequence only) and 0.204 (with accessibility).
- **The generative model is compressed along the predictor's axis.** In the predicted-strong
  decile it reaches 75% of the observed coupling (0.068 vs 0.090; gap +0.023 [+0.009, +0.037]). It
  over-couples the predicted-weak deciles. The deciles come from a predictor trained on other
  chromosomes, so there is no selection on observed coupling, and the held-out half of the
  molecules agrees.
- **SMFNet's own trained DNA projection retains less of this than the full AlphaGenome trunk**
  (0.11–0.12 vs 0.14 with classes).

*Inference:* some learnable, pair-specific coupling is under-expressed by the generative model. A
sequence-based predictor could supply denoised, transferable fine-tuning targets in place of the
noisy per-window observed r that made the kCGM runs fail to transfer. The available gain is modest.

# Key Points

- **Partner-only training is not a route to coupling.** At weight 1 it cost 1.9% val loss, and the
  partner told the network only about 0.005 nats per target call. Its only effect on pairing was
  global decoupling.
- **Learnability:** distance + AlphaGenome embeddings predict held-out coupling at Spearman 0.13.
  Element accessibility raises this to 0.19, and the generative model reaches 0.17.
- **Calibration along the predictor:**

  | Sequence-only predicted decile | 1 | 5 | 8 | 9 | 10 |
  |---|---|---|---|---|---|
  | Observed partial r | −0.002 | 0.024 | 0.026 | 0.042 | 0.090 |
  | Observed, half 2 of molecules | 0.003 | 0.029 | 0.023 | 0.041 | 0.085 |
  | Generative model (4 seeds) | 0.013 | 0.016 | 0.023 | 0.034 | 0.068 |

- **Size of the opportunity.** Over all val pairs the model is at about 83% of observed (kCGM
  note), and in the top decile at 69–79%. The predictor's top decile averages r ≈ 0.09–0.12. That
  enriches for stronger pairs but is not the extreme tail (r ≈ 0.2). *Estimate:* closing the
  top-decile gap would add a few points of Spearman, not the whole gap to the ceiling.
- **Candidate next step (not run):** weighted flow-matching fine-tuning (kCGM estimator) toward
  predicted rather than observed pair coupling. Use many windows selected only by CRE and molecule
  counts, and evaluate on val with several shared seeds.

# Details

## 1. Partner-only fine-tune (2026-12-11)

**Idea (user's):** with hidden spans ([CRE-pair note, section 6](../2026-12-10/cre-pair-long-range-gap.md)),
the target's neighbouring calls still predict it far better than any distal partner. So train the
model to predict a CRE from only a partner CRE, with everything else masked.

**Code** `b2bff4a` (`nd_partner_only`, from `nd_hidden_spans`; dev remote). It adds five
`SMFNetConfig` fields that default to off: `partner_only_read_fraction`,
`partner_only_control_fraction`, `partner_only_min_distance`, `partner_only_min_calls` and
`partner_only_loss_weight`.
- **Pair choice:** in a chosen training read, two active cCREs (runs of the batch's `cre` mask) with
  centres ≥ 2 kb apart and ≥ 5 calls each.
- **Input:** the read shows only the partner's calls, at t = 1 (the least noisy flow state); every
  other call is a no-call.
- **Loss:** the target's calls are scored in `train/loss_pair`, a mean over target calls with
  weight 1. A quarter of the chosen reads hide the partner too, so
  `xent_pair_none − xent_pair_partner` measures what the partner tells.
- Validation and sampling are unchanged. Two unit tests were added; the full suite passes (397).

**Runs** ([`finetune16_partner.sh`](cre-coupling-sequence-predictability/scripts/finetune16_partner.sh)):
- **Start:** flow e25 weights (`init_weights`, fresh optimizer).
- **Batch:** micro-batch 16 × 32 reads with 2-step gradient accumulation, the recipe's effective
  batch of 32.
- **Length:** 4 epochs of 3,000 micro-batches each, about 1.6 epochs of data. Muon lr 0.0085 (e25's
  final lr) with 0.25-epoch warmup.
- **Validation:** on the first 150 val batches.
- **Partner run:** 25% of reads were candidates; 8.3% qualified. Interactive L40S.
- **Control:** the standard objective only (job 55526538, `finetune16_partner.sbatch`).

**Training curves** ([results/ft_curves.txt](cre-coupling-sequence-predictability/results/ft_curves.txt)):

| Epoch | Control val/loss | Partner val/loss | Target loss, partner visible | Target loss, partner hidden | Gap |
|---|---|---|---|---|---|
| 1 | 0.14337 | 0.14563 | 0.3919 | 0.3972 | 0.0053 |
| 4 | 0.14335 | 0.14609 | 0.3863 | 0.3916 | 0.0053 |

- **The partner barely informs the target.** It lowers the target loss by about 0.005 nats per call
  (1.4%), and the gap did not grow with training.
- **Val loss rose 1.9%, at CREs and background alike.** *Likely cause:* the per-target-call mean
  made each target call count roughly 1,000× an ordinary call. Target calls are about 0.1% of all
  calls, and the pair term's loss (0.39) was about three times the main term's (0.135).

**Sampled CRE-pair metric** on the pair-dense windows
([results/ft_pairs_summary.txt](cre-coupling-sequence-predictability/results/ft_pairs_summary.txt)):
512 reads, shared sampling seed, so the two fine-tunes' sampled pair r agree at Spearman 0.78.

| Split | flow e25 | Control | Partner | Partner − control [95%] |
|---|---|---|---|---|
| Val (3,494 pairs) | 0.142 | 0.141 | 0.111 | −0.030 [−0.050, −0.009] |
| Train chr12/chr18 (3,677 pairs) | 0.128 | 0.085 | 0.049 | −0.036 [−0.058, −0.016] |

- **Correction to the CRE-pair note's section 6.** The control matches flow e25 on val but scores
  0.085 on train, like both hidden-span runs (0.087, 0.082). Their "about 0.04 worse on train" is
  therefore most likely flow e25's own train score (0.128) being high by sampling chance. Single
  512-read runs of independently sampled models vary by about ±0.04. It is not a hidden-span
  effect.

**The change is uniform shrinkage** ([`ft_pair_delta.py`](cre-coupling-sequence-predictability/scripts/ft_pair_delta.py),
[results/ft_pair_delta.txt](cre-coupling-sequence-predictability/results/ft_pair_delta.txt)):

| | Val | Train |
|---|---|---|
| Fit partner = a + b × control (per pair) | 0.000 + 0.694 × control | 0.0005 + 0.666 × control |
| Spearman(residual, observed partial r) [95%] | −0.009 [−0.040, +0.024] | −0.046 [−0.076, −0.015] |
| Mean sampled raw r, control → partner (observed) | 0.190 → 0.137 (0.251) | 0.193 → 0.139 (0.251) |
| Read-mean SD ratio, control → partner | 0.851 → 0.779 | 0.861 → 0.783 |
| Strong pairs (half-1 p < 0.001, r > 0): observed half 2 / control / partner | 0.218 / 0.119 / 0.102 (n 13) | 0.102 / 0.090 / 0.052 (n 12) |

- Every pair class and distance band shrinks alike: slope 0.61–0.71, intercept 0.
- The residual SD (0.031) is about the expected noise of the difference (≈ 0.028).

*Inference:* the cheapest way to lower the heavily weighted pair loss was to predict the target from
the DNA and the other reads. That weakened all within-read dependence, which acted as a
regulariser toward independence. Together with the [kCGM note](../2026-12-14/kcgm-finetuning-cre-coupling.md),
this suggested that reweighting objectives on the same molecules can't add pair information. So
the next question was whether that information is learnable from sequence.

## 2. Supervised pair predictor

**Training pairs.** Pair tables for the other 16 training chromosomes were built
([`build_pairs_trainall.sh`](cre-coupling-sequence-predictability/scripts/build_pairs_trainall.sh),
four parallel groups, about 2 minutes). They use the same builder and settings as
`cre_pairs_train1218`:
- active candidates 2–15 kb apart, ≥ 50 spanning molecules;
- partial r given level + efficiency, with split halves.

With chr12/chr18 that makes 37,351 pairs on chr2, 4, 5, 7, 9–19, 21, 22 and X. Test (chr1, 3, 6) and
val (chr8, 20) chromosomes are excluded, and the script asserts it. Val: the 3,515-pair chr8/chr20
table.

**Element embeddings** ([`embed.py`](cre-coupling-sequence-predictability/scripts/embed.py); 37,448
elements in a few minutes on an H100). Each element gets an 18,432 bp window centred on it,
passed through the flow e25 checkpoint's frozen AlphaGenome trunk. The pooled features are:
- `ag1`: the 1 bp map (768 channels), mean over ±100 bp;
- `ag16`: the 16 bp map (1,280 channels), mean over ±100 bp;
- `ag64`: the 64 bp map (1,536 channels), mean over ±1 kb;
- `smf`: SMFNet's trained DNA projection at 1 bp (512 channels), mean over ±100 bp.

**Predictor** ([`fit.py`](cre-coupling-sequence-predictability/scripts/fit.py)):
- **Element features:** `ag1 + ag16 + ag64` standardised and reduced by PCA to 64 components, fitted
  on training elements only. `smf` is reduced to 32.
- **Pair features:** symmetric, e_p + e_q, e_p ⊙ e_q and |e_p − e_q|.
- **basic:** log distance and its square, pair kind (CTCF–other, CTCF–CTCF), and the ENCODE cCRE
  classes of both elements (sum and product of one-hots). The classes come from `candidates.bed`.
- **marginal:** the two elements' observed accessible shares (sorted), their product, and log
  molecule count.
- **Target and weights:** Fisher z of the observed partial r, weighted by n_molecules − 5. Pairs
  with ≤ 10 molecules are dropped.
- **Models:** ridge (α = n/10) and histogram gradient boosting (300 iterations, lr 0.05, 15 leaves,
  ≥ 200 samples per leaf).
- **Scoring:**
  - Spearman with the val observed partial r, with a 1,000-resample bootstrap.
  - Rank partial correlation given the generative model's 4-seed mean sampled partial r.
  - Decile tables of observed (full and half 2) and generative coupling.

Results ([results/fit_results.txt](cre-coupling-sequence-predictability/results/fit_results.txt)):

| Features | Model | Val Spearman [95%] | Partial given generative | Top-decile observed r |
|---|---|---|---|---|
| basic | ridge | 0.083 [0.048, 0.115] | +0.052 | 0.078 |
| basic + smf | gbm | 0.123 [0.089, 0.157] | +0.095 | 0.076 |
| dist + ag (sequence only) | ridge | 0.129 [0.098, 0.162] | +0.092 | 0.090 |
| basic + ag | ridge | 0.143 [0.111, 0.173] | +0.104 | 0.086 |
| basic + marginal | ridge | 0.172 [0.139, 0.202] | +0.124 | 0.108 |
| basic + marginal + ag | gbm | 0.192 [0.157, 0.222] | +0.143 | 0.122 |

Ridge and boosting agree within 0.01 throughout, so the signal is mostly linear in these features.

**Combined with the generative model, and the top-decile gap.** The combination is a rank average.
The gap is observed − generative in the predictor's top decile, with a bootstrap over pairs.

| Predictor | Combined Spearman | Top decile: observed / generative | Gap [95%] | Ratio |
|---|---|---|---|---|
| dist + ag, ridge | 0.175 [0.142, 0.206] | 0.091 / 0.068 | +0.023 [+0.009, +0.037] | 0.75 |
| basic + ag, ridge | 0.184 [0.151, 0.216] | 0.087 / 0.069 | +0.018 [+0.002, +0.033] | 0.79 |
| basic + marginal + ag, gbm | 0.204 [0.171, 0.235] | 0.124 / 0.085 | +0.038 [+0.023, +0.052] | 0.69 |

**Caveats.**
- **Accessibility features are not sequence.** They are estimated from the same molecules as the
  target coupling. A mechanical link between accessibility and partial-r estimates has not been
  ruled out. The sequence-only row is the clean result.
- **ENCODE cCRE classes and CTCF labels come from epigenomic assays,** not sequence.
- **Equal-weight rank averaging is a crude combination.** The partial correlations (0.09–0.14)
  suggest a fitted combination would do better. That has not been tested, and it would need
  cross-validation on val.
- **The generative model's 4-seed mean is still noisy** (noise SD about 0.024 per pair). Noise
  doesn't bias the decile means, but it widens the intervals.
- **Calibration depends on the binning variable.** Binned by its own r, the model was calibrated
  ([kCGM note, section 7](../2026-12-14/kcgm-finetuning-cre-coupling.md)). Binned by an
  independent predictor, it is compressed. The two are consistent: the model ranks some of the
  structure but under-expresses its magnitude.

# Related Notes

- [Sampled CRE-pair coupling of 16 kb models](../2026-12-10/cre-pair-long-range-gap.md): the
  pair-dense benchmark, pair tables and ceilings used here, and the hidden-span and capacity results
  that preceded the partner-only fine-tune. Section 1 corrects its section 6 caveat about the train
  split.
- [Fine-tuning the 16 kb flow model for CRE-pair coupling](../2026-12-14/kcgm-finetuning-cre-coupling.md):
  the calibration result, the strong-tail deficit and the open question this note answers. Its
  weighted-FM estimator is the candidate for predictor-guided fine-tuning, and its 4 sampling seeds
  give the generative baseline.
- [SDE sampler for the 16 kb flow model](../2026-12-10/sde-sampler-16kb-flow.md): the stochastic
  sampler for RL-style fine-tuning toward predicted coupling.
- [External validation with scATAC](../2026-11-18/long-range-external-validation-scatac.md): an
  independent co-accessibility target that could train or validate a pair predictor.

# Open Questions

- **Does fine-tuning toward predicted coupling transfer?** Weighted FM toward the predictor's pair
  targets on many count-selected windows, scored on val with several shared seeds. Expect a few
  points of Spearman at most.
- **How much does a fitted combination add?** Generative signal + predictor, with stacking
  cross-validated across val chromosomes.
- **Can a better pair model raise the sequence-only 0.13?** For example, a pair-level window that
  covers both elements, unfrozen DNA features, or scATAC co-accessibility as an auxiliary target.
- **What do the predicted-strong pairs share?** Element classes, distance, CTCF and motif content.
  Is the accessibility effect biological or a property of the estimator?
- **Why does SMFNet's DNA projection keep less pair-relevant information than the AlphaGenome
  trunk?** Would routing more trunk features into the read-side body help?

# Sources

**Environment** (interactive H100 job 56072917 for section 2; L40S job 55412544 for the partner
fine-tune):

```bash
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH PIXI_CACHE_DIR=$SCRATCH/pixi-cache CONDA_OVERRIDE_CUDA=12.0
P="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
R=$SCRATCH/smfnet_figwig; LR=$R/long_range
```

**Section 2.** `embed.py` imports `smf_net` from the kCGM worktree (`nd_kcgm`):

```bash
bash $R/recipe/build_pairs_trainall.sh          # pair tables g1-g4 (PYTHONPATH SMFNet_flowmatching_runs3, d79a770)
cd $R/seqpair
PYTHONPATH=$HOME/repos/SMFNet_kcgm/src $P python embed.py emb.npz $LR/cre_pairs_val/cre_pairs.tsv \
    $LR/cre_pairs_train1218/cre_pairs.tsv $LR/cre_pairs_trainall_g*/cre_pairs.tsv
$P python fit.py emb.npz $LR/cre_pairs_val/cre_pairs.tsv $LR/cre_pairs_train1218/cre_pairs.tsv \
    $LR/cre_pairs_trainall_g*/cre_pairs.tsv > fit_results.txt
```

**Section 1** (code `b2bff4a`, detached in `~/repos/SMFNet_partner_runs`):

```bash
cd $R/recipe
FT_BATCHES=3000 bash finetune16_partner.sh partner                                    # interactive L40S
sbatch --export=ALL,FT_BATCHES=3000 -J ft_control finetune16_partner.sbatch control   # job 55526538
sbatch ft_pairs_sample.sbatch                                                         # 55535098: {partner, control} x {val, train}
sbatch --dependency=aftercorr:55535098 ft_pairs_score.sbatch                          # 55535109
sbatch --dependency=afterany:55535109 ft_pairs_summary.sbatch                         # ft_pairs_summary.txt
$P python ft_curves.py; $P python ft_pair_delta.py
```

Scripts are copied to [`cre-coupling-sequence-predictability/scripts/`](cre-coupling-sequence-predictability/scripts/)
and outputs to [`results/`](cre-coupling-sequence-predictability/results/). The embeddings file
(`$SCRATCH/smfnet_figwig/seqpair/emb.npz`, 295 MB) was not copied; `embed.py` rebuilds it in a few
minutes on an H100.
