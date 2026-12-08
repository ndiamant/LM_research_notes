---
title: "Why sampled covariation falls late in training while likelihood improves: LR annealing degrades the held-out co-variation pattern and miscalibrates run lengths, in Fiber-seq and SMF; an 85% LR floor prevents it in both; models memorize regions, not molecules, but they fit training regions with or without annealing, and DNA-path dropout only trims the decline; matched corr-of-corr rewards over-clustered reads, so use the all-reads score plus run lengths; a 25-epoch anneal branched off the constant-LR run reproduces the decline, on training and val regions alike, and only Muon's annealing causes it, through the up-path convolutions; a 30% floor keeps 90% of the loss gain with half the decline; a 100-epoch run to an 85% floor (3.6 h on one H100) matches the best checkpoints on both datasets and beats the published Hub models on every held-out metric"
date: 2026-12-02
project: smfnet
agent: Claude Code
status: draft
sources:
  - SMFNet branch nd_unet_figwig (dev remote), commits 02b85c5 (remasking), 3868976 (donated missingness), 2429897 (min_lr_fraction, train_mask_schedule, max_loss_weight); FIGWIG_TODO.md entries f877272 to 6e68ab9
  - Analysis scripts and outputs under $SCRATCH/smfnet_figwig/ (coupling/, consistency/, residual/, residual_distance/, smf_scan/, remask/, donor/, variant_scan/, ckpt_avg/)
  - Checkpoints in /scratch/users/diamant/smf_models/ (see Commands)
  - User discussion, 2026-11-29 to 2026-12-02, including two pasted analyses from another agent (EMA-jitter hypothesis; finite-read noise explanation of corr-of-corr inflation)
tags: [smfnet, fiberseq, smf, masked-diffusion, muon, wsd, overfitting, memorization, molecule-holdout, covariation, corr-of-corr, lr-schedule, annealing, early-stopping, checkpoint-averaging, remasking, conditional-consistency, metrics, calibration]
---

# Summary

Plain masked discrete diffusion SMFNet models (2 kb GM12878 Fiber-seq, k=9 dilated attention
U-Net, Muon + EMA, no emission head; and the ONT mESC SMF model with the same architecture)
keep improving val likelihood at every mask rate for 400 epochs, but the covariation of their
sampled reads gets worse after about epoch 100 (Fiber-seq) or 200 (SMF).

- **The cause is the LR annealing.** The original runs anneal on a cosine to about 1% of peak
  (Muon to 0.1%). A one-change rerun with the decay floored at 85% of each group's peak (run A)
  shows no decline, in Fiber-seq and in SMF (added 2026-12-04: SMF all-reads -0.0001 +/- 0.0009
  from epoch 100 to 400 vs -0.0129 annealed). In both it matches, not beats, stopping the annealed
  run at epoch 100, and costs val loss (Fiber-seq 0.17989 vs 0.17912, SMF 0.29468 vs 0.29228). A
  linear masking schedule with the ELBO weight capped at 10 (run B) still declines, while having
  the best val loss of the three.
- **Our headline metric over-rewarded models with stronger-than-real correlations.** The
  matched-read residual corr-of-corr compares the model's pair correlations on a read-count-matched
  sample. Inflating correlations shrinks the model's finite-read noise relative to signal, so the
  score can exceed the pseudo-replicate (0.192 vs 0.188 for averaged run A checkpoints). Across 34
  sample sets it tracks the samples' mean accessible run length (Spearman 0.95), past the observed
  value. The all-reads score (all 1,024 model reads, nearly noise-free) is blind to correlation
  size, and with it:
  - the original's decline is real pattern loss (-0.0109 +/- 0.0010 from epoch 100 to 400);
  - run A is flat after epoch 100, not improving (its matched "gain" of +0.0036 was inflation);
  - averaged run A checkpoints and remasking mostly inflate rather than improve pattern.
- **The pattern loss is held-out only; the size change is not** (added 2026-12-02, after the first
  version of this note). On train regions the all-reads residual holds (Fiber-seq +0.0008 +/-
  0.0008) or improves (SMF +0.0099 +/- 0.0013) from epoch 100 to 400, while it falls on val
  (-0.0109, -0.0129). So annealing fits region-specific co-variation that does not transfer. What
  train and val share is the run-length change, which is what pulled the matched score down on
  train regions. The first version of this note, based on the matched score, said the decline was
  mostly shared between train and val; that was wrong. But fitting training regions is not what
  annealing adds (added 2026-12-04): under the 85% floor, training regions improve as much or more
  (all-reads, epoch 100 to 400: Fiber-seq +0.0086 vs +0.0008 annealed; SMF +0.0110 vs +0.0099)
  while val stays flat. The train/val gap grows with either schedule; only annealing makes the
  held-out pattern fall.
- **Memorization is of regions, not molecules** (added 2026-12-04; Fiber-seq run holding out 20%
  of molecules at every region). Molecules never trained on score the same as trained ones at the
  same training regions, in loss (+0.00008 +/- 0.00003 per masked call at epoch 400, against the
  original run that saw both sets) and in samples (all-reads kept - held-out -0.0006 +/- 0.0020).
  What is region-specific: the loss advantage of training regions over val regions grows during
  annealing (+0.00016 +/- 0.00004 from epoch 200 to 400, 15% of annealing's val-loss gain), and the
  held-out-molecule pattern falls less at training regions (-0.0025 +/- 0.0007) than at val regions
  (-0.0108). Under the LR floor the region loss advantage grows too (+0.00010 +/- 0.00003).
- **DNA-path dropout barely helps** (added 2026-12-05): channel dropout 0.1 on the AlphaGenome
  features and 0.1 on every U-Net block's DNA conditioning, with the original annealing, costs no
  likelihood (val loss 0.17921 vs 0.17912) and trims the decline by about a quarter (val all-reads
  epoch 100 to 400: -0.0079 +/- 0.0007 vs -0.0109; +0.0028 +/- 0.0009 vs the original at epoch
  400), with less training-region fitting (train all-reads -0.0022 vs the original at epoch 400)
  and a region loss effect of +0.00013 +/- 0.00004 (original +0.00016). Accessible runs shorten as
  in the original (2.94 -> 2.76). Its epoch 400 is still -0.0081 below the original's epoch 100, as
  expected if fitting training regions is not the main cause.
- **A 25-epoch anneal reproduces the decline, and it is Muon's annealing** (added 2026-12-05).
  Branches off run A's epoch 100 (EMA weights, fresh optimizer, 1-epoch warmup, then the original
  cosine to lr / 100) show the late signature in 25 epochs (about 50 min): val loss 0.18028 ->
  0.17970 (half the original's epoch 100-400 gain), val all-reads -0.0087 +/- 0.0007 (original
  -0.0109), accessible runs 2.98 -> 2.76 (original 2.76, observed 2.96); run A over the same 25
  epochs changes none of these. Annealing only Muon (read-side body; AdamW held at peak) gives
  nearly all of it (val loss 0.17973, all-reads -0.0078 +/- 0.0006, runs -> 2.79); annealing only
  AdamW (DNA projections, FiLM adapters; Muon held) gives neither the loss gain (0.18019, as run A)
  nor the decline (all-reads +0.0023 +/- 0.0005, runs lengthen as in run A). In the short anneal the
  pattern falls on training regions too (all-reads -0.0074 +/- 0.0005) and the region loss effect
  stays near zero (+0.00003 +/- 0.00002): the decline does not need region memorization. The
  original's flat training regions are presumably the decline offset by 300 epochs of the region
  fitting that run A also shows (inferred).
- **Within Muon, the up path carries the decline; the down path gives loss for free; a 30% floor
  halves the decline** (added 2026-12-05, 25-epoch branches). Annealing only the U-Net's up-path
  convolutions (1.04M weights) gives 0.00022 of the loss gain over not annealing and an all-reads
  change of -0.0051 +/- 0.0003; only the down-path convolutions (1.20M), 0.00019 of loss gain and
  no decline (-0.0004 +/- 0.0003, run-length Wasserstein unchanged); only the bottleneck attention
  (0.71M), nothing (0.00001, +0.0002). The loss gains add up to all-Muon's (0.00041); the decline
  is superadditive (-0.0055 vs -0.0078). Annealing both optimizers to a 10% floor gives the full
  loss gain (val loss 0.17969 vs 0.17970) with -0.0074; to a 30% floor, 90% of it (0.17976) with
  -0.0044 +/- 0.0004 and the run-length Wasserstein unchanged (+0.002 vs +0.025). Stopping at a
  floor beats passing through it: the full anneal at the same val loss (epoch 20, 0.17977) was at
  -0.0060.
- **SMF fits the same explanation** except for which runs move: the all-reads score shows real
  held-out pattern loss and no checkpoint approaches the replicate (no inflation), but annealing
  shortens the occupied runs, which were already too short (47.96 -> 47.21, observed 53.02;
  Wasserstein +0.68), where Fiber-seq shortens the accessible runs. Averaging the SMF run's
  annealed checkpoints (epochs 300-400) recovers 70% of the lost pattern (all-reads +0.0090 +/-
  0.0005 vs epoch 400; epoch 100 is +0.0129) and lengthens the occupied runs (+0.70; occupied
  Wasserstein -0.57), at a small val-loss cost (0.29271 vs 0.29229), as for Fiber-seq. The 85% LR
  floor also keeps the SMF occupied runs from shortening (Wasserstein -0.08 vs +0.68 annealed).
- **Shared recipe: 100 epochs to an 85% floor** (added 2026-12-06). A 10-epoch warmup, then
  cosine to 85% of each group's peak for 100 epochs, takes 3.6 h on one H100 (400 epochs: about
  13.5 h). It ties each original run's best checkpoint on val (Fiber-seq vs epoch 100: all-reads
  -0.0003 +/- 0.0004, accessible-run Wasserstein -0.009 +/- 0.004; SMF vs epoch 200: +0.0013 +/-
  0.0008, occupied-run Wasserstein -0.09 +/- 0.04) at slightly higher val loss (0.18021, 0.29528).
  A 200-epoch run to a 30% floor gains val loss (0.17959, 0.29358) but loses some pattern
  (-0.0036, -0.0030), and SMF occupied runs shorten (+0.22). Against the published Hub models (old
  CNN architecture, same splits) on val regions, the 100-epoch runs are better on every metric:
  Fiber-seq profile Pearson +0.017, all-reads +0.024, accessible/occupied Wasserstein -0.10/-0.32;
  SMF +0.037, +0.046, -0.27/-0.79. The published models score higher on training regions; their
  train/val profile gap (Fiber-seq 0.954/0.925, SMF 0.901/0.822) is absent in ours (0.939/0.934,
  0.865/0.862).
- **Practical conclusion:** do not anneal deeply. Train 100 epochs to an 85% floor (above), or
  with the original schedule stop near epochs 75-100 (Fiber-seq) or about 200 (SMF), which costs
  nothing on profile metrics. A constant LR
  avoids the decline but does not beat that stopping point. Judge covariation with the all-reads
  score for pattern and run-length Wasserstein for size, not the matched score alone.

This extends [the 2026-09-29 note](../2026-09-29/positional-covariation-baselines-and-noise-matched-corr-of-corr.md),
which had already found that the matched corr-of-corr is dominated by read-count noise and that
the all-reads score is the cleaner pattern measure. That lesson was not applied here until the
checkpoint-averaging result forced it.

# Key Points

- Ruled out as causes of the decline (all on the 2 kb original run, 1,000 val regions):
  - **Conditional inconsistency.** Order-consistency (PMI_ij vs PMI_ji) and law-of-total-probability
    tests both get more consistent with training, at every mask level.
  - **Sampling steps and compounding.** 32 -> 128 steps does nothing. ReMDM remasking gives a
    uniform small gain but the epoch gap stays (-0.015 to -0.017 under every sampler).
  - **Missingness.** Sampling with real reads' missingness equals blanking afterwards (difference
    0.0000 +/- 0.0002). The model does not use the missingness pattern.
  - ~~Pure overfitting~~ (corrected). The matched score falls on train regions too (Fiber-seq
    -0.0096 vs val -0.0150, SMF -0.0065 vs -0.0192), which first looked like a decline shared by
    train and val. The all-reads score says otherwise: on train the pattern holds or improves, so
    the pattern loss is a generalisation gap and the train-side matched decline is run-length
    (size) change. Per-site profiles overfit too (SMF train profile Pearson +0.023 while val is
    flat). See "Train vs val regions, both datasets" below.
- **Short-range coupling rises with training** (loss increase on a 32 bp block's masked calls when
  a block 64 bp away is hidden: 0.00058 -> 0.00124 nats per call, epoch 100 to 400). This was an
  early clue, but the distance breakdown later showed the decline does not sit where coupling grew.
- **By separation** (matched residual, original, epoch 100 to 400): smallest at 0-50 bp (-0.012),
  largest at 50-150 bp (-0.020, 9% of the bin's replicate value); SMF largest at 150-500 bp.
- **Run A (LR floor 0.85)**: val loss equal to the original at epoch 100, then plateaus higher
  (0.17989 vs 0.17912 at epoch 400). All-reads residual flat after epoch 100 (-0.0006 +/- 0.0007).
  Accessible runs grow too long (mean 3.14 vs observed 2.96).
- **Run B (linear schedule, cap 10)**: best val loss at every epoch and mask rate (0.17894 at
  epoch 400) but declines like the original (all-reads -0.0103 +/- 0.0009). Better likelihood did
  not buy better samples.
- **Checkpoint averaging** (the EMA-jitter hypothesis from another agent): averaging run A's late
  checkpoints raises val loss (0.18034 to 0.18087), so the uniform val-loss gap is not EMA jitter.
  Averaging the original's annealed checkpoints (epochs 300-400) is a real recovery: all-reads
  +0.0095 +/- 0.0004 vs its epoch 400, and accessible runs back to the observed length (3.00).
- **Run-length Wasserstein agrees with corr-of-corr while samples are under-clustered, and
  disagrees once they overshoot**; across all 34 sets the two are uncorrelated (Spearman 0.01).
  It is a two-sided check the matched corr-of-corr lacks.

# Details

## Setup

All 2 kb runs share the original command (`$SCRATCH/smfnet_figwig/train_k9_dilated_fiber_2kb.sh`):
GM12878 Fiber-seq through the figwig loader, 2,114 bp regions with 2,048 bp crops, k=9 attention
U-Net with dilated fine down convs, frozen AlphaGenome encoder, Muon (lr 0.01) + EMA 0.999,
256 regions x 32 reads, 400 epochs (470 steps per epoch), checkpoints every 25 epochs. No
emission head (plain discrete diffusion; the user preferred this for reasoning, and SMF, which
never had an emission head, shows the same problem). Val chromosomes chr8, chr20; train-region
checks use chr2, chr4 loaded as the "val" split so they get the same windowing and filters.

Sample metrics: 1,000 val regions, 1,024 reads per region, 32 tau-leap steps, standard metrics
plus residual corr-of-corr (pair correlations minus the train-set positional pair baseline, i.e.
the generic nucleosome pattern). Differences are paired over regions (mean +/- SE).

## Conditional consistency tests

`$SCRATCH/smfnet_figwig/consistency/conditional_consistency.py` (fp32, no TF32; 1,000 regions, K = 8).
From real reads under the training noise:

- **Order test:** for masked called sites i, j = i + d, PMI_ij = log p(j | i) - log p(j) vs
  PMI_ji. |delta|/|PMI| at 4 bp: 0.236 (epoch 25), 0.195 (100), 0.171 (400). Correlation of
  PMI_ij with PMI_ji at 4 bp 0.970 -> 0.985.
- **Law of total probability:** fill a share of masked called sites from the model (1 or 4
  sub-steps), average the remaining sites' predictions over K draws, compare with the one-step
  prediction. Squared deviation (rho 0.5, 4 sub-steps): 3.5e-4 -> 3.0e-4 -> 2.4e-4. A first
  version that also filled non-eligible sites grossly overstated the deviation.

Both improve with training, so local consistency does not explain the decline. They are one- or
few-step tests from real context; full trajectories from all-masked are untested by them.

## Epoch optimum, both datasets

| epoch | Fiber-seq residual (matched), vs e100 | Fiber-seq profile Pearson | SMF residual (matched), vs e100 | SMF profile Pearson |
|---|---|---|---|---|
| 25 | -0.0062 | -0.0041 | -0.0051 | -0.0088 |
| 75 | -0.0004 | -0.0007 | -0.0024 | -0.0019 |
| 100 | 0.169 | 0.933 | 0.263 | 0.862 |
| 200 | -0.0020 | -0.0003 | -0.0024 | +0.0024 |
| 400 | -0.0150 | -0.0012 | -0.0192 | +0.0007 |

## Training-side runs

Script `$SCRATCH/smfnet_figwig/train_2kb_variant.{sh,sbatch}`, code commit 2429897:
`model.cfg.min_lr_fraction` (cosine floor as a fraction of each parameter group's own LR; unset
keeps the old lr/100 for every group) and `model.cfg.train_mask_schedule` / `max_loss_weight`
(training loss only; validation, its mask-rate bins and sampling stay cosine). The 85% floor was
chosen because the original's LR at its best checkpoint (epoch 100) was 87% of peak.

![Residual corr-of-corr over training, matched vs all-reads](covariation-decline-annealing/epoch_scan_matched_vs_all_reads.png)

*With matched reads (left) run A looks like it keeps improving; with all 1,024 model reads (right)
it is flat after epoch 100 while the original and run B decline, so the floor prevents the loss
but the apparent gain was correlation inflation.*

All-reads residual corr-of-corr, paired over regions:

| comparison | matched | all-reads |
|---|---|---|
| original e400 - e100 | -0.0150 +/- 0.0008 | -0.0109 +/- 0.0010 |
| run B e400 - e100 | -0.0123 | -0.0103 +/- 0.0009 |
| run A e400 - its e100 | +0.0036 | -0.0006 +/- 0.0007 |
| run A e400 - original e100 | +0.0038 | -0.0009 +/- 0.0007 |
| run A average e300-400 - run A e400 | +0.0191 | -0.0007 +/- 0.0005 |
| original average e300-400 - original e400 | +0.0135 | +0.0095 +/- 0.0004 |
| remask 0.05 / 128 steps - plain, epoch 100 | +0.0107 | +0.0024 +/- 0.0005 |

## Why the matched score inflates

The metric reduces the model sample to the read count of the observed half it is scored against,
and the replicate is the other observed half, so all three carry finite-read noise sigma^2 in
their pair correlations. If the model's true correlations are alpha times the data's, the
expected score is Var(rho) / sqrt((Var(rho) + sigma^2/alpha^2)(Var(rho) + sigma^2)): alpha > 1
raises it above the replicate (limit sqrt(0.188) = 0.43), alpha < 1 lowers it. Over-clustered
samples (longer accessible runs) behave like alpha > 1. This explanation came from another
agent's analysis; the code check (`src/smf_net/evaluation/metrics.py`, `_prepare_matched_samples`) confirms the noise structure. The all-reads score keeps model noise near zero and
is invariant to alpha in practice (averaging changed it by < 0.001).

![Matched corr-of-corr vs accessible run length](covariation-decline-annealing/corr_of_corr_vs_run_length.png)

*Across 34 val sample sets, matched residual corr-of-corr rises almost monotonically with the
samples' mean accessible run length, and keeps rising past the observed length (dashed) and the
pseudo-replicate (dotted).*

Mean accessible (0) run length in samples, observed 2.96: original e100 2.98, e400 2.76; run A
e400 3.14; run A average e300-400 3.55; original average e300-400 3.00; remask 0.05/128 at e100
3.21.

## Train vs val regions, both datasets

Paired over 1,000 regions, epoch 400 minus epoch 100 (`$SCRATCH/smfnet_figwig/smf_check/`:
`all_reads.py` and `fiber_train.py`, outputs `summary.txt` and `fiber_train.txt`; no new
sampling, these read the epoch scans' `metrics.tsv` files). Run lengths are in the metric's units
(sites); 1 is occupied, 0 accessible.

| | Fiber-seq val | Fiber-seq train | SMF val | SMF train |
|---|---|---|---|---|
| matched residual | -0.0150 +/- 0.0008 | -0.0096 +/- 0.0008 | -0.0192 +/- 0.0016 | -0.0065 +/- 0.0015 |
| all-reads residual | **-0.0109 +/- 0.0010** | **+0.0008 +/- 0.0008** | **-0.0129 +/- 0.0014** | **+0.0099 +/- 0.0013** |
| accessible run mean (observed) | 2.98 -> 2.76 (2.96) | 2.73 -> 2.52 (2.72) | 24.17 -> 23.46 (23.63) | 24.90 -> 24.10 (24.69) |
| occupied run mean (observed) | 21.36 -> 21.75 (23.01) | 21.35 -> 21.87 (22.78) | 47.96 -> 47.21 (53.02) | 47.35 -> 46.44 (52.07) |
| occupied run Wasserstein | +0.010 +/- 0.037 | -0.257 +/- 0.034 | +0.678 +/- 0.053 | +0.734 +/- 0.054 |

In SMF the all-reads residual is flat to epoch 200 (-0.0012 +/- 0.0008) and falls once the LR is
low (e300 -0.0086, e400 -0.0129), the same timing as the matched score. The run-length means shift
the same way on train and val in both datasets; the pattern change does not.

## SMF LR floor (added 2026-12-04)

`ONT_mESC_alphagenome_unet_attn_muon_ema_k9_dilated_lrfloor085` (`model.cfg.min_lr_fraction=0.85`,
otherwise the original SMF command), scanned like the original (`smf_variant/scan.sbatch`, summary
`smf_variant/summary.txt`). Paired over 1,000 active regions, epoch 400 minus 100:

| | original val | floor val | original train | floor train |
|---|---|---|---|---|
| all-reads residual | -0.0129 +/- 0.0014 | -0.0001 +/- 0.0009 | +0.0099 +/- 0.0013 | +0.0110 +/- 0.0010 |
| matched residual | -0.0192 +/- 0.0016 | -0.0001 +/- 0.0013 | -0.0065 +/- 0.0015 | +0.0062 +/- 0.0013 |
| occupied run mean | -0.91 | +0.20 | -0.98 | +0.16 |
| occupied run Wasserstein | +0.68 | -0.08 | +0.73 | -0.11 |
| profile Pearson | +0.0007 | -0.0016 | +0.0228 | +0.0138 |

Val loss: original 0.29520 (e100) -> 0.29228 (e400); floor 0.29554 -> 0.29468. At epoch 400 the
floor beats the annealed run by +0.0128 (all-reads) and ties the annealed epoch 100 (+0.0001).

## Molecule hold-out (added 2026-12-04)

Run `GM12878_fiberseq_figwig_alphagenome_unet_attn_muon_ema_k9_dilated_holdout20` (code 227b7a6,
`data.cfg.molecule_holdout_fraction=0.2`: each molecule held out at random per chromosome, every
split's reads drawn from the kept 80%, regions chosen over all molecules so both sets cover the
same regions; val loss 0.17943 at epoch 400 vs the original's 0.17912).

Loss (`holdout/score_sets.py`): training regions (chr2, chr4, 2,679 regions) and val regions
(chr8, chr20, 2,272), kept only if the centred window has at least 32 held-out molecules (so items
draw 32 distinct reads), scored on kept and on held-out molecules with the same batches and masks.
The kept vs held-out gaps (about -0.0002 at training and +0.0007 at val regions) are the same in
the original run, which saw both sets, so they are differences between the molecule draws.
Against that control, never having seen a molecule costs +0.00007 +/- 0.00003 (epoch 100) and
+0.00008 +/- 0.00003 (epoch 400) per masked call at training regions (+0.00002 to +0.00004 at val
regions, where neither set was seen). The region effect, change since epoch 100 of (val - train
regions) on held-out molecules:

| epoch | 25 | 100 | 150 | 200 | 250 | 300 | 350 | 400 |
|---|---|---|---|---|---|---|---|---|
| hold-out run (annealed) | +0.00003 | 0 | -0.00001 | +0.00006 | +0.00007 | +0.00013 | +0.00016 | +0.00016 +/- 0.00004 |
| run A (LR floor 0.85) | | 0 | +0.00000 | +0.00003 | +0.00008 | +0.00009 | +0.00009 | +0.00010 +/- 0.00003 |

Val-loss gain from epoch 100 to 400 on these regions: 0.00102 (hold-out run), 0.00106
(original), 0.00038 (run A).

Samples (`holdout/sample.sbatch`, `kept_observed.py`, `summarize_samples.py`): 1,000 regions
sampled with the held-out molecules as observed reads; a copy scored against as many kept
molecules (median 27 reads each), same model samples. All-reads residual, kept minus held-out at
training regions: -0.0009, -0.0010, -0.0008, -0.0006 (+/- 0.002) at epochs 100-400, as in the
original run (-0.0008 at 100 and 400). Change from epoch 100 to 400 against held-out molecules:
training regions -0.0025 +/- 0.0007, val regions -0.0108 +/- 0.0008 (absolute values are lower than
elsewhere in this note because the observed side has only ~27 reads).

## DNA-path dropout (added 2026-12-05)

Run `..._dnadrop1d01` (commit 69660f0; `cnn_config.dna_feature_dropout=0.1`: channel dropout,
one mask per region and channel, on the normalized AlphaGenome features before each projection;
`cnn_config.unet_cond_dropout=0.1`: the same, with its own mask per block, on the normalized DNA
embedding entering every FiLM projection and the bottleneck cross-attention's DNA tokens), otherwise
the original command and annealing. Scanned like the others (`variant_scan/scan_dropout.sbatch`,
`summarize_dropout.py`, `summary_dropout.txt`); region loss effect by `holdout/score_sets.py`
(`region_effect_all_runs.txt`).

| e400 - e100, val | original | LR floor (A) | dropout 0.1 + 0.1 |
|---|---|---|---|
| all-reads residual | -0.0109 +/- 0.0010 | -0.0006 +/- 0.0007 | -0.0079 +/- 0.0007 |
| matched residual | -0.0150 | +0.0036 | -0.0131 |
| accessible run mean (observed 2.96) | 2.98 -> 2.76 | -> 3.14 | 2.94 -> 2.76 |
| train all-reads (e400 - e100) | +0.0008 | +0.0086 | +0.0003 |
| region loss effect (e400) | +0.00016 +/- 0.00004 | +0.00010 +/- 0.00003 | +0.00013 +/- 0.00004 |
| val loss e400 | 0.17912 | 0.17989 | 0.17921 |

Against the original's epoch 100 (all-reads): dropout epoch 200 +0.0005 +/- 0.0004, epoch 400
-0.0081 +/- 0.0007; run A epoch 400 -0.0009 +/- 0.0007. Profile Pearson at epoch 400: +0.0022 +/-
0.0007 over the original.

## Short-anneal branches and per-group annealing (added 2026-12-05)

Branches start from run A's `periodic/epoch99.ckpt` via `init_weights` (its EMA weights; fresh
optimizer and schedule). Peak LRs are run A's LR at epoch 100 (98% of peak: lr 9.8e-4, muon_lr
9.8e-3), a 1-epoch warmup from lr / 100 (warmup_epochs=0 breaks the chained scheduler), then
cosine to the floor over 25 or 75 epochs; otherwise the original command. Per-group floors use the
new `muon_min_lr_fraction` (commit d74d158): Muon-only = AdamW groups at `min_lr_fraction=1.0`,
Muon to 0.001 of muon_lr (its floor in the original); AdamW-only = AdamW to 0.01, Muon held at 1.0.
Scanned like the others (1,000 val regions; train regions = chr2 + chr4 at the last epoch); region
effect by `holdout/score_sets.py`. All differences paired over regions, against run A epoch 100.

| vs run A e100 | val loss | val all-reads | val accessible run mean (obs. 2.96) | train all-reads | region loss effect |
|---|---|---|---|---|---|
| run A e100 | 0.18028 | 0 | 2.98 | 0 | 0 |
| run A e125 (no anneal) | 0.18017 | -0.0001 +/- 0.0003 | 3.02 | +0.0013 +/- 0.0002 | +0.00001 +/- 0.00001 |
| run A e175 | 0.18006 | +0.0010 +/- 0.0004 | 3.07 | +0.0033 +/- 0.0003 | +0.00001 +/- 0.00002 |
| original e400 | 0.17912 | -0.0107 +/- 0.0010 | 2.76 | +0.0017 +/- 0.0008 | |
| anneal 25 epochs (e125) | 0.17970 | -0.0087 +/- 0.0007 | 2.76 | -0.0074 +/- 0.0005 | +0.00003 +/- 0.00002 |
| anneal 75 epochs (e175) | 0.17946 | -0.0094 +/- 0.0006 | 2.76 | -0.0057 +/- 0.0006 | +0.00007 +/- 0.00002 |
| Muon-only anneal 25 | 0.17973 | -0.0078 +/- 0.0006 | 2.79 | -0.0067 +/- 0.0004 | +0.00002 +/- 0.00002 |
| AdamW-only anneal 25 | 0.18019 | +0.0023 +/- 0.0005 | 3.04 | +0.0027 +/- 0.0003 | +0.00001 +/- 0.00002 |

Second round (same protocol; floors via `min_lr_fraction`, Muon subsets via the new
`muon_anneal_patterns`, commit d90e3ac: matching Muon weights anneal to 0.1% of muon_lr, the rest of
Muon and all AdamW groups held at peak). Loss gain = held-out-molecule loss vs run A e125 (no anneal),
paired by batch (SE 0.00001); all-reads and run lengths vs run A e100 as above.

| 25-epoch branch | val loss | loss gain vs no anneal | val all-reads | accessible run mean | accessible-run W | train all-reads |
|---|---|---|---|---|---|---|
| all Muon (muononly25) | 0.17973 | 0.00041 | -0.0078 +/- 0.0006 | 2.79 | +0.021 | -0.0067 |
| Muon attention only (0.71M) | 0.18017 | 0.00001 | +0.0002 +/- 0.0004 | 3.03 | +0.012 | +0.0013 |
| Muon down-path convs only (1.20M) | 0.17996 | 0.00019 | -0.0004 +/- 0.0003 | 2.93 | -0.003 | +0.0010 |
| Muon up-path convs only (1.04M) | 0.17992 | 0.00022 | -0.0051 +/- 0.0003 | 2.88 | -0.001 | -0.0046 |
| both groups, 10% floor | 0.17969 | 0.00045 | -0.0074 +/- 0.0005 | 2.79 | +0.018 | -0.0062 |
| both groups, 30% floor | 0.17976 | 0.00038 | -0.0044 +/- 0.0004 | 2.86 | +0.002 | -0.0029 |

- The up path (decoder, closest to the per-position output) is where annealing shortens accessible
  runs and loses pattern; the down path's annealing improves loss as much with neither. Region
  effect is +0.00001 to +0.00003 in every branch.
- Down-path-only reaches 0.17996 with no covariation cost; the 30% floor reaches 0.17976 at -0.0044.
  Annealing the down path (and AdamW) fully while holding the up path at a floor is the obvious
  combination (not yet run).

Up-path split (added 2026-12-06; same protocol, run on the interactive H100 by
`branch/run_upsplit_local.sh`; loss gain vs run A e125, all-reads and run lengths vs run A e100):

| Muon weights annealed (rest held) | loss gain | val all-reads | accessible run mean | accessible-run W |
|---|---|---|---|---|
| whole up path (1.04M) | 0.00022 | -0.0051 +/- 0.0003 | 2.88 | -0.001 |
| up pointwise 1x1 skip convs (51k) | 0.00000 | +0.0011 +/- 0.0003 | 3.05 | +0.016 |
| up conv_in (535k) | 0.00009 | -0.0015 +/- 0.0003 | 2.92 | -0.003 |
| up conv_out (458k) | 0.00010 | -0.0027 +/- 0.0003 | 3.00 | +0.007 |
| up levels 3-5, finest (271k) | 0.00016 | -0.0024 +/- 0.0003 | 2.93 | -0.002 |
| up levels 0-2, coarsest (773k) | ~0.00007 (val loss 0.18010) | -0.0017 +/- 0.0003 | 2.98 | +0.002 |
| down path, for comparison (1.20M) | 0.00019 | -0.0004 +/- 0.0003 | 2.93 | -0.003 |

The pointwise skip convs (whose raw norm shrinks, below) do nothing. No subset of the up path carries
the decline: conv_in and conv_out split both the loss gain and the decline, the fine levels give most
of the loss gain at a lower cost per unit of loss than the coarse levels (about 15 vs 24 units of
all-reads per unit of loss gain), and in every split the parts' declines sum to less than the whole
(conv types -0.0042, levels -0.0041, vs -0.0051). Shortened accessible runs appear only when most of
the up path anneals together. The down path stays the outlier at about 2 units per unit of loss
gain. Conclusion: the useful division is down path vs up path; finer targeting inside the up path
has diminishing returns.

Span masking (added 2026-12-06). Hypothesis: annealing lets the up path sharpen local conditionals
on visible neighbours, which span masks would deny. Commit 11e2b09 adds training-only span masking
(`smf_span_mask_prob=0.3`: 30% of reads get 1-2 extra masked spans, log-uniform 20-500 bp; span-only
sites weighted 1; validation and sampling unchanged). Two 25-epoch branches off run A e100 with spans:
full anneal (`span_anneal25`) and LR held (`span_hold25`). Paired over regions (val):

| comparison | all-reads | accessible run mean | accessible-run W |
|---|---|---|---|
| annealing, with spans (span_anneal25 - span_hold25) | -0.0088 +/- 0.0004 | -0.31 | +0.015 |
| annealing, uniform masking (anneal25 - run A e125) | -0.0087 +/- 0.0006 | -0.30 | +0.016 |
| switching to spans at held LR (span_hold25 - run A e125) | +0.0003 +/- 0.0003 | +0.02 | +0.003 |

Span masking leaves annealing's harm unchanged (training regions likewise: -0.0084 vs -0.0086), at
a small val-loss cost (0.17975 vs 0.17970 annealed, 0.18025 vs 0.18017 held). The epoch-by-epoch
trajectory matches anneal25's. So the decline is not explained by local-context sharpening that
contiguous gaps would discourage, at least at this dose (span-masked sites about 3% of all sites; the
model was pretrained 100 epochs without spans).

Weight statistics (added 2026-12-05; `branch/weights/weight_stats.py`, `raw_norms.py`, EMA
state_dicts). The k=9 convs are weight-standardized (per-output-channel standardized Muon weight
times an AdamW `conv.scale`), so their raw norm does not change the function; the 1x1 pointwise
skip convs in the up path and the attention weights are plain.
- No large magnitudes or outliers: effective conv weights, `conv.scale` (max/median 2.2-3.1) and
  spectral norms barely move in any branch.
- Every annealed Muon group shrinks in raw norm, about 20% in 25 epochs (up path 17 -> 13.5 in
  muonup25, down path 18 -> 14.2 in muondown25, attention 21 -> 18.6 in muonattn25; held groups
  unchanged) and about 60% over the original's 300-epoch anneal (down 17.4 -> 6.8). Consistent with
  Muon's decoupled weight decay: with noisy updates the equilibrium norm scales like sqrt(lr)
  (inferred). Since the harmless down path and attention shrink as much, shrinkage alone does not
  explain the decline. For the plain layers it changes the function: the up path's pointwise skip
  convs shrink 21% in muonup25 (12.6 -> 9.9; original e400 5.8) and are a candidate.
- The finest-level output conv (up.5.conv_out) concentrates on one direction when AdamW is annealed
  too (top singular value 0.49 -> 0.59 in anneal25, 0.94 in the original's e400; stable rank 8.7 ->
  6.4, 3.1) and gains high-frequency kernel energy (0.21 -> 0.25, 0.35), but not in muonup25 or
  muononly25 (stable rank 8.5, 8.9), which carry most of the decline; so it is not the main cause.

- The decline tracks the LR, not epochs: in the 25-epoch branch the all-reads change is -0.0005,
  -0.0009, -0.0026, -0.0060, -0.0087 at epochs 5-25 and the accessible run mean falls fastest in
  the last half (2.92 -> 2.76); the 75-epoch branch is flat for its first 15 epochs and ends at the
  same run length. Loss and pattern move together: the 75-epoch branch gains more loss (0.17946)
  for about the same pattern loss.
- Muon-only matches the full anneal at every epoch (all-reads -0.0007, -0.0010, -0.0029, -0.0060,
  -0.0078). AdamW-only follows run A: loss -0.00009 on held-out molecules (both region sets), and
  the pattern and run length drift up, as run A's do at a high LR.
- Profile Pearson rises slightly in every annealed branch (+0.0010 +/- 0.0005 for 25 epochs).

## Shared training recipe and the published models (added 2026-12-06)

Two candidate recipes, each one run per dataset with the original command otherwise (code
2429897, no dropout, checkpoints every 10 epochs): 200 epochs cosine to a 30% floor
(`min_lr_fraction=0.3`, default 10-epoch warmup), and 100 epochs cosine to an 85% floor
(`min_lr_fraction=0.85 trainer.max_epochs=100 model.cfg.warmup_epochs=10`). The 100-epoch runs
took 3 h 35 min (SMF) and 3 h 39 min (Fiber-seq) on one H100, about 124-130 s per epoch
including validation. Scans as before (1,000 regions, 32 steps), paired against each original's
best checkpoint (Fiber-seq epoch 100, SMF epoch 200). Observed val run means: Fiber-seq accessible
2.96, SMF occupied 53.02.

| Val regions | val loss | all-reads | profile r | mean run | W1 accessible | W1 occupied |
| --- | --- | --- | --- | --- | --- | --- |
| Fiber-seq original e100 (reference) | 0.18027 | 0.4371 | 0.9332 | 2.98 | 0.315 | 2.43 |
| Fiber-seq 100 ep, 85% floor, e100 | 0.18021 | -0.0003 +/- 0.0004 | +0.0006 +/- 0.0004 | 2.97 | -0.009 +/- 0.004 | -0.14 +/- 0.02 |
| Fiber-seq 200 ep, 30% floor, e200 | 0.17959 | -0.0036 +/- 0.0006 | +0.0006 +/- 0.0005 | 2.89 | -0.005 +/- 0.006 | -0.11 +/- 0.03 |
| Fiber-seq original e400 | 0.17912 | -0.0109 +/- 0.0010 | -0.0012 +/- 0.0007 | 2.76 | +0.042 +/- 0.009 | -0.01 +/- 0.04 |
| SMF original e200 (reference) | 0.29418 | 0.5500 | 0.8656 | 48.01 | 3.25 | 6.35 |
| SMF 100 ep, 85% floor, e100 | 0.29528 | +0.0013 +/- 0.0008 | -0.0010 +/- 0.0011 | 47.98 | +0.07 +/- 0.04 | -0.09 +/- 0.04 |
| SMF 200 ep, 30% floor, e200 | 0.29358 | -0.0030 +/- 0.0008 | -0.0005 +/- 0.0011 | 47.66 | -0.01 +/- 0.04 | +0.22 +/- 0.04 |
| SMF original e400 | 0.29228 | -0.0117 +/- 0.0011 | -0.0017 +/- 0.0011 | 47.21 | +0.09 +/- 0.04 | +0.75 +/- 0.05 |

Reference rows are medians; other rows are paired differences from the reference (+/- SE), except
val loss and mean run (accessible runs for Fiber-seq, occupied for SMF), which are absolute.

- The 100-epoch, 85%-floor runs tie the originals' best checkpoints on pattern and run length and
  improve the run length Wasserstein the originals were worst on; their val loss equals Fiber-seq
  epoch 100's and is 0.0011 above SMF epoch 200's. Within the run, all-reads rises to the end
  (Fiber-seq -0.0033, -0.0019, -0.0012, -0.0003 at epochs 50, 80, 90, 100).
- The 200-epoch, 30%-floor runs buy val loss with pattern, as the 25-epoch 30% branch predicted:
  the decline appears in the last quarter, as the LR nears the floor (SMF all-reads -0.0020 at
  epoch 150, -0.0035 at 180), and SMF occupied runs shorten (47.66). It avoids about 70% of the
  full anneal's pattern loss.
- Training regions (chr2, chr4 used as the val split), vs the same reference checkpoints: the
  100-epoch runs fit training regions less (Fiber-seq all-reads -0.0010 +/- 0.0003, profile r
  +0.0005; SMF -0.0053 +/- 0.0008, profile r -0.0099, like the SMF original's epoch 100) than the
  200-epoch runs (Fiber-seq +0.0013, +0.0054; SMF -0.0008, +0.0012), while being as good or better
  on val.
- Recommendation: 100 epochs, 10-epoch warmup, cosine to 85% of peak, when samples matter more
  than likelihood. It is a near-constant LR: the long anneal was buying likelihood, not samples.

Against the published Hub models (`kundajelab/smfnet-fiberseq-gm12878`, `kundajelab/smfnet-ont-mesc`;
old CNN architecture; the model cards give the same val and test chromosomes as our runs), sampled
on the same regions with the same settings and scored by the same pipelines (published Fiber-seq
model identical to `GM12878_fiberseq_epoch369_ont_polarity_plainkeys.ckpt`). Val regions, ours
minus published, paired over 1,000 regions (+/- SE); W1 lower is better:

| Val regions | profile r | all-reads | W1 accessible | W1 occupied |
| --- | --- | --- | --- | --- |
| Fiber-seq published (median) | 0.9245 | 0.4086 | 0.357 | 2.64 |
| 100 ep, 85% floor | +0.0168 +/- 0.0016 | +0.0240 +/- 0.0015 | -0.098 +/- 0.012 | -0.32 +/- 0.05 |
| 200 ep, 30% floor | +0.0168 +/- 0.0016 | +0.0208 +/- 0.0015 | -0.095 +/- 0.011 | -0.30 +/- 0.05 |
| original e100 | +0.0162 | +0.0243 | -0.090 | -0.18 |
| original e400 | +0.0150 | +0.0135 | -0.048 | -0.17 |
| SMF published (median) | 0.8220 | 0.5125 | 3.36 | 7.19 |
| 100 ep, 85% floor | +0.0366 +/- 0.0030 | +0.0457 +/- 0.0025 | -0.27 +/- 0.08 | -0.79 +/- 0.06 |
| 200 ep, 30% floor | +0.0371 | +0.0415 | -0.36 | -0.49 |
| original e200 | +0.0376 | +0.0445 | -0.35 | -0.71 |
| original e400 | +0.0359 | +0.0328 | -0.26 | +0.04 |

- Every new-architecture checkpoint beats the published models on held-out profile (+0.015 to
  +0.038) and pattern; the published models' advantage is architecture plus their training, so
  these deltas are not a recipe effect alone. The recipe matters for the pattern and run lengths:
  the original's fully annealed epoch 400 gives up about 40% (Fiber-seq) and 25% (SMF) of the
  pattern gain, and for SMF all of the occupied-run gain.
- On training regions the published models score higher (profile r ours - published: Fiber-seq
  -0.020, SMF -0.047). Median profile r train/val: published Fiber-seq 0.954/0.925, SMF
  0.901/0.822; ours (100 ep) 0.939/0.934 and 0.865/0.862. The published models fit their training
  regions far more and generalize less; the val comparison is the fair one.
- The matched corr-of-corr (not used for decisions) points the same way:
  `$SCRATCH/smfnet_figwig/published/compare_published.txt`.

## Interpretation (inferred)

Updated 2026-12-05: the branch results locate the decline in the read-side body's (Muon's)
low-LR phase, which improves likelihood and fragments accessible runs on every region at once.
Region fitting (train/val gap) is a separate, slower process that happens at any LR. The text
below predates this.

Low-LR fine-tuning improves likelihood but makes held-out samples worse in two separable ways: it
lowers the co-variation pattern on new regions, and it shifts run lengths on every region
(Fiber-seq: accessible runs too short; SMF: occupied runs, already too short, get shorter). The
models fit region-specific structure (from the DNA, not by recalling molecules), but they do so
under a constant LR as well, where val does not fall; so fitting training regions is not by
itself the cause of the val decline, and a regularizer against it (e.g. DNA-path dropout) may
narrow the train/val gap without stopping the decline. Why annealing degrades the generalizing
pattern is unresolved; it is the open research question the user flagged (a possible flaw in the
masked diffusion objective). Run B shows val loss and sample covariation can disagree even
without annealing differences.

# Related Notes

- [Annealing and isolated accessible calls](../2026-12-07/annealing-isolated-calls-exposure.md): Follow-up (2026-12-07): annealed conditionals are better calibrated on real reads; the sample errors appear only as the model conditions on its own calls.
- [Train-set positional baselines and noise-matched corr-of-corr](../2026-09-29/positional-covariation-baselines-and-noise-matched-corr-of-corr.md): Source of the residual metric and the earlier finding that matched corr-of-corr is noise-limited and all-reads is the cleaner pattern score; this note's metric artifact is the same mechanism.
- [GCH overfitting, regularization, EMA and sampling-length experiments](../2026-10-07/regularization-ema-sampling-experiments.md): Earlier overfitting and EMA results on SMF; background for the train/val comparison.
- [Do SMFNet models memorize training regions' DNA?](../2026-11-08/memorization.md): Prior train-vs-val loss analysis by mask rate.
- [GM12878 Fiber-seq through the figwig loader](../2026-11-11/fiberseq-figwig-unet-vs-cnn.md): Introduces the 2 kb original run investigated here.
- [Additive emission head](../2026-11-15/fiberseq-additive-emission-head.md): The additive model is not used here; repeating the epoch scan on it is a next step.
- [Long-range evaluation suite](../2026-11-16/long-range-evaluation-suite.md): Same period; its pair test found models flat across checkpoints, consistent with this note's emphasis on local joint structure.

# Open Questions

- Why does annealing degrade the joint while improving likelihood? Candidate directions: what the
  low-LR phase fits (low-mask-rate conditionals?), train/val split of the effect, and whether a
  proper joint score (e.g. split-half amplitude and error, below) moves with val loss at all.
- ~~Does a short run with an LR floor (e.g. 100 epochs at constant LR) reach the epoch-100 quality,
  enabling much faster training?~~ Yes (2026-12-06): 100 epochs to an 85% floor ties the best
  checkpoints on both datasets in 3.6 h (Details). The converse is answered (2026-12-05): a 25-epoch
  anneal branched off the constant-LR run reproduces the decline, so fixes can be screened as
  25-epoch branches (about 50 min training + 20 min scan) instead of 400-epoch runs.
- What does Muon's low-LR phase fit that shortens accessible runs? Candidates: Muon's orthogonalized
  update equalizing singular directions (unlike AdamW, whose annealing changes nothing here), the
  read-side attention or output layers specifically (split the Muon group further), and whether
  AdamW in place of Muon on the body shows the same decline at a matched loss gain.
- Does an intermediate floor (20-30%) or annealing followed by checkpoint averaging give the best
  calibrated samples? The original's epoch 300-400 average looked well calibrated.
- Combined run (LR floor 0.85 + linear cap 10, job 54480661) was cancelled at epoch 174: its val
  loss to then was the two changes' effects added (0.17973 at epoch 173, vs A 0.18006, B 0.17957).
  (SMF checkpoint averaging, job 54489094: `$SCRATCH/smfnet_figwig/smf_avg/summary.txt`; the epoch
  350-400 average gains only +0.0020.)
- ~~Which parameters does annealing act through?~~ Answered 2026-12-05: Muon's (read-side body),
  within it the up-path convolutions (Details).
- ~~Does span masking remove annealing's harm?~~ No (2026-12-06, Details).
- ~~Which part of the up path?~~ None alone (2026-12-06, Details): the decline is spread over the
  up path's standardized convs and superadditive. Does a targeted schedule (down path + AdamW annealed fully, up path at a 30% floor or held)
  beat the plain 30% floor? Does a 30% floor stay stable over a long run (75-epoch branch or full
  run)?
- DNA-path channel dropout 0.1 + 0.1 (job 54673298) is done: free in likelihood, trims the decline
  by about a quarter, does not prevent it (Details). Stronger dropout is untested but the floor
  result argues against fitting training regions being the main cause.
- A size-aware covariation score: split-half amplitude ratio gamma, noise-debiased pattern
  correlation, and E[(r_m1 - r_o1)(r_m2 - r_o2)] as an unbiased squared error (proposed, not built).
- Does the same hold for the additive-head model and for 16 kb models? Not yet checked.

# Commands

Environment for every Python call:

```bash
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH PIXI_CACHE_DIR=$SCRATCH/pixi-cache CONDA_OVERRIDE_CUDA=12.0
PIXI="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
```

Pinned worktrees: `~/repos/SMFNet_unet_figwig_runs` (4ee2e19; epoch scans, residual, coupling,
consistency), `_remask` (02b85c5), `_donor` (3868976), `_train2` (2429897; training runs, variant
scan, averaging), `_pergroup` (d74d158; per-group and floor branches), `_muonsplit` (d90e3ac; Muon-split branches). Model dirs: `/scratch/users/diamant/smf_models/GM12878_fiberseq_figwig_alphagenome_unet_attn_muon_ema_k9_dilated{,_lrfloor085,_linear_w10,_lrfloor085_linear_w10}`
and `ONT_mESC_alphagenome_unet_attn_muon_ema_k9_dilated`.

```bash
cd $SCRATCH/smfnet_figwig
# coupling and consistency (owners)
sbatch coupling/coupling.sbatch                     # 54026275
sbatch consistency/consistency.sbatch               # 54102429
$PIXI python consistency/combine.py consistency/consistency_e{24,49,74,99,199,299,399}.tsv [--by-t]
# epoch scans: Fiber-seq early epochs, train regions; SMF val and train
sbatch eval_2kb_early_scan.sbatch                   # 54101394
sbatch eval_2kb_train_scan.sbatch                   # 54246871
sbatch smf_scan/sample.sbatch; sbatch smf_scan/metrics.sbatch          # 54103677, 54107133 (rerun with CONDA_OVERRIDE_CUDA)
sbatch smf_scan/sample_train.sbatch; sbatch smf_scan/metrics_train.sbatch  # 54246886, 54246892
# samplers
sbatch remask/remask.sbatch                         # 54251720
sbatch donor/donor.sbatch; sbatch donor/posthoc.sbatch                 # 54330674, 54330676
# distance bins
sbatch residual_distance/residual_by_distance.sbatch                   # 54330524
sbatch residual_distance/residual_by_distance_variants.sbatch          # 54480045
# training runs (btrippe,hns; ~13.5 h each on H100)
sbatch -J smfnet_2kb_lrfloor085 train_2kb_variant.sbatch lrfloor085 "model.cfg.min_lr_fraction=0.85"     # 54336866
sbatch -J smfnet_2kb_linear_w10 train_2kb_variant.sbatch linear_w10 "model.cfg.train_mask_schedule=linear model.cfg.max_loss_weight=10"  # 54336868
sbatch -J smfnet_2kb_lrfloor085_linear_w10 train_2kb_variant.sbatch lrfloor085_linear_w10 "model.cfg.min_lr_fraction=0.85 model.cfg.train_mask_schedule=linear model.cfg.max_loss_weight=10"  # 54480661
# SMF LR floor (btrippe,hns; same command as train_eval_k9_dilated.sh, code 2429897; resolved
# config diffed against the original's .hydra/config.yaml: only new fields at their defaults)
sbatch -J smfnet_smf_lrfloor085 smf_variant/train_smf_variant.sbatch lrfloor085 "model.cfg.min_lr_fraction=0.85"  # 54489080
# SMF checkpoint averages, sampled and scored like smf_scan/ (owners)
sbatch smf_avg/smf_avg.sbatch                       # 54489094
# molecule hold-out run (code 227b7a6, worktree ~/repos/SMFNet_unet_figwig_holdout; btrippe,hns)
sbatch -J smfnet_2kb_holdout20 train_2kb_holdout.sbatch holdout20 "data.cfg.molecule_holdout_fraction=0.2"  # 54508372
$PIXI python holdout/check_sets.py chr20 0.2      # sets cover the same regions; run with PYTHONPATH=<holdout worktree>/src
# SMF LR-floor scan (owners; preemption-safe since 54673374, which reran tasks 2 and 5)
sbatch smf_variant/scan.sbatch                      # 54632603 (+ 54673374 for tasks 2, 5)
$PIXI python smf_variant/summarize.py; $PIXI python smf_variant/valloss.py
# molecule hold-out scoring (owners; PYTHONPATH=<holdout worktree>/src)
sbatch holdout/score_sets.sbatch                    # 54632534 (tasks 0, 1), 54678436 (task 2, run A)
sbatch holdout/sample.sbatch                        # 54632823 (+ 54678209 for task 4, preempted)
$PIXI python holdout/summarize_losses.py holdout/losses_holdout20.tsv holdout/losses_original.tsv
$PIXI python holdout/contrast.py; $PIXI python holdout/summarize_samples.py
$PIXI python smf_check/fiber_A_train.py             # train vs val under the floor, Fiber-seq
# DNA-path dropout run (code 69660f0, worktree ~/repos/SMFNet_unet_figwig_dropout; btrippe,hns)
sbatch -J smfnet_2kb_dnadrop1d01 train_2kb_dropout.sbatch dnadrop1d01 "model.cfg.cnn_config.dna_feature_dropout=0.1 model.cfg.cnn_config.unet_cond_dropout=0.1"  # 54673298
# train vs val all-reads check (reads existing metrics.tsv)
$PIXI python smf_check/all_reads.py; $PIXI python smf_check/fiber_train.py
sbatch variant_scan/scan_dropout.sbatch             # 54790245 (dropout run epoch scan)
sbatch --array=3 holdout/score_sets.sbatch          # 54790246 (dropout run region effect)
$PIXI python variant_scan/summarize_dropout.py
# variant epoch scan (owners; some tasks rerun on the interactive H100 with SLURM_ARRAY_TASK_ID=i bash scan.sbatch)
sbatch variant_scan/scan.sbatch                     # 54472766
$PIXI python variant_scan/summarize.py
# checkpoint averaging (interactive H100; VAL_FASTA overrides the original run's moved FASTA path)
bash ckpt_avg/run_all.sh
VAL_FASTA=/scratch/groups/btrippe/ndiamant/reference/hg38.fa $PIXI python ckpt_avg/average_and_score.py RUN_DIR OUT.ckpt E1 E2 ...
# short-anneal branches off run A epoch 100 (btrippe,hns; code 2429897, or d74d158 for per-group)
sbatch -J branch_anneal25 branch/train_branch.sbatch anneal25 25 5      # 54795624
sbatch -J branch_anneal75 branch/train_branch.sbatch anneal75 75 15     # 54795625
sbatch -J branch_muononly branch/train_branch_pergroup.sbatch muononly25 25 5 "model.cfg.min_lr_fraction=1.0 model.cfg.muon_min_lr_fraction=0.001"   # 54805071
sbatch -J branch_adamwonly branch/train_branch_pergroup.sbatch adamwonly25 25 5 "model.cfg.min_lr_fraction=0.01 model.cfg.muon_min_lr_fraction=1.0"  # 54805073
# branch scans and region effect (owners; --export=ALL,SCAN=trunk|anneal25|anneal75 or muononly25|adamwonly25)
sbatch --export=ALL,SCAN=anneal25 branch/scan_branch.sbatch; sbatch --export=ALL,SCAN=anneal25 branch/score_branch.sbatch
sbatch --export=ALL,SCAN=muononly25 branch/scan_pergroup.sbatch; sbatch --export=ALL,SCAN=muononly25 branch/score_pergroup.sbatch
# (epoch-25 val tasks run on the local L40S instead: SCAN=... SLURM_ARRAY_TASK_ID=4 SLURM_JOB_ID=local bash branch/scan_*.sbatch)
sbatch -J branch_floor10 branch/train_branch_pergroup.sbatch floor10_25 25 5 "model.cfg.min_lr_fraction=0.10"  # 54837137
sbatch -J branch_floor30 branch/train_branch_pergroup.sbatch floor30_25 25 5 "model.cfg.min_lr_fraction=0.30"  # 54837147
# Muon split (code d90e3ac, worktree _muonsplit); the list override is quoted because the script evals it
sbatch -J branch_muonattn25 branch/train_branch_muonsplit.sbatch muonattn25 25 5 '"model.cfg.muon_anneal_patterns=[body.attention]" model.cfg.min_lr_fraction=1.0 model.cfg.muon_min_lr_fraction=0.001'  # 54838070
#   likewise muondown25 [body.down] 54838073, muonup25 [body.up] 54838076; scans: branch/scan_muonsplit.sbatch, branch/score_muonsplit.sbatch
$PIXI python branch/summarize_branch.py             # -> branch/summary.txt
# shared recipes (code 2429897, worktree _train2; usage SUFFIX "OVERRIDES"; resume from last.ckpt)
sbatch recipe/train_smf_recipe.sbatch recipe_floor30_200ep "model.cfg.min_lr_fraction=0.3 trainer.max_epochs=200"   # 54871417
bash recipe/run_fiber_local.sh             # same for Fiber-seq on the interactive H100 (job 54871416 cancelled while pending)
sbatch recipe/train_smf_recipe100.sbatch recipe_floor85_100ep "model.cfg.min_lr_fraction=0.85 trainer.max_epochs=100 model.cfg.warmup_epochs=10"   # 54900600
bash recipe/run_fiber100_local.sh          # same for Fiber-seq locally, then submits its scan
# recipe scans (owners): SMF 54893084, 54900602; Fiber-seq 54915920, 54932190
sbatch recipe/scan_smf.sbatch; sbatch recipe/scan_smf100.sbatch; sbatch recipe/scan_fiber.sbatch; sbatch recipe/scan_fiber100.sbatch
$PIXI python recipe/summarize_smf.py > recipe/summary_smf.txt; $PIXI python recipe/summarize_fiber.py > recipe/summary_fiber.txt
# published Hub models on the same regions (interactive H100), then paired deltas
bash published/run_published.sh > published/run_published.out 2>&1
$PIXI python published/compare_published.py > published/compare_published.txt
# figures
$PIXI python note_figs/make_figs.py
```

Deviations: owners preemption left partial samples.h5 files that requeued tasks then skipped
sampling for (SMF floor scan tasks 2 and 5, hold-out sampling task 4); the partial files were moved
aside (`*.partial_preempted`) and the tasks rerun with scripts that redo incomplete files. The first SMF metrics job failed (pixi needs `CONDA_OVERRIDE_CUDA` on CPU nodes);
two local scan tasks failed because the interactive GPU is exclusive-process (run one at a time);
two coupling tasks were rerun locally.

# Sources

- `src/smf_net/evaluation/metrics.py`, `src/smf_net/evaluation/covariation.py` (matched-sample
  preparation, all-reads comparison) on branch nd_unet_figwig of kundajelab/SMFNet-dev.
- `FIGWIG_TODO.md` on nd_unet_figwig, entries from 2026-11-29 to 2026-12-02 (commits f877272,
  ca86465, 604a726, 8b8b19e, 88f22d9, 0be295e, 61754a3, 08fa23e, d6b0ff5, dea2320, 6e68ab9).
- Summaries: `$SCRATCH/smfnet_figwig/{consistency/summary.txt, smf_scan/summary.txt, remask/summary.txt, donor/summary.txt, variant_scan/summary.txt, residual_distance/summary_variants.txt, ckpt_avg/summary.txt, recipe/summary_{smf,fiber}.txt, published/compare_published.txt}`.
- ReMDM remasking: Wang et al., "Remasking Discrete Diffusion Models with Inference-Time Scaling" (2025), https://arxiv.org/abs/2503.00307.
- Masked diffusion ELBO weighting: Shi et al., "Simplified and Generalized Masked Diffusion for Discrete Data" (2024), https://arxiv.org/abs/2406.04329.
- Figure script: [make_figs.py](covariation-decline-annealing/make_figs.py).
