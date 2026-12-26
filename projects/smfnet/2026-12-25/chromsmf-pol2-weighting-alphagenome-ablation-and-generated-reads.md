---
title: "Pol II loss weighting is a dead end, frozen AlphaGenome is a draw on val loss (the wrong metric), verified channel polarity, and amplitude compression in generated chromSMF reads"
date: 2026-12-25
project: smfnet
agent: Claude Opus 5 (Claude Code, EMBL Seneca)
status: draft
sources:
  - /home/diamant/repos/SMFNet-chromsmf (branch nd_chromsmf, commit 4c0c987 pushed to origin)
  - /scratch/diamant/chromsmf/models/chromsmf_s2_2ch_cnn_unet_attn_muon_ema_k9_dilated_uniform_100ep/csv/metrics.csv (Exp 0)
  - /scratch/diamant/chromsmf/models/chromsmf_s2_2ch_cnn_unet_attn_muon_ema_k9_dilated_uniform_100ep_pol2w8 (Exp 1)
  - /scratch/diamant/chromsmf/models/chromsmf_s2_2ch_ag_unet_attn_muon_ema_k9_dilated_uniform_100ep/csv/metrics.csv (Exp 2)
  - Slurm jobs 603014, 623408, 632710, 643516, 643849, 644095, 624515, 647951 (gpu-el8, EMBL Seneca)
tags:
  - smfnet
  - chromsmf
  - drosophila
  - pol2
  - multimodal-diffusion
  - training-run
  - ablation
  - alphagenome
---

# Summary

Two ablations against the Exp 0 baseline, plus polarity verification and a direct look
at generated reads — which produced the most useful finding of the session.

Upweighting the Pol II loss term 8x **buys ~1% on the Pol II channel and costs ~0.1% on
SMF** — the reallocation it is supposed to produce, consistent across all six metrics,
and far too small to be worth having (§2). A dead end, and informative as one. Replacing the task-trained CNN DNA encoder with a frozen
AlphaGenome trunk is **a draw on validation loss** (0.30715 vs 0.30480, slightly worse
on all six logged metrics) at 2.4x the wall time — but, crucially, **validation loss is
the wrong metric for judging a DNA encoder**, as
[the 2026-10-29 frozen-AlphaGenome note](../2026-10-29/frozen-alphagenome-encoder.md)
established on ONT mESC data, where val loss was a tie (0.29373 vs 0.29436) while
sampled-profile metrics clearly favoured AlphaGenome. **The decisive comparison for
Exp 2 has not been run** (see §4.1); this note does not conclude that AlphaGenome fails
on chromSMF.

Plotting real against generated reads on high-Pol II validation regions shows the Exp 0
model **reproduces the positional shape of both channels but compresses amplitude
toward the genome-wide mean** — it under-calls Pol II peaks, under-fills SMF
accessibility troughs, and over-protects flanks.

This note continues [the Exp 0 note](chromsmf-two-channel-loader-and-exp0-100ep.md),
whose Exp 0 numbers are the baseline throughout and two of whose Open Questions
(AlphaGenome encoder, `pol2_loss_weight`) are answered here.

Also recorded: a **MASK_TOKEN trap** in `sample()` that silently corrupts any rate
computed from generated reads, and two infrastructure constraints (this recipe needs
>40 GB of GPU memory; two runs on one node degrades epochs ~18x and caused an NFS
write failure).

# Key Points

- **Exp 1 (`pol2_loss_weight=8.0`) moves the Pol II channel in the intended direction
  by an amount too small to matter.** At matched epoch 99: `val/loss_pol2` 0.03237 vs
  the baseline's 0.03276 (1.2% better) and `lift_pol2_given_smf` +0.00308 vs +0.00279
  (10% better in relative terms), paid for with `val/loss_smf` 0.27252 vs 0.27225 (0.1%
  worse) and both SMF lifts ~2% worse. The trade is real and in the direction the
  reweighting predicts, but every term of it is ~0.0004 nats wide. Weighting is not
  what limits the Pol II channel.
- **Exp 2 (frozen AlphaGenome) is slightly worse on all six logged metrics** — total
  loss, both per-channel losses, all four cross-modal lifts — each by under 1%
  relative, at 11:44:18 vs the baseline's 04:58:15. **This is not yet a verdict.** All
  six are mask-rate-averaged likelihoods, which prior work shows are insensitive to the
  DNA encoder; the sampled-profile metrics that did separate the models on mESC have
  not been computed here (§4.1).
- **Per-channel losses are comparable across runs; `val/loss` is not.**
  `val/loss_smf` and `val/loss_pol2` are logged unweighted, so Exp 1 can be compared
  with the others despite its reweighted objective. `val/loss` cannot
  (Exp 1's 0.532 = `smf + 8 * pol2`), and `ModelCheckpoint` selects on that
  reweighted quantity.
- **Channel polarity is verified end to end against the source mBEDs.** SMF call 1 =
  unmethylated = protected; Pol II call 1 = methylated = Pol II present. Confirmed
  three ways (raw mBED state counts, loader output on the same window, TSS
  enrichment direction across 250 val regions).
- **`sample()` returns `MASK_TOKEN` (2), not -1, at assay-ineligible sites.** Treating
  anything `!= -1` as observed divides every generated rate by the eligible fraction.
  This produced a 10x error before it was caught.
- **The model damps amplitude.** Positional shape is right; extremes are pulled toward
  the genome-wide mean (SMF protection ~0.659 at non-TSS sites). Across 12 regions the
  SMF error is concentrated in the most accessible ones.
- **This recipe needs >40 GB of GPU memory** at `batch_size=256` x
  `reads_per_region=32`. It OOMs on a 24 GB 3090 and on a 40 GB A100.
- **Do not run two of these jobs on one node.** Epoch time went from ~3 min to 49-54
  min, and an NFS `OSError: [Errno 70]` killed Exp 1 at epoch 75.

# Details

## 1. Housekeeping: `4c0c987` pushed, W&B online

Commit `4c0c987` ("Keep the single-channel paths off the two-channel assay", reviewed
in the Exp 0 note) was pushed to `origin` — note that in the `SMFNet-chromsmf`
worktree there is **no `dev` remote**; `origin` *is* `kundajelab/SMFNet-dev`.

```text
ce55fd0..4c0c987  nd_chromsmf -> nd_chromsmf
```

`train_chromsmf_s2.sh` switched from forced-offline W&B to online
(`WANDB_MODE=${WANDB_MODE:-online}`). Compute nodes do have egress — checked with
`srun -p htc-el8 curl -sIL https://api.wandb.ai`, which returned HTTP 404, i.e. the
server answered. Runs now log to the `SMFNet` project under
`diamant-stanford-university`. CSV metrics still land in `$R/csv` regardless.

## 2. Exp 1: Pol II loss weighting (negative)

**Rationale.** At `pol2_loss_weight=1.0` the gradient is SMF-dominated: Exp 0 ended at
`loss_smf` 0.272 vs `loss_pol2` 0.033, a ratio of ~8.3. Setting the weight to 8.0
makes the two terms comparable in magnitude.

**Result: the intended trade happens, at a magnitude that does not matter.** Both runs
completed 100 epochs, so the clean comparison is epoch 99 against epoch 99 (for
reference, Exp 0's *best* epoch 84 reads `loss_smf` 0.27202 / `loss_pol2` 0.03274).

| epoch 99 | Exp 0 (`weight=1.0`) | Exp 1 (`weight=8.0`) | delta | relative |
| --- | --- | --- | --- | --- |
| `loss_smf` | 0.27225 | 0.27252 | +0.00027 | 0.1% worse |
| `loss_pol2` | 0.03276 | 0.03237 | −0.00039 | 1.2% better |
| `lift_pol2_given_smf` | +0.00279 | +0.00308 | +0.00029 | 10.4% better |
| `lift_pol2_given_smf_cre` | +0.00362 | +0.00392 | +0.00030 | 8.2% better |
| `lift_smf_given_pol2` | +0.01565 | +0.01541 | −0.00024 | 1.6% worse |
| `lift_smf_given_pol2_cre` | +0.01682 | +0.01650 | −0.00032 | 1.9% worse |

Every Pol II metric improved and every SMF metric degraded, which is exactly the
capacity reallocation an 8x weight is supposed to buy — so the knob *works*, in the
sense that it does what it says. It is simply not worth turning: the whole trade is
~0.0004 nats wide on both sides, and the relative gain looks largest
(10% on `lift_pol2_given_smf`) only because that lift is itself tiny. **The Pol II
channel's floor is not set by its weight in the objective**; a 10% relative gain on a
0.003-nat lift is not the difference between a channel that works and one that does
not. Read alongside that small lift, the more likely limit is how much of the Pol II
signal is predictable from sequence at all.

*(An earlier revision of this note, written while Exp 1 was still at epoch 78, said the
reweighting did "essentially nothing." With both runs at epoch 99 the directional
pattern above is consistent across all six metrics rather than absent. The practical
conclusion is unchanged; the characterization was wrong.)*

**Run history (messy, for the record).** Job 623408 trained epochs 0-75 over 05:56:11
and then **FAILED** with `OSError: [Errno 70] Communication error on send`, thrown by
Lightning's CSV logger writing `metrics.csv` to NFS `/scratch` — an infrastructure
error, not a training one (see §8). Resumed from `last.ckpt` (epoch 74) three times:
job 643516 OOMed on a 3090, job 643849 OOMed on an A100 (§8), and job 644095
**COMPLETED** on an H100 (gpu38) in 16:40:06, carrying the run from epoch 75 to 99 for
a merged total of 100 validation epochs. The tail is flat: `loss_smf` 0.27288 at epoch
74, 0.27264 at 90, 0.27252 at 99; `loss_pol2` 0.03238 / 0.03237 / 0.03237. The best
epoch by the (reweighted, non-comparable) `val/loss` is 99 at 0.53160.

The resume moves `csv/` aside rather than clobbering it, so the full trajectory spans
`csv_before_resume_<ts>/metrics.csv` plus `csv/metrics.csv`. A resume also starts a
**new W&B run**, so Exp 1's curve is split across several W&B entries; the CSVs are
the cleaner record.

## 3. AlphaGenome weights: provenance and licence

No weights existed on Seneca. Downloaded from the Hugging Face repo
[`gtca/alphagenome_pytorch`](https://huggingface.co/gtca/alphagenome_pytorch), which
the API reports as `gated: False, private: False` — **no token needed**.

```text
/scratch/diamant/alphagenome_pytorch/model_all_folds.safetensors
  920,635,044 bytes
  sha256 8c1cde573ba9f462e8aa91fd9c6e13ea6bd004857c429932d6c64db386e13595
```

The sha256 was verified against the value HF's `paths-info` API reports for the same
blob. The repo also holds per-fold files (`model_fold_{0,1,2,3}.safetensors`);
`model_all_folds` is the one used here.

**Licence, which propagates into checkpoints.** The repo's `LICENSE` is one line:

> The model parameters, output, and any derivatives thereof remain subject to Google
> DeepMind's AlphaGenome Model Terms
> (https://deepmind.google.com/science/alphagenome/model-terms)

Those terms are non-commercial and restrict publishing derived checkpoints. **A
chromSMF checkpoint trained with these weights physically contains them** (see §4), so
it inherits the restriction. The [frozen AlphaGenome note](../2026-10-29/frozen-alphagenome-encoder.md)
records that the AlphaGenome team was being contacted about this use case; outcome
still unknown as of writing.

### 3.1 Weights are embedded in checkpoints, not referenced

Worth stating plainly because it is counterintuitive for a frozen encoder:

- **In git:** nothing. The repo carries `src/smf_net/alphagenome.py` (the loader) and a
  train-time CLI path (`alphagenome_weights=`). No weights are committed.
- **In checkpoints:** the full encoder, **twice**. Measured on CPU, the encoder's
  `state_dict()` is 80 tensors / 359,950,336 bytes / 89,972,992 params, and
  `requires_grad_(False)` leaves that **byte-identical** — freezing does not remove
  parameters from `state_dict()`. On top of that, `ForeachEMAWeightAveraging` stores
  both `state_dict` (EMA) and `current_model_state` (live), so each checkpoint holds
  two copies.
- **No stored pointer.** `hyper_parameters` carries `alphagenome_lr_mult`,
  `alphagenome_frozen` and `alphagenome_trainable_blocks`, but **not** the weights
  path. The embedded copy is the only record of which weights were used.

Measured cost: ~1.08 GB per AG checkpoint and ~13 GB per run, against 362 MB per
CNN checkpoint. (An earlier estimate of "roughly 5 GB per run" in conversation was
wrong; these are the measured figures.)

## 4. Exp 2: frozen AlphaGenome encoder (negative)

A controlled ablation: identical to Exp 0 in every respect
(`pol2_loss_weight` left at its 1.0 default, same splits, same 100 epochs, same batch
geometry) except `dna_encoder_type=alphagenome`.

**Smoke test first** (`smoke_chromsmf_ag`, 8 train / 4 val batches, 1 epoch,
`WANDB_MODE=offline`), which established two things that were otherwise unverified:

- The AG encoder **composes with** `input_channels=6` / `output_channels=2`.
- It **fits** at the full `batch_size=256` x `reads_per_region=32` on an 80 GB H100,
  so the comparison needed no change to batch geometry.

Parameter split confirms the encoder is present and frozen:

```text
8.6 M     Trainable params
90.0 M    Non-trainable params
98.5 M    Total params
394.193   Total estimated model params size (MB)
```

The 90.0 M matches the measured 89,972,992. Note the encoder **replaces** the CNN DNA
encoder rather than adding to it, so trainable params *drop* from the baseline's
~23 M to 8.6 M.

**Weights verified loaded, not randomly initialised.** A parameter count looks
identical either way, and a silently random-initialised encoder would make the whole
ablation meaningless, so the smoke checkpoint's encoder tensors were compared against
the source file: **80/80 matched by name, 80/80 bitwise identical**. They also came
through a training step unchanged, which independently confirms freezing works.

**Result (job 632710, COMPLETED, 11:44:18, 100 epochs):**

| Run | best ep | `val/loss` | `loss_smf` | `loss_pol2` |
| --- | --- | --- | --- | --- |
| Exp 0 — CNN baseline | 84 | **0.30480** | **0.27202** | **0.03274** |
| Exp 2 — frozen AlphaGenome | 98 | 0.30715 | 0.27400 | 0.03310 |

| Cross-modal lift (epoch 99) | Exp 0 CNN | Exp 2 AG | delta |
| --- | --- | --- | --- |
| `lift_smf_given_pol2` | +0.01565 | +0.01471 | -0.00094 |
| `lift_smf_given_pol2_cre` | +0.01682 | +0.01588 | -0.00093 |
| `lift_pol2_given_smf` | +0.00279 | +0.00265 | -0.00014 |
| `lift_pol2_given_smf_cre` | +0.00362 | +0.00345 | -0.00018 |

**Worse on all six metrics**, each by under 1% relative — six out of six in the same
direction, which is harder to attribute to noise than any one number would be.

Exp 2's `val/loss` was still declining monotonically at epoch 99 (best at 98) while the
baseline peaked at 84, so the AG model converges more slowly and a longer run would
close some of the gap — though not plausibly all 0.0024 of it.

### 4.1 Why this is *not* a verdict: the metrics above are the insensitive ones

**All six metrics are mask-rate-averaged likelihoods, and prior work on this exact
substitution says they do not measure what a DNA encoder changes.**

[The 2026-10-29 frozen-AlphaGenome note](../2026-10-29/frozen-alphagenome-encoder.md)
ran the same swap on ONT mESC data and found:

| | baseline | frozen AlphaGenome |
| --- | --- | --- |
| `val/loss` | 0.29436 | 0.29373 |
| `pearson_matched` (sampled) | 0.731 | **0.760** |

Validation loss was a **tie** (AG ahead by 0.0006), while the sampled-profile metric
separated the models decisively, closing 70-80% of the gap to the ATAC-conditioned
model. That note's explanation, which it labels inferred: val loss averages over mask
rates and is dominated by the low-mask-rate regime, where the model predicts from the
read's own visible calls; **sampling starts from fully masked reads and therefore
depends entirely on the DNA conditioning**, which is where a pretrained encoder can
help. It also found no sign of underfitting from freezing.

So Exp 2's result here — a val-loss near-tie, marginally in the baseline's favour — is
*the same shape of result* that preceded a clear sampling win on mESC. **The
comparison that would decide it has not been run on chromSMF.** Nothing in §4 licenses
the conclusion that AlphaGenome fails on this assay.

What to run (concretely): the §7 generated-vs-real analysis is already a
sampling-based measurement, so the direct test is to regenerate those 12 regions from
Exp 2's best checkpoint (`--ckpt .../chromsmf_s2_2ch_ag_.../epoch98-*.ckpt`) and compare
per-region profile correlation and amplitude compression against Exp 0's. That is one
GPU job of about 20 minutes, using the script already written.

Two further qualifications:

- **Only the frozen encoder was tested.** `alphagenome_trainable_blocks` and
  `alphagenome_lr_mult` exist and are untested.
- **AlphaGenome was trained on human and mouse; this is Drosophila.** A frozen
  mammalian trunk transferring poorly to fly sequence is plausible and mundane, but
  *inferred, not tested* — and it sits awkwardly beside
  [the cardioid 1 Mb AG ablation](../2026-12-21/cardioid-1mb-ag-and-bm-ablations.md),
  where AlphaGenome features (used as long-range context rather than a local encoder)
  produced large gains in this model family.

## 5. Channel polarity, verified against the source mBEDs

Before interpreting any figure, polarity was checked independently of the converter,
because every downstream claim inverts if it is wrong. Three checks (job 624515,
`scripts/check_polarity.py`):

**(a) Raw mBED states over `chr2R:10,541,601-10,542,625`**, via
`data_preparation/chromSMF/mbed_io.py`:

| channel | calls | m | u | x | m/(m+u) |
| --- | --- | --- | --- | --- | --- |
| SMF | 56,110 | 37,551 (66.92%) | 13,676 (24.37%) | 4,883 (8.70%) | **0.7330** |
| Pol II | 178,527 | 10,144 (5.68%) | 141,215 (79.10%) | 27,168 (15.22%) | **0.0670** |

**(b) The same window through the loader:** SMF `P(call = 1 | observed)` = **0.2643**,
Pol II = **0.0729**.

SMF's 0.2643 is the complement of the source's 0.7330 methylated, so **SMF call 1 = u =
protected**. Pol II's 0.0729 matches the source's 0.0670 directly, so **Pol II call 1 =
m = A methylated = Pol II present**. Residuals are expected: the loader serves
plus-strand reads only and masks to eligible sites.

**(c) TSS vs non-TSS across 250 val regions** — the biological direction test:

| | at TSS | non-TSS | ratio |
| --- | --- | --- | --- |
| SMF `P(protected)` | 0.5964 (n=434,707) | 0.6591 (n=2,421,902) | **0.905** |
| Pol II `P(present)` | 0.0248 (n=1,377,983) | 0.0191 (n=7,861,775) | **1.298** |

Protection falls at TSSs and Pol II rises — both the direction the data-assessment
note's independent bulk measurements require (1.53x SMF accessibility peak, 2.52x Pol
II at S2 TSSs). Magnitudes are smaller here because the mask is the whole +-500 bp
interval, which dilutes the peak.

**A useful by-product: genome-wide SMF protection is ~0.659 at non-TSS sites.** That
reframes individual regions — the first region plotted (0.264 protected) is unusually
*accessible*, not unusually protected, and it dissolves an apparent clash with the
0.280 per-read methylation figure in the data-assessment note, which is a
genome-average and not the complement of any one window.

## 6. The MASK_TOKEN trap

`SMFNet.sample()` initialises `x_t = torch.full(x_shape, MASK_TOKEN, ...)`, fills only
at `valid_mask`, and **returns raw `x_t`** (`src/smf_net/model.py:1397-1549`). So an
assay-ineligible site comes back as `MASK_TOKEN` (**2**), not `-1`.

Any analysis treating `!= -1` as "observed" therefore counts ineligible sites as
observed zeros, dividing every rate by the eligible fraction. In practice this reported
generated SMF protection as **0.0422** against a true 0.4321, and generated Pol II as
0.0185 against 0.0635 — roughly a 10x error — while `BoundaryNorm` clipped the 2s to
the top colour and painted read rasters nearly solid black. The contradiction between
"4% rate" and "near-black raster" is what exposed it.

The guard now used in both plotting scripts:

```python
gen = np.where(gen == MASK_TOKEN, -1, gen).astype(np.int8)
bad = set(np.unique(gen)) - {-1, 0, 1}
if bad:
    raise SystemExit(f"generated calls outside {{-1, 0, 1}} after unmasking: {sorted(bad)}")
```

**Why this will bite again:** the existing cardioid `plot.py` hides the problem by
accident. Its `np.where(out == -1, -1, 1 - out)` maps `2 -> -1` as a side effect of a
polarity flip. chromSMF needs no flip (§5), so the tokens come straight through. Any
new analysis script written against chromSMF starts exposed.

## 7. Real vs generated reads: the model damps amplitude

Twelve chr2R validation regions, ranked by real Pol II methylation rate, sampled from
the Exp 0 best checkpoint (`epoch84-step12580.ckpt`, 256 reads, 32 sampling steps).

![Real vs generated SMF and Pol II on the highest-Pol II chr2R validation region](chromsmf-pol2-weighting-alphagenome-ablation-and-generated-reads/real_vs_generated_page1.png)

*The model places the SMF accessibility trough and the Pol II peak at the right
positions but reaches only about half their depth, over-protecting the right flank —
page 1 of 12 from the multipage PDF.*

| Page | Region (chr2R) | reads | Pol II real -> gen | SMF real -> gen |
| --- | --- | --- | --- | --- |
| 1 | 13,337,633 | 260 | 0.0986 -> 0.0608 | 0.318 -> **0.489** |
| 2 | 14,175,265 | 247 | 0.0657 -> 0.0735 | 0.263 -> **0.331** |
| 3 | 16,124,961 | 242 | 0.0606 -> 0.0538 | 0.445 -> 0.431 |
| 4 | 11,605,025 | 268 | 0.0577 -> 0.0788 | 0.432 -> 0.410 |
| 5 | 12,590,113 | 278 | 0.0552 -> 0.0510 | 0.463 -> 0.490 |
| 6 | 16,014,369 | 244 | 0.0535 -> 0.0566 | 0.641 -> 0.623 |
| 7 | 22,844,449 | 118 | 0.0514 -> **0.0196** | 0.667 -> 0.649 |
| 8 | 9,929,761 | 215 | 0.0505 -> 0.0468 | 0.377 -> **0.505** |
| 9 | 13,978,657 | 297 | 0.0495 -> 0.0607 | 0.509 -> 0.543 |
| 10 | 10,875,937 | 234 | 0.0488 -> 0.0520 | 0.627 -> 0.638 |
| 11 | 11,297,825 | 158 | 0.0484 -> 0.0549 | 0.536 -> 0.509 |
| 12 | 9,606,177 | 218 | 0.0478 -> 0.0513 | 0.608 -> 0.602 |

**Two views of one phenomenon.**

*Across regions:* SMF error is concentrated in the most accessible regions. Pages 1, 2
and 8 (real protection 0.26-0.38, far below the genome-wide 0.659) are over-protected
by +0.07 to +0.17. Pages 6, 7, 10 and 12 (real 0.61-0.67, near the genome-wide value)
are tracked to within +-0.02.

*Within a region* (page 1, the figure above): real protection drops to 0.1-0.2 across
-350 to +60 and the model puts the trough in the same place but only reaches 0.25-0.35;
in the right flank real sits at 0.25-0.35 while generated runs 0.55-0.65. Real Pol II
peaks above 0.36 at -300 to -100; generated peaks at the same position at ~0.20.

So the model is **not wrong about where features are — every feature is damped**
toward the mean. That is consistent with the small cross-modal lifts (+0.016 SMF,
+0.003 Pol II): it has learned average profile shape from sequence without enough
confidence to commit to extremes.

Pol II is within +-0.02 on nine of twelve regions, with a mix of over- and under-calls
rather than a consistent bias. Page 7's large under-call (0.0514 -> 0.0196) is the
region with the fewest reads (118), so part of that gap may be noise in the real
estimate rather than model error.

**Caveat on region selection:** regions are chosen by *real* Pol II rate, which biases
toward unusually open, Pol II-rich loci. The SMF over-protection above is partly a
consequence of that selection, not twelve independent failures.

### 7.1 A plotting detail worth keeping

At `sigma = 3` bp the SMF trace initially **shattered into disconnected fragments**.
Cause: SMF is callable only at CpG/GpC (~5-10% of positions, ~10-20 bp apart), so a
3 bp kernel spanning +-9 bp often contains no observed site, yielding NaN and a visual
gap. Pol II is immune (A sites are ~29% of positions). The fix plots only the finite
points, connecting the trace across empty sites rather than restoring smoothing:

```python
m_real, m_gen = np.isfinite(p_real), np.isfinite(p_gen)
ax.plot(x[m_real], p_real[m_real], color=REAL, lw=1.3, ...)
```

The tradeoff is that segments between callable sites are drawn rather than measured.

## 8. Infrastructure constraints (both cost real time)

**This recipe needs >40 GB of GPU memory** at `batch_size=256` x
`reads_per_region=32`:

| GPU | capacity | in use at failure | failed allocation |
| --- | --- | --- | --- |
| RTX 3090 (gpu36) | 23.56 GiB | 23.29 GiB | 320 MiB |
| A100 (gpu26) | 39.49 GiB | 38.20 GiB | 1.50 GiB |

Both died inside Inductor's Triton autotuning, which clones kernel arguments to
benchmark them and so spikes above steady-state training. In `gpu-el8` that leaves the
H100 node (gpu38, 8x 80 GB) and the Blackwell nodes; an L40s at 48 GB is marginal and
untested. **Note `gpu38` is the only H100 node**, so `--exclude=gpu38` with
`--gres=gpu:H100:1` fails outright with `Requested node configuration is not available`.

**Do not run two of these jobs on one node.** Exp 1 and Exp 2 both landed on gpu38
(each with its own H100, so this was node-level CPU and NFS contention, not GPU
contention). Epoch time degraded from the baseline's ~3 min to **49-54 min** (~18x),
and Exp 1 then died at epoch 75 with the NFS `Errno 70` write failure. `/scratch` was
also at **99%** (21 T free of 1.1 P) — shared-filesystem pressure not of our making;
this project's own usage is 46 G.

Both effects were self-inflicted and avoidable: Exp 2 was submitted while Exp 1 was
running, and then two further attempts were spent trying to dodge gpu38 rather than
simply requesting the H100 the recipe was validated on.

# Reproducing this

```bash
# Everything below runs from the chromsmf worktree on EMBL Seneca.
CODE=/home/diamant/repos/SMFNet-chromsmf
R=/scratch/diamant/chromsmf

# --- AlphaGenome weights (no HF token needed) ---
mkdir -p /scratch/diamant/alphagenome_pytorch && cd /scratch/diamant/alphagenome_pytorch
curl -sL -o model_all_folds.safetensors \
  https://huggingface.co/gtca/alphagenome_pytorch/resolve/main/model_all_folds.safetensors
sha256sum model_all_folds.safetensors
# expect 8c1cde573ba9f462e8aa91fd9c6e13ea6bd004857c429932d6c64db386e13595

# --- Exp 1: Pol II loss weighting (job 623408, resumed as 644095) ---
sbatch -p gpu-el8 -A krebs --gres=gpu:H100:1 --cpus-per-task=8 --mem=96G -t 1-00:00:00 \
  --wrap "$R/train_chromsmf_s2.sh chromsmf_s2_2ch_cnn_unet_attn_muon_ema_k9_dilated_uniform_100ep_pol2w8 \
          model.cfg.pol2_loss_weight=8.0"
# The script's RESUME block picks up $R/models/<run>/last.ckpt automatically and moves
# csv/ aside, so re-running the same command after a failure resumes rather than restarts.

# --- Exp 2: frozen AlphaGenome, controlled against Exp 0 (job 632710) ---
# Smoke first; it is the only check that the encoder composes with 2 channels and fits.
WANDB_MODE=offline srun -p gpu-el8 -A krebs --gres=gpu:H100:1 --cpus-per-task=8 --mem=96G -t 1:00:00 \
  $R/train_chromsmf_s2.sh smoke_chromsmf_ag \
    model.cfg.cnn_config.dna_encoder_type=alphagenome \
    alphagenome_weights=/scratch/diamant/alphagenome_pytorch/model_all_folds.safetensors \
    +trainer.limit_train_batches=8 +trainer.limit_val_batches=4 trainer.max_epochs=1
sbatch -p gpu-el8 -A krebs --gres=gpu:H100:1 --cpus-per-task=8 --mem=96G -t 3-00:00:00 \
  --wrap "$R/train_chromsmf_s2.sh chromsmf_s2_2ch_ag_unet_attn_muon_ema_k9_dilated_uniform_100ep \
          model.cfg.cnn_config.dna_encoder_type=alphagenome \
          alphagenome_weights=/scratch/diamant/alphagenome_pytorch/model_all_folds.safetensors"

# --- Verify the AG weights actually loaded (not random init) ---
cd $CODE && pixi run -e cpu python $R/scripts/verify_ag_loaded.py
# expect: matched by name 80/80   bitwise equal 80/80

# --- Polarity check (job 624515; CPU only) ---
sbatch -p htc-el8 -A krebs --cpus-per-task=4 --mem=24G -t 1:00:00 \
  --wrap "cd $CODE && pixi run -e cpu python $R/scripts/check_polarity.py"

# --- The multipage figure (job 647951) ---
sbatch -p gpu-el8 -A krebs --gres=gpu:1 --cpus-per-task=6 --mem=48G -t 1:30:00 \
  --wrap "cd $CODE && CONDA_OVERRIDE_CUDA=12 pixi run python \
          $R/scripts/plot_chromsmf_reads_multi.py \
          --out $R/figures/real_vs_generated_high_pol2_regions.pdf \
          --regions 12 --reads 256 --sample-steps 32 --scan 600 --show-reads 40 \
          --sigma 3 --png-pages 2"
```

Durable scripts (not in the repo; they live on `/scratch` because the session
scratchpad is node-local and invisible to Slurm):

- `/scratch/diamant/chromsmf/scripts/plot_chromsmf_reads_multi.py` — the multipage PDF
- `/scratch/diamant/chromsmf/scripts/plot_chromsmf_reads.py` — the single-region figure
- `/scratch/diamant/chromsmf/scripts/check_polarity.py` — the three polarity checks
- `/scratch/diamant/chromsmf/scripts/verify_ag_loaded.py` — AG weight verification

Outputs: `/scratch/diamant/chromsmf/figures/real_vs_generated_high_pol2_regions.pdf`
(13 pages: 12 regions + a summary table).

# Related Notes

- [Two-channel chromSMF loader review and Exp 0](chromsmf-two-channel-loader-and-exp0-100ep.md):
  the baseline every comparison here is against, and the source of the two Open
  Questions this note answers.
- [Drosophila Pol II + SMF joint modeling data assessment](../2026-12-23/drosophila-pol2-smf-joint-modeling-data-assessment.md):
  the figwig v2/v3 format spec, the polarity mapping checked in §5, and the bulk TSS
  enrichment figures used as the independent direction test.
- [Frozen AlphaGenome encoder](../2026-10-29/frozen-alphagenome-encoder.md): **the note
  that reframes §4.** On ONT mESC the same frozen-encoder swap was a val-loss tie but a
  clear sampled-profile win, and it explains why: val loss is dominated by low-mask-rate
  prediction from a read's own visible calls, while sampling depends entirely on the DNA
  conditioning. Also the source of the AlphaGenome licence position in §3.
- [Cardioid 1 Mb AG and b_m ablations](../2026-12-21/cardioid-1mb-ag-and-bm-ablations.md):
  a *different* use of AlphaGenome (precomputed 1 Mb `TransformerTower` embeddings into
  coarse FiLM, not a local encoder swap) that dramatically improved accessibility and
  lineage specificity — evidence that AlphaGenome features can help this model family
  when supplying long-range context.
- [Project index](../README.md)

# Open Questions

- **Does frozen AlphaGenome help chromSMF at sampling time?** **The open question this
  session should have closed.** §4 measured only mask-rate-averaged likelihoods, which
  [the mESC note](../2026-10-29/frozen-alphagenome-encoder.md) shows are insensitive to
  the DNA encoder. Re-running the §7 figure from Exp 2's `epoch98` checkpoint and
  comparing profile correlation against Exp 0 is ~20 GPU-minutes with the existing
  script, and is the next thing to do.
- **Does unfreezing AlphaGenome help?** §4 tests only the frozen trunk;
  `alphagenome_trainable_blocks` and `alphagenome_lr_mult` are untested. The
  human/mouse-to-Drosophila transfer hypothesis is inferred, not measured.
- **What actually limits the Pol II channel?** Not loss weighting (§2) — that one is
  solid, since Exp 1 and Exp 0 are compared on the same unweighted per-channel loss.
  The DNA encoder is *not* ruled out, for the reason in §4.1. Remaining candidates:
  intrinsic predictability from sequence, the read-level architecture, or 0.033 being
  near a noise floor set by DiMeLo's false-positive rate. None is measured.
- **Is amplitude compression fixable?** §7 identifies the failure mode but not a
  remedy. Worth testing: more sampling steps, a different noise schedule, or
  classifier-free-style guidance at inference. No experiment yet.
- Carried forward unchanged from the Exp 0 note: the JASPAR Pol II control gap blocking
  motif marginalization; the three multi-channel gaps in `evaluation/cre_pairs.py`,
  `evaluation/position.py` and `flank_baselines`; `val/loss` being the wrong
  early-stopping criterion when `lift_smf_given_pol2` is still rising; nothing
  validated on `chr3L`; and no embryo data in any run so far.

# Sources

- `/home/diamant/repos/SMFNet-chromsmf`, branch `nd_chromsmf`, commit `4c0c987`
- Exp 0 metrics: `/scratch/diamant/chromsmf/models/chromsmf_s2_2ch_cnn_unet_attn_muon_ema_k9_dilated_uniform_100ep/csv/metrics.csv`
- Exp 1 metrics: `/scratch/diamant/chromsmf/models/chromsmf_s2_2ch_cnn_unet_attn_muon_ema_k9_dilated_uniform_100ep_pol2w8/{csv_before_resume_*,csv}/metrics.csv`
- Exp 2 metrics: `/scratch/diamant/chromsmf/models/chromsmf_s2_2ch_ag_unet_attn_muon_ema_k9_dilated_uniform_100ep/csv/metrics.csv`
- AlphaGenome weights: [`gtca/alphagenome_pytorch`](https://huggingface.co/gtca/alphagenome_pytorch) on Hugging Face; [AlphaGenome Model Terms](https://deepmind.google.com/science/alphagenome/model-terms)
- Source mBEDs recorded per chromosome in `<chrom>.meta.json` (`smf_mbed` / `pol2_mbed`) under `/g/krebs/cdoyle/DrosEmbryo_SMF_analysis/`
- Slurm jobs (EMBL Seneca, account `krebs`): 603014 (Exp 0), 623408 + 643516 + 643849 + 644095 (Exp 1), 632710 (Exp 2), 624515 (polarity), 646826 + 647553 + 647951 (figures)
