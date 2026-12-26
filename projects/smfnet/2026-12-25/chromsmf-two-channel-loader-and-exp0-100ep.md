---
title: "Two-channel chromSMF loader review and Exp 0: a 100-epoch joint SMF + Pol II model on S2, with measured cross-modal lift in both directions"
date: 2026-12-25
project: smfnet
agent: Claude Opus 5 (Claude Code, EMBL Seneca)
status: draft
sources:
  - /home/diamant/repos/SMFNet-chromsmf (branch nd_chromsmf, commits 1044b77, ce55fd0, 4c0c987)
  - /scratch/diamant/chromsmf/models/chromsmf_s2_2ch_cnn_unet_attn_muon_ema_k9_dilated_uniform_100ep/csv/metrics.csv
  - Slurm job 603014 (gpu-el8, H100, EMBL Seneca)
tags:
  - smfnet
  - chromsmf
  - drosophila
  - pol2
  - multimodal-diffusion
  - training-run
---

# Summary

The two-channel chromSMF path is implemented, tested, and has produced its first
trained model. All work in this note ran on **EMBL Seneca**.

Three commits now sit on `nd_chromsmf`: `1044b77` hardens the converter's strand
checks, `ce55fd0` adds the two-channel loader, the independent per-modality masking
objective, cross-modal lift diagnostics, conditional sampling and a uniform dm6 tiler,
and `4c0c987` (mine) keeps the single-channel code paths off the new assay and repairs
the tests. Registering `chromsmf_cg_gc_a` in `ASSAYS` had broken **31 tests**, all of
them single-channel sweeps that parametrize over `sorted(ASSAYS)` and then index a
`(..., K, L)` valid mask by position; the suite is back to **441 passed, 18 skipped, 0
failed**. Two of those failures were not test artifacts: `assay_site_counts` was
silently returning **0** for the new assay because it sliced the channel axis, and the
JASPAR marginalization controls do **not** preserve the Pol II channel's site count
(`AAAAAAAA` has control `TTTTTTTT`: 8 adenines against 0). Both are now fixed or
pinned.

**Exp 0** — the 100-epoch recipe from
[the cardioid scratch-training note](../2026-12-19/cardioid-ci-regions-and-scratch-training.md),
adapted to two channels and to what Seneca has — ran as Slurm job **603014** on an H100
and finished `COMPLETED` in **4 h 58 m** (177 s train + 74 s val per epoch). Best
`val/loss` **0.30480** at epoch 84; final 0.30506 (smf 0.27225, pol2 0.03276).

The headline result is that **conditioning on either channel measurably helps the
other, and more so at CREs**. Lift (loss with the partner fully masked minus loss with
it fully revealed, on identical masks) ends at **+0.01565 nats/site for SMF given Pol
II** and **+0.00279 for Pol II given SMF**, rising to **+0.01682** and **+0.00362**
respectively when restricted to CAGE TSS windows. Normalized to each channel's own
loss that is 5.7% and 8.5% — so Pol II is the more partner-sensitive channel, the
opposite of what the absolute nats suggest. The SMF-given-Pol II lift was still
climbing at epoch 99 and had not saturated.

# Key Points

- **The suite is green and the fixes were real.** 441 passed / 18 skipped / 0 failed
  after `4c0c987`. `pixi run lint` had been clean all along — only formatting and the
  new assay's blast radius were wrong. Every pre-fix failure but one carried the
  `chromsmf_cg_gc_a` parameter, so no existing assay regressed.
- **`assay_site_counts` was silently wrong, not loudly wrong.** It did
  `get_valid_mask(dna, assay)[:, 1:-1]`, which on a `(1, 2, L)` mask slices the
  *channel* axis and returns 0. Fixed to `[..., 1:-1]`, which is correct at any
  channel rank. This is the failure mode to watch for across the rest of
  `evaluation/`.
- **The JASPAR controls do not control the Pol II channel.** The `AT-only` motif is
  `AAAAAAAA` with control `TTTTTTTT`: matched for `fiberseq_m6a` (A-or-T, 8 vs 8) but
  8 vs 0 for chromSMF's A-only Pol II channel. Marginalizing Pol II needs its own
  controls. Pinned in `test_at_only_control_is_not_a_pol2_control` so a controls
  rebuild has to face it.
- **Three multi-channel gaps remain open** (reported, deliberately not fixed in
  `4c0c987`): `evaluation/cre_pairs.py:328` and `evaluation/position.py:130` use
  `get_valid_mask(...)[:, None]`, wrong at 2 channels; `flank_baselines` has no
  `SITE_TYPES` entry so positional baselines are unavailable (it fails loudly, which is
  fine); and `_get_multichannel_loss` never calls `_accumulate_mask_rate_bins`, making
  `log_mask_rate_bins` a silent no-op for chromSMF.
- **The hardened converter agrees with the data already on disk.** Running the new
  `verify_chromsmf_figwig.py --fasta` against `v3_S2_DMSO/chr4.fw` matched 300/300 SMF
  and 299/300 Pol II molecules with every sampled call round-tripping, and all three
  builds report `strand_unknown: 0` across their `.meta.json` sidecars. The tightened
  `infer_strand` (now `n_plus == len(bases)`, not `n_plus and not n_minus`) therefore
  does not contradict the recorded `reverse` column — **no reconversion needed**.
- **Exp 0 trained stably.** 23.4 M params, 37,639 train regions and 12,031 val regions
  surviving the 32-molecule / 16-per-strand spanning filter, no divergence, and final
  train 0.30245 against val 0.30506 — no overfitting at 100 epochs.
- **Both lifts are positive and neither collapsed.** The transient spike at epoch 5–6
  and the dip through the end of warmup (epoch 10) are warmup artifacts; from epoch ~15
  both curves rise. *(An earlier in-session reading of the epoch-9 dip as "the lifts
  are declining" was wrong, and is corrected here.)*
- **Pol II is harder at CREs, SMF is not.** Final `loss_pol2_cre` 0.03885 vs
  `loss_pol2_bg` 0.03177; SMF is flat (0.26987 vs 0.27267). That is the expected shape:
  CREs are where the Pol II channel has entropy to model rather than near-constant
  absence.
- **`pol2_loss_weight=1.0` leaves the gradient SMF-dominated** (0.272 vs 0.033). The
  obvious next experiment is raising it; at under 5 h per run that is cheap.

![Cross-modal lift over 100 epochs, genome-wide and at CAGE TSS windows](chromsmf-two-channel-loader-and-exp0-100ep/cross_modal_lift.png)

*Both directions of cross-modal lift stay positive after warmup and rise to the end of
training, with CRE windows above genome-wide throughout; note the ~5x difference in
y-scale between the two panels.*

# Details

## 1. What landed on `nd_chromsmf`

The worktree was two commits behind `origin/nd_chromsmf` at the start of the session.
`git pull --ff-only` brought in both, one of which was not mentioned in the handoff
summary at all.

| Commit | What it does | Diffstat |
| --- | --- | --- |
| `1044b77` | Harden converter strand checks, update verifier, sync README | 6 files, +193/−147 |
| `ce55fd0` | Two-channel loader, independent masking objective, conditional sampling, dm6 tiler | 7 files, +1264/−65 |
| `4c0c987` | Keep the single-channel paths off the two-channel assay (mine) | 9 files, +98/−54 |

`4c0c987` is **committed locally and not yet pushed** (`nd_chromsmf` is ahead 1).

### 1.1 Review of the loader and objective (`ce55fd0`)

Checked against the format spec in
[§7.1 of the data-assessment note](../2026-12-23/drosophila-pol2-smf-joint-modeling-data-assessment.md),
and found correct:

- **Value decode.** `MoleculeLanes.calls` does
  `smf_code = (values % 3) - 1`, `pol2_code = (values // 3) - 1`, then masks each
  channel by `inside & has_<channel>[molecules, None]`. That matches
  `value = smf + 3 * pol2` with the code-minus-one convention, and it keeps the
  `has_pol2` distinction between "no Pol II bound" and "no Pol II assay".
- **Per-channel loss normalization.** `_get_multichannel_loss` draws an independent
  masking time per channel and normalizes each by *its own* valid-site count
  (`ch_loss = weighted[:, :, k].sum() / valid_mask[:, :, k].float().sum()`), which is
  the same convention as the single-channel path at `model.py:656`. Combined as
  `loss_smf + pol2_loss_weight * loss_pol2`; `val/loss` is exactly their sum, confirmed
  numerically in the smoke test.
- **Token layout.** `_encode_smf_tokens`'s 4D branch permutes to
  `(bsz, reads, channels * classes, length)` — channel-major — which matches
  `cnn.py`'s `view(B, k, 3, L)`. Round-trip consistent.
- **Conditional sampling.** `sample(given=...)` removes the given positions from
  `valid_mask` (`valid_mask = valid_mask & ~clamped`), so
  `tau_leap_sample_step`'s `revealed = (x_t != MASK_TOKEN) & valid_mask` cannot re-mask
  them. Sound.
- **Canonical strand (Option A) in the loader.** `_canonical_calls` reverse-complements
  the DNA, flips the calls, then re-masks by `get_valid_mask`;
  `reverse_complement_dna_and_smf` plain-flips (no code remap) when
  `target_rule == "at" or spec.canonical_strand`, which is right because the chromSMF
  channels are stored in genomic coordinates with a true `reverse` flag. Val and test
  evaluate both orientations (`2 * N` items) via `_StrandWidthKeys`.

Two behaviours worth recording because they are easy to misread later, neither a bug:

- `read_masked`'s `observed` mask is the **union across channels**
  (`x[:, :3*k].view(B, k, 3, L)[:, :, :2].sum((1, 2)).clamp_max(1.0)`). Deliberate: the
  SMF and Pol II eligible sites are nearly disjoint, so a per-channel observed mask
  would make most positions unobserved for one channel.
- `_training_offset_canonical` silently flips to the other strand when the drawn one is
  empty at that offset. Reasonable, but it means per-strand balance is approximate, not
  exact.

`output_conv_matmul` is gated on `output_channels == 1` (`cnn.py:1552`) and is therefore
**inactive** for this model — the recipe's `output_conv_matmul=true` would be ignored,
so Exp 0 omits it.

### 1.2 Review of the converter hardening (`1044b77`)

- `MAX_LANES` 512 → 4096 in `chromsmf_figwig.py`, matching the `--max-lanes` default
  already adopted in §9.4 of the data-assessment note. `LaneWriter.add` now returns a
  bool and the counters moved *after* the call, so lane-cap drops no longer inflate the
  `both` / `smf_only` tallies.
- `--slack` and `--max-lanes` are range-checked; `chrom_sequence` now raises instead of
  silently disabling strand inference when handed a `.sizes`/`.txt` file.
- `infer_strand` tightened from `n_plus and not n_minus` to `n_plus == len(bases)`, and
  a Pol II record whose own strand cannot be confirmed is now dropped rather than
  inherited from its SMF partner.
- `verify_chromsmf_figwig.py --fasta` verifies each molecule's recorded strand against
  the reference.

**I checked whether this invalidates the v3 build on `/scratch`. It does not** — see
Key Points. A correction to an earlier in-session claim of mine: the data-assessment
note's §7.1 is **not** stale on `MAX_LANES`; it already documents the 4,096 default.

## 2. The 31 test failures, and what they were telling us

`pixi run check` first failed on formatting alone (5 files, fixed with `pixi run fmt`).
Then `pixi run test` gave **31 failed, 436 passed, 18 skipped**:

| Test | Count |
| --- | --- |
| `test_item_calls_land_exactly_on_eligible_sites` | 14 |
| `test_cropped_region_keeps_exactly_the_sites_eligible_in_the_window` | 7 |
| `test_training_item_matches_drawn_jitter_rc_and_reads` | 6 |
| `test_rc_augmentation_defaults_to_assay_and_can_be_overridden` | 1 |
| `test_rc_preserves_calls_and_round_trips` | 1 |
| `test_assay_site_counts_use_neutral_flanks` | 1 |
| `test_chromsmf_config_validates_channels` | 1 |

The first five groups share one cause: they sweep `sorted(ASSAYS)`, build a sparse
single-channel H5 dataset, and reach `_filter_smf_columns_for_assay`'s
`get_valid_mask(dna, assay_type)[positions]` (`data.py:303` after the fix), which on a
`(2, L)` mask indexes the channel axis →
`IndexError: index 2 is out of bounds for dimension 0 with size 2`.

The sparse column layout has **no channel axis at all**; multi-channel assays load
through `figwig_data` instead. So rather than teach the sparse path to handle a channel
rank it cannot represent, `_filter_smf_columns_for_assay` now refuses:

```python
if _get_assay_spec(assay_type).num_channels > 1:
    raise ValueError(
        f"Assay {assay_type!r} is multi-channel: the sparse column path is "
        "single-channel only, use smf_net.figwig_data"
    )
```

and the sweeps parametrize over `SINGLE_CHANNEL_ASSAYS`, with
`test_sparse_dataset_rejects_multi_channel_assays` covering the refusal.

`test_chromsmf_config_validates_channels` is from the *new* test file and failed with
`TypeError`, not the asserted `ValueError`: `_chromsmf_unet` hardcoded
`input_channels=6` and then splatted `**kwargs`, so `_chromsmf_unet(input_channels=3)`
raised "got multiple values for keyword argument". **The config validation that test
exists to cover was therefore untested.** Rewritten as `CNNConfig(**(defaults | kwargs))`.

### 2.1 `assay_site_counts` returned zero, silently

`test_assay_site_counts_use_neutral_flanks` was the one failure that did *not* carry
the new assay as a parameter. `marginalization.py` did:

```python
return {assay: int(get_valid_mask(dna, assay)[:, 1:-1].sum()) for assay in ASSAYS}
```

For a `(1, 2, L)` mask, `[:, 1:-1]` slices the **channel** axis — with K=2 that leaves
nothing, and the count is 0. Fixed to `[..., 1:-1]`, which slices the trailing position
axis at any rank. This is the generic hazard the two-channel work introduces, and it is
why §1 above lists the remaining `[:, None]` sites in `evaluation/` as open.

### 2.2 The JASPAR Pol II control gap

Fixing §2.1 surfaced a 32nd failure:
`test_jaspar_panel_controls_match_eligible_sites_in_every_assay`. The `AT-only` motif
in the `jaspar_consensus` panel is `AAAAAAAA` with control `TTTTTTTT`. For
`fiberseq_m6a`, whose eligible sites are A-or-T, both score 8 — the control is matched.
For chromSMF's Pol II channel, whose eligible sites are **A alone** (ONT simplex `+`
reads report Pol II on `A`; `−` reads on `T`, and the loader canonicalises to `+`), the
motif scores 8 and the control scores **0**.

This is a design gap, not a test artifact: a marginalization control that changes the
number of eligible Pol II sites cannot isolate a motif's effect on the Pol II channel.
The sweep is now scoped to single-channel assays with that reasoning in a comment, and
the gap is pinned:

```python
def test_at_only_control_is_not_a_pol2_control():
    """The gap the sweep above excludes, pinned so a controls rebuild has to face it."""
```

Marginalizing the Pol II channel will need A-count-preserving controls. Not attempted
here.

## 3. Uniform dm6 tiling

`data_preparation/chromSMF/tile_regions.py` (new in `ce55fd0`) tiles dm6 into
`width=2114`, `stride=2048` windows and writes a 6-column BED
(`chrom start end name class gc`), classing each window `active` or `background`
against `--active-bed` and dropping windows with >5% N. Its cumulative-max `overlaps()`
test is correct.

Built output: **65,243 tiles — 20,597 `active`, 44,646 `background`**, 126 dropped for N
content. One cosmetic bug, not fixed: region names are `f"{chrom}:{a + 1}-{b + 1}"`, off
by one at the end for a 1-based inclusive name.

## 4. Exp 0: setup

Run name
`chromsmf_s2_2ch_cnn_unet_attn_muon_ema_k9_dilated_uniform_100ep`, Slurm job **603014**,
partition `gpu-el8`, `--gres=gpu:H100:1`, node gpu38, account `krebs`.

**Four documented deviations from the cardioid 100-epoch recipe**, all recorded in the
script header:

1. `dna_encoder_type=cnn`, not `alphagenome` — there is no
   `model_all_folds.safetensors` on Seneca. **This is the one deviation that could
   matter for the result.**
2. No `num_conditions` / `condition_dropout` — Exp 0 is S2 DMSO only, one sample.
3. `log_mask_rate_bins` omitted — it is a silent no-op for multi-channel (§1).
4. `wandb` offline — no credentials on Seneca. Metrics also land in `$R/csv`.

Two environment fixes were needed before it would run:

- **40 GB is not enough.** A first attempt on an A100 40GB OOM'd at
  `fused_norm.py:289` (`Tried to allocate 1.50 GiB … 524.56 MiB is free`). This is a
  GPU-size mismatch, not a two-channel cost: the U-Net body width is unchanged
  (`input_conv` maps 6→128 exactly as 3→128), and only the loss tensors double, a few
  hundred MB. Retargeted to H100 with
  `PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True`.
- **pyfaidx refused the read-only reference.**
  `OSError: /g/krebs/boulanger/DB/Genome_indexes/dm6.fa.fai may not be writable` —
  `load_region_dna` calls `Fasta(..., as_raw=True)` without `rebuild=False`, and the
  shipped `.fai` is older than the FASTA. Fixed by copying both to
  `/scratch/diamant/chromsmf/ref/` and `touch`ing the index.

A CPU data-module smoke test on the real files first confirmed the pipeline end to end:
setup 24.2 s; `train: 39235 regions in bounds, 37639 with at least 32 molecules
spanning 2114 bp (16 of each strand)`; `val: 12343 → 12031`; batch shapes
`smf (2, 8, 2, 2048) dna (2, 4, 2048) cre (2, 2048)`; call values
`{-1: 57253, 0: 6774, 1: 1509}`; per-channel observed `[2100, 6183]`; val dataset
24,062 items = 2 × 12,031 (both orientations). A short GPU smoke test on H100 then
confirmed all 32 metric columns appear, including the four lift columns.

## 5. Exp 0: results

`COMPLETED`, exit `0:0`, elapsed **04:58:15** for 100 epochs — 177 s train + 74 s val
per epoch at steady state. (An early projection of ~15 h was based on the first
epochs, which are not representative.) 23.4 M trainable params. Checkpoints:
`epoch84-step12580.ckpt` (best `val/loss`), `last.ckpt`, and
`periodic/epoch{9,19,…,99}.ckpt`, 362 MB each.

| ep | `val/loss` | smf | pol2 | lift S\|P | lift P\|S | lift S\|P cre | lift P\|S cre |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 0.91244 | 0.63991 | 0.27256 | −0.00109 | −0.00219 | −0.00061 | −0.00191 |
| 10 | 0.34217 | 0.30111 | 0.04101 | +0.00999 | +0.00091 | +0.01321 | +0.00192 |
| 20 | 0.31196 | 0.27818 | 0.03373 | +0.01265 | +0.00253 | +0.01429 | +0.00333 |
| 40 | 0.30814 | 0.27505 | 0.03304 | +0.01418 | +0.00267 | +0.01567 | +0.00352 |
| 60 | 0.30560 | 0.27269 | 0.03287 | +0.01479 | +0.00279 | +0.01583 | +0.00358 |
| 80 | 0.30495 | 0.27214 | 0.03275 | +0.01518 | +0.00282 | +0.01619 | +0.00362 |
| 99 | 0.30506 | 0.27225 | 0.03276 | +0.01565 | +0.00279 | +0.01682 | +0.00362 |

"lift S|P" is `val/lift_smf_given_pol2`: the SMF loss with Pol II fully masked minus
the SMF loss with Pol II fully revealed, on identical masks, in nats per eligible site.
Positive means the partner channel helps.

Best `val/loss` **0.30480 at epoch 84**. Final train 0.30245 vs val 0.30506; val drifted
±0.0014 over the last 20 epochs (the small bump at epoch 90 is noise at that scale), so
there is no overfitting to report.

**Reading the lifts.**

- `lift_smf_given_pol2` rises monotonically from epoch ~15 and **peaks at the last
  epoch** (+0.01565). It had not saturated; more epochs would plausibly buy more.
- `lift_pol2_given_smf` plateaus near **+0.0028** from epoch ~40. Its nominal maximum
  is at epoch 5 (+0.00331), when the model was still weak and the whole curve was
  transiently spiking — the plateau is the honest number, not the early peak.
- Normalized to each channel's own loss: Pol II buys SMF **5.7%** of SMF's loss
  (0.01565 / 0.27225); SMF buys Pol II **8.5%** of Pol II's (0.00279 / 0.03276).
  So the Pol II channel is the more partner-sensitive one, which the absolute nats
  (5.6× larger for SMF) hide.
- **CRE-restricted lifts exceed genome-wide throughout, in both directions**
  (+0.01682 vs +0.01565; +0.00362 vs +0.00279). The coupling concentrates where
  regulatory signal lives, which is the result the whole design is aimed at.
- The epoch 5–6 spike and the trough at epoch 10 coincide with `warmup_epochs=10` and
  should be read as warmup artifacts.

**New from the CRE/background split losses.** At epoch 99, `loss_pol2_cre` 0.03885
exceeds `loss_pol2_bg` 0.03177, while SMF is essentially flat (0.26987 vs 0.27267). The
Pol II channel is *harder* inside CAGE TSS windows — consistent with CREs being the
only places where Pol II occupancy carries real entropy rather than near-certain
absence.

**Caveat on scope.** This is one run, with no seed replicate and no single-channel
ablation. The lifts are differences of two forward passes on identical masks, which
makes them a tight within-run comparison, but nothing here bounds run-to-run
variability in their magnitude.

# Reproducing this

All paths are EMBL Seneca. Code: `/home/diamant/repos/SMFNet-chromsmf` at `4c0c987`.

```bash
# Checks (GPU env needs the CUDA override on login/CPU nodes)
cd /home/diamant/repos/SMFNet-chromsmf
pixi run fmt && pixi run check && pixi run test

# Writable reference copy (pyfaidx wants to rebuild the stale .fai)
mkdir -p /scratch/diamant/chromsmf/ref
cp /g/krebs/boulanger/DB/Genome_indexes/dm6.fa{,.fai} /scratch/diamant/chromsmf/ref/
chmod u+w /scratch/diamant/chromsmf/ref/dm6.fa*
touch /scratch/diamant/chromsmf/ref/dm6.fa.fai

# Uniform 2 kb tiling of dm6 (65,243 tiles)
pixi run python data_preparation/chromSMF/tile_regions.py \
  --fasta /scratch/diamant/chromsmf/ref/dm6.fa \
  --active-bed /g/krebs/boulanger/DB/Annotation_genome/Dmelanogaster/dm6/TSSs_CAGE_dm6_unique_All-TSSs_-500-500bp.bed \
  --out /scratch/diamant/chromsmf/dm6_tiles_2kb.bed

# Verify the v3 build against the hardened converter's strand check.
# The two source mBEDs are recorded per chromosome in <chrom>.meta.json
# ("smf_mbed" / "pol2_mbed"), under /g/krebs/cdoyle/DrosEmbryo_SMF_analysis/.
M=/scratch/diamant/chromsmf/v3_S2_DMSO/chr4.meta.json
pixi run python data_preparation/chromSMF/verify_chromsmf_figwig.py \
  --figwig /scratch/diamant/chromsmf/v3_S2_DMSO/chr4.fw \
  --smf-mbed "$(python3 -c 'import json,sys;print(json.load(open(sys.argv[1]))["smf_mbed"])' "$M")" \
  --pol2-mbed "$(python3 -c 'import json,sys;print(json.load(open(sys.argv[1]))["pol2_mbed"])' "$M")" \
  --fasta /scratch/diamant/chromsmf/ref/dm6.fa --n 300

# Exp 0 (job 603014)
sbatch /scratch/diamant/chromsmf/train_chromsmf_s2.sbatch \
  chromsmf_s2_2ch_cnn_unet_attn_muon_ema_k9_dilated_uniform_100ep
```

The full override list lives in the durable script
`/scratch/diamant/chromsmf/train_chromsmf_s2.sh` (its `.sbatch` wrapper requests
`gpu-el8`, `--gres=gpu:H100:1`, 8 CPUs, 96 G, 3 days, and has a resume block keyed on
`$R/last.ckpt` plus `$R/periodic/epoch99.ckpt`). The load-bearing overrides are
`assay_type=chromsmf_cg_gc_a`, `data=figwig`, `region_length=2114`,
`model_input_length=2048`, `min_overlap=500`, `min_spanning_molecules=32`,
`min_spanning_per_strand=16`, `train_chrm=[chr2L,chr3R,chrX,chr4]`, `val_chrm=[chr2R]`,
`test_chrm=[chr3L]`, `input_channels=6`, `output_channels=2`, `dna_flank=512`,
`pol2_loss_weight=1.0`, `dna_encoder_type=cnn`, `smf_body_type=unet`, `unet_norm=read`,
`unet_attention_layers=2`, `unet_cross_attention=true`, `unet_kernel_size=9`,
`unet_down_dilations=[4,4,2,1,1,1,1]`, `optimizer=muon`, `muon_lr=0.01`,
`ema_decay=0.999`, `warmup_epochs=10`, `min_lr_fraction=0.85`,
`trainer.max_epochs=100`.

Outputs:
`/scratch/diamant/chromsmf/models/chromsmf_s2_2ch_cnn_unet_attn_muon_ema_k9_dilated_uniform_100ep/`
(checkpoints, `.hydra/`, `csv/metrics.csv`), with stdout at `<that path>.log`.

The figure was produced with
[`plot_lifts.py`](chromsmf-two-channel-loader-and-exp0-100ep/plot_lifts.py):

```bash
cd /home/diamant/repos/SMFNet-dev
CONDA_OVERRIDE_CUDA=12 pixi run -e cpu python \
  /home/diamant/repos/LM_research_notes/projects/smfnet/2026-12-25/chromsmf-two-channel-loader-and-exp0-100ep/plot_lifts.py \
  /scratch/diamant/chromsmf/models/chromsmf_s2_2ch_cnn_unet_attn_muon_ema_k9_dilated_uniform_100ep/csv/metrics.csv \
  /home/diamant/repos/LM_research_notes/projects/smfnet/2026-12-25/chromsmf-two-channel-loader-and-exp0-100ep/cross_modal_lift.png
```

# Related Notes

- [Drosophila SMF + RNA Pol-II joint modeling data assessment](../2026-12-23/drosophila-pol2-smf-joint-modeling-data-assessment.md):
  the data, the `smfnet-chromsmf-lanes` format spec this loader decodes, the Option A
  strand decision it implements, and the chromosome split Exp 0 uses. Everything in
  this note builds directly on it.
- [Revised cardioid candidate regions and 100-epoch from-scratch conditional SMFNet launch](../2026-12-19/cardioid-ci-regions-and-scratch-training.md):
  the source of the 100-epoch recipe Exp 0 adapts, including the
  `muon_lr=0.01` / `ema_decay=0.999` / `min_lr_fraction=0.85` settings carried over
  unchanged.
- [Covariation decline and LR annealing](../2026-12-02/covariation-decline-annealing.md):
  why the recipe uses an 85% LR floor rather than a full anneal; the reason Exp 0 does
  not anneal either.
- [Frozen AlphaGenome encoder as SMFNet's DNA encoder](../2026-10-29/frozen-alphagenome-encoder.md):
  what Exp 0 gives up by running `dna_encoder_type=cnn`.
- [Health-status conditional SMFNet on iPSC Fiber-seq](../2026-12-16/health-status-conditional-fiberseq-setup.md):
  the `nd_condition` branch whose figwig loader and conditioning machinery
  `nd_chromsmf` descends from.

# Open Questions

- **AlphaGenome encoder.** *(Partly answered — see
  [the follow-up note](chromsmf-pol2-weighting-alphagenome-ablation-and-generated-reads.md), §3-4.)*
  The weights were sourced and Exp 2 ran the controlled swap: worse on all six logged
  metrics by under 1% relative. But those are all mask-rate-averaged likelihoods, which
  the [mESC note](../2026-10-29/frozen-alphagenome-encoder.md) shows are insensitive to
  the DNA encoder, so the sampled-profile comparison that would decide it is still
  unrun. Also still open: unfreezing the trunk.
- **`pol2_loss_weight`.** *(Answered — see
  [the follow-up note](chromsmf-pol2-weighting-alphagenome-ablation-and-generated-reads.md), §2.)*
  Exp 1 ran it at 8.0 and got the intended trade at a negligible magnitude: at matched
  epoch 99, `loss_pol2` 0.03237 vs 0.03276 and all four Pol II-side lifts up 8-10%
  relative, against `loss_smf` 0.27252 vs 0.27225 and both SMF lifts down ~2%. Every
  term is ~0.0004 nats. The Pol II channel's floor is not set by its weight in the
  objective.
- **Would more epochs help?** `lift_smf_given_pol2` was still rising at epoch 99 while
  `val/loss` had flattened, so `val/loss` is the wrong early-stopping criterion for the
  thing we care about. No run yet goes past 100.
- **Pol II marginalization controls.** §2.2's gap blocks motif marginalization on the
  Pol II channel until A-count-preserving controls exist.
- **The three open multi-channel gaps** in `evaluation/cre_pairs.py`,
  `evaluation/position.py` and `flank_baselines` (§1) have to close before the
  corresponding diagnostics can run on this assay.
- **Nothing is validated on the test chromosome.** `chr3L` is untouched; all numbers
  here are `chr2R` validation.
- **No embryo data in Exp 0.** The asymmetric plan from §5 of the data-assessment note
  (SMF on embryo R1+R2+S2, Pol II on S2 only, with sample conditioning) is unstarted,
  and would need the `num_conditions` machinery this run deliberately omits.

# Sources

- `/home/diamant/repos/SMFNet-chromsmf`, branch `nd_chromsmf`: commits `1044b77`,
  `ce55fd0` (both authored 2026-12-24), `4c0c987` (2026-12-25, unpushed).
- `/scratch/diamant/chromsmf/models/chromsmf_s2_2ch_cnn_unet_attn_muon_ema_k9_dilated_uniform_100ep/csv/metrics.csv`
  — all loss and lift numbers in §5, 100 validation epochs.
- `sacct -j 603014 --format=JobID,State,ExitCode,Elapsed,MaxRSS -X` — state, exit code,
  elapsed.
- `/scratch/diamant/chromsmf/train_chromsmf_s2.sh` and `.sbatch` — the recipe as run.
- `/scratch/diamant/chromsmf/dm6_tiles_2kb.bed` — tile counts by class.
- `pixi run test` before and after `4c0c987` — 31 failed / 436 passed / 18 skipped,
  then 441 passed / 18 skipped.
