---
title: "Health-status conditional SMFNet on iPSC Fiber-seq (proband vs father): figwig conversion with no region filter, a condition-label branch (pooled figwig samples, per-read condition FiLM, label dropout for classifier-free guidance), a recipe smoke test, and a first contrast check showing the two libraries differ mainly in m6A labelling, not CRE accessibility"
date: 2026-12-16
project: smfnet
agent: Claude Code
status: draft
sources:
  - BAMs shared by jrico, /scratch/users/jrico/fiberseq_bams/{002_1,002_3}.reheadered.GRCh38.haplotagged.bam
  - SMFNet-dev branch nd_unet_figwig at e702be8 (converter, figwig loader, recipe code); new branch nd_condition, commit d7c9c0e
  - Scripts copied to health-status-conditional-fiberseq-setup/scripts/ from $SCRATCH/fiberseq/health/ and $SCRATCH/smfnet_condition/
  - User discussion, 2026-12-16
tags: [smfnet, fiberseq, figwig, conditioning, film, classifier-free-guidance, health-status, ipsc, labelling-efficiency, differential-accessibility, data-preparation]
---

# Summary

Goal: train a version of the 2 kb Fiber-seq recipe (100 epochs, 10-epoch warmup, cosine to an
85% LR floor; AlphaGenome DNA encoder, attention U-Net, Muon + EMA; plain masked diffusion with
no efficiency input or emission head; see
[the annealing note](../2026-12-02/covariation-decline-annealing.md)) that is conditioned on
health status, using a collaborator's iPSC-derived Fiber-seq. **002_1** is the affected proband
and **002_3** the unaffected father. The user says the samples are sex matched, and age should
matter little in iPSC-derived cells. The user confirmed the data is Low/Moderate risk, so it is
allowed on Sherlock.

Done today:

- **Both BAMs converted to lane-packed figwig files, with no region filter**, with
  `fiberbam_to_calls.py --out <chrom>.fw` from `nd_unet_figwig`. The GM12878 `candidates.bed`
  filter would have dropped about 28% of molecules: on chr21 of 002_1, 113,935 molecules with
  the filter against 157,691 without.
- **Branch `nd_condition`** (`d7c9c0e`, on the dev remote):
  - the figwig loader pools several samples and labels each read with its sample;
  - the U-Net gets a categorical condition embedding feeding zero-initialised per-read FiLM
    on the input and after every U-Net block;
  - training can drop labels (`condition_dropout`), so classifier-free guidance (CFG) works
    at sampling time;
  - validation logs the loss with and without the labels.
- A **GPU smoke run** with the exact recipe config, initialised from the recipe's epoch-99
  checkpoint, trains, compiles and logs the new metrics.
- **A first contrast check (provisional: chr21 only, GM12878 ATAC peaks in place of the
  collaborator's ChromBPNet regions): the libraries differ mainly in labelling.**
  - The proband's m6A rate is 0.081 genome-wide against 0.098 for the father, and the flanks
    1-3 kb from CREs show the same gap.
  - Removing that global shift leaves almost no CRE-specific contrast: 3 of 1,348 CREs at
    5% FDR, mean z² 1.14 (1 under no contrast).
  - So a label would mostly learn "this library labels less" unless that is controlled for.

# Key Points

- **One individual per condition.** The label also carries genotype (the DNA input is the hg38
  reference), any library or run effect, and labelling efficiency. A model can only say how
  these two samples differ until more samples per condition exist (the user is checking).
- **The BAMs fit the existing converter.**
  - GRCh38 with `chr` names, PacBio HiFi, m6A from PacBio's **jasmine** (`MM:Z:A+a.;C+m?;T-a.`),
    not fibertools as in GM12878. The converter's `A+a`/`T-a` handling and 0.9 ML cutoff apply
    unchanged, but jasmine's ML calibration may differ from fibertools'.
  - Haplotagged (`HP`) per sample by hiphase, so haplotype 1 does not mean the same thing in the
    two samples. The proband inherited one paternal haplotype; trio-consistent phasing would
    allow a same-DNA comparison (an idea, not done).
  - About half GM12878's depth (chr21: 158k molecules for 002_1 against 232k for GM12878), mean
    span about 13 kb.
- **Per-read labels and pooled depth fit the model.** The U-Net flattens items to
  batch × reads and reads share only the DNA features. So a label can belong to a read rather
  than an item, items can mix samples, and the 32-molecule depth threshold can count both
  samples together.
- **Starting from the recipe changes nothing at first.** Every condition projection starts at
  zero, so `init_weights=<recipe ckpt>` gives a conditional model that predicts exactly as the
  recipe did. Muon's parameter-name rule leaves the new parameters to AdamW, like the other
  FiLM projections.
- **The contrast check, in numbers** (chr21, 1,348 GM12878 IDR peaks with at least 10 molecules
  covering summit ± 150 bp in each sample; median 54 father and 46 proband molecules):

  | | Father (002_3) | Proband (002_1) |
  | --- | --- | --- |
  | Core accessible fraction, mean over CREs | 0.221 | 0.196 |
  | Flank m6A rate (1-3 kb from summit), median | 0.117 | 0.097 |

  - **Raw difference:** mean −0.025, mean z² 2.52, 58 CREs at 5% FDR.
  - **The raw difference mostly tracks labelling:** it correlates +0.44 with the flank rate
    difference.
  - **Centred on the median difference:** mean z² 1.14, 0.6% of CREs with |z| > 3 (0.27%
    expected by chance), 3 CREs at 5% FDR.
  - **Size of real differences:** the spread of true differences between CREs (variance beyond
    noise) is SD 0.006, against SD 0.125 between molecules within a CRE.
  - **What the label tells about a read:** the cross-validated per-call log-likelihood gain of
    condition-specific over pooled site rates, minus its label-permuted null, is
    +0.98 mnats/call. That includes the global labelling shift, so it bounds the biology from
    above. For scale, val loss is about 180 mnats/site.

# Details

## Data conversion

Inputs: the two BAMs above (81 and 93 GB, with `.bai`), reference
`/scratch/groups/btrippe/ndiamant/reference/hg38.fa`, code `~/repos/SMFNet_unet_figwig` at
`e702be8`, run through its shared pixi env (`pixi run --frozen --manifest-path
$HOME/repos/SMFNet_unet_figwig/pyproject.toml`).

1. **Test** (in the interactive allocation, job 56072917, 8 CPUs): chr21 of 002_1 with the
   GM12878 `candidates.bed` filter took 2.5 min and 1.5 GB, and wrote 113,935 molecules at an
   m6A rate of 0.079. Deleted after the switch below.
2. **First submission, with the filter:** jobs 56074694 and 56074696, cancelled part-way when
   the user proposed dropping the filter. Their outputs were deleted.
3. **Final run, no filter:** the region BED is whole chromosomes
   (`$SCRATCH/fiberseq/health/hg38_chroms.bed`, chr1-22, X, Y), so every read that passes
   MAPQ ≥ 20, the flag filters and ≥ 500 aligned bp is kept. One array task per chromosome
   (`0-23`, chrY added since the father is male), 8 CPUs, 32 GB, 2 h, partitions
   `owners,normal,akundaje,stat,hns`, `--requeue`
   ([script](health-status-conditional-fiberseq-setup/scripts/fiberbam_to_figwig.sbatch)):

   ```bash
   cd $SCRATCH/fiberseq/health
   SAMPLE=002_1 sbatch -o logs/%x_002_1_%A_%a.log fiberbam_to_figwig.sbatch   # job 56078865
   SAMPLE=002_3 sbatch -o logs/%x_002_3_%A_%a.log fiberbam_to_figwig.sbatch   # job 56078866
   ```

   Output: `$SCRATCH/fiberseq/{002_1,002_3}/figwig/<chrom>.{fw,molecules.npz}`.
   - **002_1:** all 24 chromosomes; 11,442,257 of 11,450,369 reads written; m6A rate 0.081;
     17 GB.
   - **002_3:** 22 of 24 chromosomes when this note was written, 2 still running; 12.8M reads
     and an m6A rate of 0.098 over the first 21.

## Branch `nd_condition`

Worktree `~/repos/SMFNet_condition`, branched from `nd_unet_figwig` at `e702be8`, commit
`d7c9c0e`. Every new field has a default that keeps the old behaviour.

- **`figwig_data.py`.**
  - `FigwigDataModuleConfig.condition_figwig_dirs`: more samples, pooled with `figwig_dir`.
    Molecules from `figwig_dir` are condition 0 and those from `condition_figwig_dirs[i]` are
    condition i + 1.
  - `min_spanning_per_condition`: an optional minimum depth from each sample, on top of
    `min_spanning_molecules` over the pool.
  - `PooledLanes` (a `MoleculeLanes` subclass) merges the samples' molecule tables by start,
    so region selection, jitter, downsampling and the molecule hold-out work on the pool
    unchanged; calls are read from each sample's own file.
  - Items carry `SMFItem.condition` (int64, one per read). Efficiency files are refused with
    pooling. `record()`/`from_record()` include the new fields.
- **`cnn.py`.**
  - `CNNConfig.num_conditions` (0: off), `condition_dim=64`, `condition_unet_film=True`.
  - An embedding with an extra "unlabelled" row (label -1 or None) feeds a zero-initialised
    FiLM on the input conv's output.
  - With `condition_unet_film`, `UNetBody` adds zero-initialised per-read FiLM after each down
    block and each up block (`condition_film_down/up`), in both the channels-last and
    channels-first paths.
- **`model.py`.**
  - `SMFNetConfig.condition_dropout` sets that share of training reads to unlabelled.
  - Validation logs `loss_cond<i>` (loss of each condition's reads) and `loss_uncond` (same
    masks, every read unlabelled). `loss_uncond − loss` is what the labels tell the model.
    Computing it costs a second forward pass per val batch.
  - `sample(condition=, guidance_scale=)`: CFG on the logits as uncond + w(cond − uncond).
  - `load_init_weights` allows the condition weights to be missing.
  - `validate_data_model_compatibility` checks that the data and the model have the same number
    of conditions.
- **`evaluation/sampling.py`, `scripts/sample.py`:** `SamplingConfig.condition` and
  `guidance_scale`, recorded in the samples file's metadata.
- **Tests:** `tests/test_condition.py`, 6 tests:
  - pooled labels and pooled depth;
  - FiLM is a no-op at initialisation, and once trained a read's output depends on its own
    label only (channels-first and channels-last);
  - recipe-style unconditional weights load into a conditional model and give the same
    outputs;
  - dropout acts in training only, and the val metrics are logged;
  - `guidance_scale=0` reproduces unconditional sampling.

  Full suite: 395 passed, 1 skipped; ruff clean.

To train: the recipe command (`$SCRATCH/smfnet_figwig/recipe/train_fiber_recipe100.sh`) plus

```text
data.cfg.figwig_dir=$SCRATCH/fiberseq/002_3/figwig \
"data.cfg.condition_figwig_dirs=[$SCRATCH/fiberseq/002_1/figwig]" \
model.cfg.cnn_config.num_conditions=2 model.cfg.condition_dropout=0.1 \
[init_weights=<recipe epoch99.ckpt>]
```

so the father is condition 0 and the proband condition 1. The regions BED and chromosome
split are still to be decided (see Open Questions).

## Smoke test

[Script](health-status-conditional-fiberseq-setup/scripts/smoke.sh), on the interactive H100:

- GM12878 pooled with itself as two conditions (labels meaningless), train chr21/22, val chr20,
  3,000 regions per split.
- The recipe's model options, `num_conditions=2`, `condition_dropout=0.1`, `init_weights` from
  `GM12878_..._recipe_floor85_100ep/periodic/epoch99.ckpt`.
- 2 epochs of 20 batches, `WANDB_MODE=offline`.

Result: `init_weights` reported only the condition parameters as initialised fresh; training
compiled and ran; val logged `loss` 0.18757, `loss_uncond` 0.18759, `loss_cond0` 0.18736,
`loss_cond1` 0.18776. With meaningless labels, loss and loss_uncond should match, and they do.
The two per-condition losses come from different random reads. Checkpoints were deleted
afterwards.

## Contrast analysis (provisional)

[`cre_contrast.py`](health-status-conditional-fiberseq-setup/scripts/cre_contrast.py) takes the
molecules of each sample covering all of a CRE's core (summit ± 150 bp; narrowPeak summits if
column 10 is given, else the interval centre) and computes:

- each molecule's accessible fraction of its core A/T calls;
- per condition: the mean, variance and molecule count of those fractions;
- d = proband mean − father mean, and z = d / SE, with molecules as the unit;
- the m6A rate in flanks 1-3 kb either side of the summit, as a labelling/background control;
- a cross-validated per-site log-likelihood gain of condition-specific over pooled per-site
  rates: half the molecules fit the rates (add-0.5 smoothing) and the other half score them,
  both ways. The label-permuted gain is its null, since halving the data makes the raw gain
  negative on average.

[`summarize_contrast.py`](health-status-conditional-fiberseq-setup/scripts/summarize_contrast.py)
reports both the raw and the globally centred z statistics, the spread of true differences
beyond noise, and the gains.

```bash
cd $SCRATCH/smfnet_condition/contrast
P="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
$P env PYTHONPATH=$HOME/repos/SMFNet_condition/src python cre_contrast.py \
  --cres $SCRATCH/fiberseq/GM12878/inputs/ENCFF614SMH.bed.gz \
  --figwig-dirs $SCRATCH/fiberseq/002_3/figwig $SCRATCH/fiberseq/002_1/figwig \
  --fasta /scratch/groups/btrippe/ndiamant/reference/hg38.fa --chroms chr21 --workers 1 \
  --out dryrun_chr21_gm12878peaks.tsv   # 19 s
$P python summarize_contrast.py dryrun_chr21_gm12878peaks.tsv
```

The numbers are in Key Points. Caveats:

- GM12878 peaks are the wrong cell type's CREs.
- chr21 is one chromosome.
- The flank gain line is not comparable to the core gain: it has no permuted null and many
  more sites per CRE.

**Interpretation (inferred):** the difference that is easy to learn is technical. The
proband's molecules carry fewer m6A calls everywhere, consistent with lower labelling
efficiency, though a global biological difference cannot be ruled out with one sample per
condition. Upweighting reads or adding a contrastive term on top of that would amplify the
labelling difference along with any biology.

# Related Notes

- [Covariation decline and the 100-epoch recipe](../2026-12-02/covariation-decline-annealing.md):
  defines the recipe being made conditional and the checkpoint the smoke test started from.
- [Fiber-seq GM12878 data preparation](../2026-10-05/fiberseq-gm12878-data-preparation.md): the
  converter (`fiberbam_to_calls.py`), its filters and the `candidates.bed` design reused here.
- [GM12878 through the figwig loader](../2026-11-11/fiberseq-figwig-unet-vs-cnn.md): the
  lane-packed figwig format and loader that `PooledLanes` extends.
- [16 kb pilot and labelling efficiency](../2026-11-12/fiberseq-16kb-pilot-labelling-efficiency.md):
  the per-molecule efficiency b_m and `molecule_efficiency.py`, the natural control for the
  labelling gap found here.
- [Per-molecule m6A rate](../2026-11-12/fiberseq-per-read-m6a-rate.md): GM12878's per-molecule
  rate distribution, for comparing these libraries.
- [Differential evaluation with held-out molecules](../2026-10-06/differential-evaluation-held-out-molecules.md)
  and [covariation-difference diagnostics](../2026-10-06/covariation-differences-diagnostics.md):
  earlier evidence that SMFNet under-predicts differences between conditions, and the held-out
  molecule design to reuse when scoring a conditional model.

# Open Questions

- **Labels:** will there be more samples per condition? Until then the label equals the
  individual, so genotype and library effects come with it.
- **Labelling:** does any CRE contrast survive matching molecules on efficiency? Plan: run
  `molecule_efficiency.py` on both samples (data preparation only, no model input) and rerun
  the contrast with efficiency-matched molecules or a per-molecule offset.
- **Regions:** the collaborator's ChromBPNet active regions (expected 2026-12-16) feed
  `select_regions.py`, giving a candidates file for this cell type. `figwig_windows.py` reads
  one figwig directory and needs a pooled-depth option before it can pick windows for both
  samples. Then rerun the contrast genome-wide on non-test chromosomes.
- **Split:** keep ChromBPNet fold 0 (val chr8/chr20, test chr1/chr3/chr6) so test chromosomes
  stay unscored.
- **Training plan:** train from scratch on the pooled data or fine-tune from the GM12878
  recipe (`init_weights`)? Plus an unconditional baseline on the same pooled data. Compare
  `loss_uncond − loss` in CREs against background windows to tell a biological label effect
  from a labelling one.
- **Evaluation:** comparing samples conditioned on one label with that condition's observed
  reads needs observed regions split by condition; `SparseSMFRegion` does not carry
  conditions yet.
- Does jasmine's ML calibration differ from fibertools' enough to need a different cutoff?

# Sources

- BAM headers: `samtools view -H` (pbmm2 alignment to GRCh38, hiphase haplotagging, jasmine
  2.3.0 base modifications, sample names `002_1` and `002_3`).
- SMFNet-dev `nd_unet_figwig` at `e702be8`: `data_preparation/fiberseq/README.md`,
  `fiberbam_to_calls.py`, `fiberbam_to_calls.sbatch`, `calls_to_figwig.sbatch`,
  `src/smf_net/figwig_data.py`, `src/smf_net/cnn.py`, `src/smf_net/model.py`, `FIGWIG_TODO.md`.
- SMFNet-dev `nd_condition` at `d7c9c0e` (the code described above).
- Recipe training script `$SCRATCH/smfnet_figwig/recipe/train_fiber_recipe100.sh`; checkpoint
  `/scratch/users/diamant/smf_models/GM12878_fiberseq_figwig_alphagenome_unet_attn_muon_ema_k9_dilated_recipe_floor85_100ep/periodic/epoch99.ckpt`.
- Conversion logs `$SCRATCH/fiberseq/health/logs/fiberbam_to_figwig_{002_1_56078865,002_3_56078866}_*.log`.
- Contrast output `$SCRATCH/smfnet_condition/contrast/dryrun_chr21_gm12878peaks.tsv`.
- Scripts: [health-status-conditional-fiberseq-setup/scripts/](health-status-conditional-fiberseq-setup/scripts/).
