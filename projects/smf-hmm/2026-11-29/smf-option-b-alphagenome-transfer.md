---
title: The Fiber-seq option-B HMM transfers to mESC SMF — with the AlphaGenome prior it beats the previous SMF model on both ChIP-nexus benchmarks, and the sequence prior matters more on sparse CpG/GpC data than on Fiber-seq; emission bands saturate in opposite directions across assays
date: 2026-11-29
project: smf-hmm
agent: Claude Code
status: draft
sources:
  - Runs /scratch/users/diamant/2026-11-27_smf_optionB_{smoke_alphagenome,pilot_kl3_constant_prior,kl300_alphagenome_bf16,kl300_constant_prior} and 2026-11-28_smf_optionB_kl300_tfmap_wideband_{alphagenome_bf16,constant_prior} (code snapshots of smf_hmm c37a6c2 in each run's code/)
  - Driver directory /scratch/users/diamant/smf_optionB_2026-11-27/ (train_optionB.sh, train_optionB_v2.sh, targets.py, targets.env, targets_v2.env, map_shares.py, jobs.txt, logs/; copies in smf-option-b-alphagenome-transfer/scripts/)
  - Evaluation /scratch/users/diamant/smf_optionB_2026-11-27/eval/ (SUMMARY.md, imputation/, describe/, motif_concentration_ctcf/, viterbi/, jobs.txt) and the ChIP tables in /scratch/users/diamant/mesc_validation/covariation_windows/{chr8,chr16,footprint_chr8,footprint_chr16}-512-valid90-reads10/analysis_smf_optionB_2026-11-28/
  - Baseline 2026-11-06_fixed_blocks_tapered_histone_global_kl3_map_targets_alphagenome_clip_ema_bf16 (posteriors alphagenome_tapered*.h5 in the mESC window directories)
  - Fiber-seq comparison /scratch/users/diamant/fiber_eval_work/suite_2026-11-27/SUMMARY.md
  - smf_hmm evaluation/tf_chip/EVALUATION_SUITE.md and the metric scripts (commit c37a6c2; heldout_imputation.py with an optional --efficiency-path and a rankdata AUROC, uncommitted at writing)
  - User discussion, 2026-11-27 to 2026-11-29
tags: [smf-hmm, smf, mesc, cg-gc, alphagenome, option-b, transfer, emission-bands, hyperparameters]
---

# Summary

**Question.** Does the current GM12878 Fiber-seq model work on the mESC SMF data (CpG/GpC methylation)? The
model is option B: TF 15-60 bp with open spacers, other_long 61-100 bp and a tapered 100-190 bp histone, with
learned context offsets and an occupancy KL weight of 300.

**Setup.**
- **Model flags:** identical to the Fiber-seq option-B runs, minus the Fiber-seq data block, so the SMF
  defaults apply: mESC ONT, mm10, `cg_gc_accessibility`, val chr8 and chr16, with chr1, chr3 and chr6 left
  out of training.
- **Prior encoder:** the AlphaGenome encoder blocks do not depend on organism, and an mm10 AlphaGenome
  model had already been trained.
- **Occupancy targets** from a pilot: sequence-free option B at KL 3, then MAP shares on every 8th mESC
  val window.
- **Two versions, each with the AlphaGenome (AG) and the sequence-free (SF) prior:**
  - **v1:** Fiber-seq recipe (TF target = pilot share / 3 = 0.11%) and the Fiber-seq emission bands;
  - **v2:** TF target = the pilot share (0.33%) and wide bands (open 0.01-0.45, closed 0.45-0.999).

**Results.**
1. **Option B with the AlphaGenome prior beats the previous SMF model.** The previous model is the
   2026-11-06 AlphaGenome model with the old multi-TF layout. Protected-read partial ρ given accessibility:
   - covariation benchmark (CTCF, ESRRB, KLF4, OCT4): 0.261 vs 0.196, with the largest gain on OCT4
     (0.32 vs 0.13);
   - footprint benchmark (MAX::MYC, NF-Y, ZFP281): 0.161 vs 0.139.
2. **The sequence prior matters more on SMF than on Fiber-seq.**
   - AG beats SF on every ChIP metric. On Fiber-seq, SF had the higher AUROC.
   - AG beats SF on held-out imputation by 16-28 mbit per call, against 6-8 on Fiber-seq.
   - Inferred: with sparse CpG/GpC sites the reads leave more to the prior.
3. **v2 vs v1:** ChIP is unchanged (v1 and v2 within 0.003), imputation improves by about 5 mbit, and AG makes
   about 25% more TF calls. My earlier claim that v1 "switched TF off" was wrong: it came from one plotted
   region. v1 AG calls TF on 0.46% of positions in MAP.
4. **SMF-specific weaknesses:**
   - histone length is not identified (median 147 bp, IQR 140-147, the duration mode);
   - other_long piles at both length bounds;
   - SF TF calls pile at the 15 bp minimum;
   - motif score alone still beats every model on the covariation benchmark's accessibility-controlled ρ
     (0.328).
5. **Emission bands saturate in opposite directions across assays.** The open state's protected probability
   is about 1 − labelling efficiency:
   - it sits at the top of its band on Fiber-seq (0.44-0.45, bound 0.45);
   - it sits at the bottom on SMF (0.05 bound in v1; 0.03-0.04 when freed).

   No single band on the current parameterisation suits both. Proposal (not run): factor labelling
   efficiency out of the emission so the bands are on assay-independent protection levels.

# Key Points

**ChIP-nexus (mean of chr8 and chr16).** These are the all-site correlations of `analyze_covariation.py`. The
locked Fiber-seq AUROC and ρ within bound need IDR bound/unbound labels, which the mESC ChIP-nexus data lacks.

| | v2-AG | v2-SF | v1-AG | v1-SF | SMF-AG 2026-11-06 | phase-type | v2-AG prior only | motif score |
|---|---|---|---|---|---|---|---|---|
| covariation, protected-read partial ρ given accessibility | **0.261** | 0.209 | **0.262** | 0.205 | 0.196 | 0.190 | 0.241 | 0.328 |
| covariation, raw ρ | 0.362 | 0.292 | 0.365 | 0.290 | 0.222 | **0.373** | 0.347 | 0.338 |
| footprint, protected-read partial ρ | **0.161** | 0.130 | 0.159 | 0.129 | 0.139 | 0.102 | 0.169 | 0.146 |
| footprint, raw ρ | 0.310 | 0.233 | 0.314 | 0.239 | 0.229 | **0.319** | 0.316 | 0.174 |

Per TF, protected-read partial ρ (v2-AG vs 2026-11-06 AG vs v2-SF):

| TF | v2-AG | 2026-11-06 AG | v2-SF |
|---|---|---|---|
| CTCF | 0.648 | 0.643 | 0.595 |
| OCT4 | 0.318 | 0.128 | 0.129 |
| ESRRB | 0.046 | 0.021 | 0.069 |
| KLF4 | 0.034 | −0.008 | 0.044 |
| NF-Y | 0.339 | 0.307 | 0.257 |
| ZFP281 | 0.114 | 0.055 | 0.107 |
| MAX::MYC | 0.029 | 0.054 | 0.026 |

The v2-AG prior alone (no reads) is higher than its posterior for CTCF (0.691), OCT4 (0.381) and NF-Y (0.441),
as for the earlier mESC AlphaGenome model.

**Held-out imputation** (covariation windows, all windows; bits per masked call):

| model | ρ = 0.1 | ρ = 0.5 | Δ vs v2-AG, mbit (0.1 / 0.5) | read win rate vs v2-AG (0.1) | AUROC (0.1) |
|---|---|---|---|---|---|
| v2-AG | **0.331** | **0.410** | ref | ref | 0.966 |
| v1-AG | 0.335 | 0.415 | +4.5 / +5.1 | 0.34 | 0.965 |
| v2-SF | 0.347 | 0.434 | +16.1 / +23.7 | 0.37 | 0.963 |
| v1-SF | 0.352 | 0.438 | +21.0 / +28.1 | 0.30 | 0.962 |
| read-rate baseline | 0.890 | 0.943 | | | 0.699 |

Calibration is good: mean predicted m6A rate 0.40-0.41 against 0.41 observed. The 2026-11-06 model could not be
scored, because its checkpoint does not load with current code (prior conv-layer parameters changed).

**CTCF motif concentration and descriptive outputs** (MAP, all covariation windows):

| | CTCF gain: prior / posterior / MAP | TF calls per read-kb | TF median length | TF calls on CTCF motifs | other_long at 61 / 100 bp |
|---|---|---|---|---|---|
| v2-AG | 0.567 / 0.495 / 0.394 | 0.22 | 25 bp | 43% | 32% / 51% |
| v2-SF | 0 / 0.380 / 0.138 | 0.09 | 18 bp (47% at 15-17) | 31% | 41% / 48% |
| v1-AG | 0.560 / 0.477 / 0.372 | 0.18 | 25 bp | 47% | 35% / 49% |
| v1-SF | 0 / 0.315 / 0.058 | 0.05 | 19 bp | 24% | 47% / 42% |

The CTCF mask is FPR 1e-6 ±10 bp and covers 0.8% of positions. Nucleosome repeat median is 186 bp (published
mESC values are about 185-190) and linker median 46 bp.

![v2 AlphaGenome model on an mESC region](smf-option-b-alphagenome-transfer/v2_alphagenome_region_chr8_109416931.png)

*v2-AG on chr8:109,416,931: the AlphaGenome prior learns a sequence-dependent open/histone landscape (top), and
MAP is mostly open and 147 bp histone calls, constrained by sparse CpG/GpC sites.*

![v2 sequence-free model on the same region](smf-option-b-alphagenome-transfer/v2_seqfree_region_chr8_109416931.png)

*The same region under v2-SF: a flat prior, and a posterior close to v2-AG's here.*

**Learned emission protected probabilities.** Bands: Fiber-seq and SMF v1 use open 0.05-0.45 and closed
0.45-0.995; SMF v2 uses open 0.01-0.45 and closed 0.45-0.999.

| state | Fiber-seq option B (AG, SF) | SMF v1 (AG, SF) | SMF v2 (AG, SF) |
|---|---|---|---|
| open | **0.447, 0.450** (top bound) | **0.050, 0.050** (bottom bound) | 0.032, 0.043 |
| TF | 0.956, 0.968 | **0.995, 0.995** (top bound) | 0.992, **0.999** (top bound) |
| other_long | 0.958, 0.958 | 0.932, 0.937 | 0.934, 0.951 |
| histone | 0.987, 0.985 | 0.984, 0.982 | 0.979, 0.981 |

# Details

## Training

**Smoke run.** One epoch of v1-AG. The loss fell and stayed finite, and the checkpoint saved.

**Pilot.** Sequence-free option B, KL weight 3, 50 epochs, using the old SMF MAP-target rates as soft targets.
MAP shares on every 8th window of mESC chr8 and chr16 (`targets.py`):
- open 0.3873, TF 0.0033, other_long 0.0324, histone 0.577.
- v1 targets: TF/3 = 0.0011, with the difference added to open (0.3895).
- v2 targets: the pilot shares as they are.

The pilot used val windows, the only prepared mESC windows; this is a mild use of validation data for one
hyperparameter.

**Final runs.** KL 300, 100 epochs, 3.4-3.6 h (AG) and 2.4-2.6 h (SF) on one L40S/H100.

**MAP check** (every 8th window, `map_shares.py`):

| model | TF share | TF calls per 1,000 reads |
|---|---|---|
| v1-AG | 0.46% | 87 |
| v1-SF | 0.09% | 21 |
| v2-AG | 0.59% | 111 |
| v2-SF | 0.17% | 39 |

Fiber-seq option-B AG makes about 170 TF calls per 1,000 reads.

## Evaluation

**What ran.**
- Posteriors (prior ×1 and prior-only) on all four mESC window sets.
- `analyze_covariation.py`, with the 2026-11-06 AG model and phase-type as baselines.
- On the covariation windows: Viterbi on all windows, held-out imputation (ρ = 0.1 and 0.5, all windows,
  paired against v2-AG), descriptive outputs, and CTCF-only motif concentration. CTCF is the one known strong
  footprinter in mESC; there is no mESC footprint screen.

**Not run** (Fiber-seq-specific):
- the b_m and context robustness checks;
- the held-out accessibility test.

Both need an m6A context table and per-molecule labelling estimates that SMF does not have. The imputation
kernel reference is meaningless on CpG/GpC (no A/T contexts: AUROC 0.5); the read-rate reference is valid.

**Deviations and recoveries.**
- **Inference script:** the first submission lacked a shebang. The second failed silently: under `set -e`, a
  `$( [ … ] && echo _prior )` substitution returned non-zero on the prior ×1 pass. Fixed with an explicit
  if/else (job 54033271).
- **Baseline imputation:** job 54026110 failed because the 2026-11-06 checkpoint no longer loads with current
  code.

## Shared hyperparameters across assays (proposal, not run)

**The problem.** The open state's emission is "unmethylated at an accessible site", i.e. 1 − labelling
efficiency:
- about 0.45 or higher for m6A Fiber-seq, which wants above the band;
- about 0.03 for CpG/GpC SMF.

One band wide enough for both would overlap the closed band, which removes the guarantee that open is less
protected than the protected states.

**The proposed fix.** Factor efficiency out:

  P(methylated | state k) = (1 − p_k) · e_assay(context) + p_k · ε

- e_assay(context) is the assay's labelling efficiency, learned freely, with the context offsets on top.
- p_k is the state's protection level, which can carry assay-independent bands (open ≈ 0, TF ≈ 0.9,
  nucleosome ≈ 0.98).
- ε is the false-call rate at protected sites.

The repo already has this form (`EfficiencyEmission`, from the labelling-efficiency runs). Run it with b_m = 0
(one efficiency per assay).

**Proposed test:** option-B AG with this emission and one band set on p_k, on both assays.

**Hyperparameters that stay assay-specific:**
- the occupancy targets (the pilot procedure is shared, the values are not);
- the TF minimum length relative to site density.

**Separately:** the current Fiber-seq models are band-limited on open (0.45). A Fiber-seq run with the open band
widened (e.g. open 0.01-0.6, closed 0.6-0.999) would show whether that bound costs anything.

## Commands

```bash
B=/scratch/users/diamant/smf_optionB_2026-11-27   # scripts copied in this note's folder
# v1 chain: smoke -> pilot (+ Viterbi, targets.py) -> AG and SF final runs (afterok)
#   bash $B/train_optionB.sh RUN_DIR {alphagenome|constant} KL EPOCHS OPEN TF OL HIST
#   jobs: smoke 53958173, pilot 53958177, final 53958180 / 53958181
# v2 retrain: wide bands, pilot shares as targets
source $B/targets_v2.env; bash $B/train_optionB_v2.sh RUN_DIR {alphagenome|constant} 300 100 $OPEN $TF $OL $HIST   # jobs 53992301 / 53992303
# MAP check: viterbi_segments on mESC chr8/chr16 (stride 8), then python $B/map_shares.py ...   # job 53992400
# evaluation (eval/common.sh): infer.sh (array 54033271), viterbi_segments (54026103), heldout_imputation (54026107),
#   chip.sh -> analyze_covariation (54033272), describe_model_outputs (54033273), motif_concentration --motif-targets ctcf (54033279)
```

Each run directory holds a `git archive` snapshot of smf_hmm c37a6c2 in `code/`. The evaluation ran from a
snapshot with the updated `heldout_imputation.py`, so the uncommitted inference changes of a parallel session were
excluded. The figures are the `smf_hmm.cli.plot` outputs (`plots/val_seed0/0011_*_reads.png`), downscaled to 75%
and quantised to 256 colours.

# Related Notes

- [AlphaGenome encoder prior (SMF)](../2026-11-06/alphagenome-encoder-prior.md): The first mESC AlphaGenome
  prior. Its prior alone already beat posteriors for NF-Y and OCT4; the baseline here is its tapered-histone
  variant.
- [ChIP-nexus TFs](../2026-11-05/chip-nexus-tfs-max-myc-nfy-zfp281.md): The footprint benchmark used here.
- [Protected-read ChIP metric](../2026-11-05/protected-read-chip-metric.md): The headline mESC metric reported
  here.
- [Fiber-seq HMM components](../2026-11-18/fiberseq-model-components.md): The option-B model transferred here.
- [Sequence-free vs AlphaGenome prior (Fiber-seq)](../2026-11-18/fiber-sequence-free-vs-alphagenome-prior.md):
  The Fiber-seq counterpart. There, sequence-free had the higher AUROC; on SMF the AlphaGenome prior wins
  everywhere.
- [AT-rich context bias and robustness checks](../2026-11-24/fiber-at-rich-context-bias-robustness.md): The
  Fiber-seq robustness checks that could not be ported to SMF.
- [Labelling-efficiency emissions](../2026-11-12/fiber-labelling-efficiency-emissions.md): The factored emission
  form proposed for shared bands.

# Open Questions

- **Shared emission parameterisation:** does a factored-efficiency emission with assay-independent bands on p_k
  match the per-assay models on both Fiber-seq and SMF?
- **Fiber-seq open band:** are the current Fiber-seq models held back by the open band (0.45)?
- **SMF ChIP labels:** can mESC ChIP-nexus be given bound/unbound labels (signal-thresholded peaks), so the
  locked AUROC, ρ within bound and prior log-odds apply to SMF?
- **SMF robustness:** an SMF CpG/GpC context table and per-molecule labelling estimates would let the robustness
  checks and the held-out accessibility test run on SMF.
- **Identifiability on SMF:** should SMF use coarser elements (a fixed 147 bp histone, a wider or merged
  other_long), given that sparse sites leave histone length and other_long unidentified?
- **Reads vs prior:** why does the AG prior alone beat its posterior for CTCF, OCT4 and NF-Y on mESC? Reads
  diluting a correct prior, or a benchmark artefact?

# Sources

- Scripts (copies): [smf-option-b-alphagenome-transfer/scripts/](smf-option-b-alphagenome-transfer/scripts/).
- Runs, outputs and evaluation tables in the frontmatter.
