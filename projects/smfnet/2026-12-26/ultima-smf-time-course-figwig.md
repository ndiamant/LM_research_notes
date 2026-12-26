---
title: "Ultima SMF time course: deferred filtering, pooled figwig conversion and the chr21 hotspot"
date: 2026-12-26
project: smfnet
agent: Codex
status: draft
sources:
  - "Marinov lab ENCODE4, 2026-11-25-NovoGene-Ultima-run, hg38 bwa-meth BAMs"
  - "SMFNet-dev local branch nd_ultima, commits 9481c30, 4e55718 and f6a969f"
  - "Sherlock jobs 57155766 and 57161681_21"
tags: [ultima, smf, figwig, cell-type, incubation-time, conversion, qc, short-reads]
---

# Summary

We want to learn the distribution of SMF reads conditional on DNA sequence, cell type and incubation time. Pool the 144 libraries by chromosome, keep a sample ID per molecule, and **defer trimming and quality filtering to the loader**. Quality filtering changes the measured time response. Retaining the packed calls lets us test alternative filters without rereading 2.43 TB of BAMs.

**Interim as of 26 December, 14:46 PST.** The 10 kb and 1 Mb pilots passed. Full chr21 job `57161681_21` was running on Sherlock and had passed the first major hotspot. Only chr21 has been submitted for full conversion. The loader and conditional training remain to be implemented.

# Key Points

- Five cell lines × 12 times give 60 conditions. GM12878 has four replicates and HEK293, HeLaS3, HepG2 and K562 have two each. Times in seconds are 10, 20, 30, 45, 60, 90, 120, 180, 300, 420, 600 and 900. Exclude the six XL-SMF BAMs.
- At Q10 with a 75-base 3′ trim and three bases masked beside each indel, the median informative span is **169 bp** and the median read contributes **32 calls**. Keep a 50-base alternative for studying longer footprints.
- A 4,096-lane figwig accommodated the entire 1 Mb pilot. Near chr21:7.926 Mb, the first chromosome attempt required over 925,000 simultaneous lanes. The revised converter writes excess reads to one indexed stream per chromosome, without thinning.

# Details

## What the data support

The [window audit](ultima-smf-time-course-figwig/scripts/audit.py) sampled 320 stratified random 1,024 bp windows across hg38 chromosomes 1–22 and X (seed 7313). There were 1,937,819 passing overlaps and 1,565,786 reads starting inside the windows. Length estimates use starts to avoid preferentially sampling longer reads. Thirteen windows were entirely N. These windows describe typical coverage but can miss rare extremes.

At 10 seconds, Q20 calls within three bases of an indel showed 9.98% conversion versus 0.76% elsewhere. Among reads at least 200 bases long, outside the indel mask, the Q20 first vs last 75 bases gave 0.51% vs 1.51% conversion at 10 seconds and 41.66% vs 33.72% at 900 seconds. The direction at each time held across all 12 libraries. At 900 seconds before the quality cut, those rates were 43.10% and 44.40%. This is evidence for selective loss of calls. Non-C mismatch rates also include variants and alignment effects.

| Filter after MAPQ ≥30 | Callable C retained | Non-C mismatch | Conversion at 10 s | Conversion at 900 s |
|---|---:|---:|---:|---:|
| No base filter | 100% | 1.85% | 2.31% | 44.03% |
| Q20 alone | 81.5% | 0.81% | 1.05% | 39.05% |
| Q10, mask 3, trim 50 | 74.5% | 0.61% | 0.79% | 41.59% |
| Q10, mask 3, trim 75 | 65.9% | 0.47% | 0.70% | 41.66% |

These are pooled call fractions. The proposed 75-base trim trades about four calls per read for fewer mismatches relative to trimming 50. Neither filter establishes true biological conversion.

![Read spans, molecule depth, callable sites per molecule and depth per condition](ultima-smf-time-course-figwig/coverage.png)

*After trimming 75 bases the median pooled span depth is 812×, yet a single condition typically contributes only 4–10 calls per strand-specific cytosine.*

| Median with trim 75, Q10 and mask 3 | GM12878 | HEK293 | HeLaS3 | HepG2 | K562 |
|---|---:|---:|---:|---:|---:|
| Site depth per time, replicates pooled | 10 | 4 | 6 | 5 | 5 |
| Reads with ≥10 calls in a 1,024 bp window per time | 142.5 | 62 | 79 | 70 | 68 |

All 144 libraries contributed to the 1 Mb pilot. HeLaS3 180 s rep1 (`L7424-L7231`) had only 12,662 mapped records and no passing reads in the random windows. HepG2 30 s rep2 had unusually high conversion in the initial four-window screen. Check both before assigning holdouts.

## Storage and filtering

The [chromSMF benchmark](../2026-12-23/drosophila-pol2-smf-joint-modeling-data-assessment.md#91-the-lane-budget-is-nearly-free) motivated 4,096 lanes. In `data_preparation/ultima/convert.py`, samtools merges sorted single-end BAMs with filename-derived read groups. Require MAPQ ≥30, exclude flags `0xF04`, and check YD against orientation. YC was CT on both orientations in the initial screen. Use C/T at reference C on forward reads and G/A at reference G on reverse reads. Keep all cytosine contexts and distinguish conversion from biological accessibility until the chemistry is confirmed.

- `samples.tsv` fixes the library order, cell type, seconds and replicate. Every array task checks it against the pilot.
- `chrN.fw` stores packed bytes. The 12-byte memory-mapped `MOLECULE` rows store start, exclusive end, lane, sample and orientation. Mask outside each read because lanes are reused.
- Zero means missing. Subtract one from other bytes to obtain conversion in bit 0, quality in bits 1–2, indel distance in bits 3–4 and remaining query length in bits 5–7. Supported cuts are Q0/10/20/30, mask 0/1/3/10 and trim 0/5/10/25/50/75/100. Query indexing accounts for indels and soft clips. Exact qualities, original names and arbitrary trimming cannot be recovered.
- Iterate over **every part** in `chrN.meta.json`. For `storage=packed`, map `chrN.overflow.molecules.bin` as 18-byte `SPILL` rows and read `end-start` bytes from `chrN.overflow.calls.bin` at the uint64 offset. Decode identically. Sample across both tables to avoid favoring earlier arrivals.

## Benchmark history and pending update

| Run | Outcome |
|---|---|
| chr21:30,000,001–30,010,000 | 59,378 molecules, 2,556,632 calls. Independent per-BAM comparison matched every molecule unfiltered and under (trim, Q, radius) of (50,10,3), (75,10,3) and (25,20,3). |
| chr21:30,000,001–31,000,000, job 57155766 | 5,686,128 molecules, median depth 1,411×, peak 2,438×. Conversion took 444 s, about 12,806 reads/s. Figwig 169 MB, table 68 MB. Slurm peak 4.3 GiB. The 10 kb overlap matched. |
| Whole chr21, 4e55718, job 57161172_21 | Cancelled after 226 extra figwig files opened by position 7,926,397. The 227th band implies at least 925,697 overlapping reads. Peak job RSS was about 10.5 GiB. |
| Whole chr21, f6a969f, job 57161681_21 | One indexed overflow stream. Tests passed (396 passed, 18 skipped). Spill began at 5,218,085. The primary table progressed past 9.26 Mb. Final validation pending. |

At 14 billion molecules, linear scaling from the 1 Mb pilot suggests roughly 584 GB and 304 serial hours. This excludes the new uncompressed spill cost. **Revisit before scaling out.** Record final wall time, peak RSS, peak depth, primary and overflow counts and bytes, per-sample counts, and pilot matches. Check whether extreme pileups are informative before including them in training.

## Reproduction and handoff

Run on an allocated Sherlock compute node. The SMFNet commits are local to `$HOME/repos/SMFNet_ultima` on `nd_ultima`. The installed Pixi environment shares the manifest and lockfile. The audit originally ran from `SMFNet_public`.

```bash
module load devel pixi/0.53.0
export PIXI_CACHE_DIR="$SCRATCH/pixi-cache"
export RUN="${OAK%/*}/akundaje/marinovg/ENCODE4/Chromatin-nanopores/2026-11-25-NovoGene-Ultima-run"
export FASTA="$GROUP_SCRATCH/ndiamant/reference/hg38.fa"
export MANIFEST="$HOME/repos/SMFNet_unet_figwig/pyproject.toml"
scripts="$HOME/repos/LM_research_notes/projects/smfnet/2026-12-26/ultima-smf-time-course-figwig/scripts"
cd "$HOME/repos/SMFNet_public"
export OUT=$(mktemp -d "$SCRATCH/ultima_windows.XXXXXX")
export MPLCONFIGDIR="$L_SCRATCH_JOB/ultima_mpl"
pixi run --frozen python "$scripts/audit.py"
pixi run --frozen python "$scripts/summary.py"
pixi run --frozen python "$scripts/plot.py"
```

The original audit root was `$SCRATCH/ultima_windows.EtM3Se`. The final command produced the embedded figure. For a pilot rerun, the first conversion used commit `9481c30`. The first 1 Mb job `57155683` failed resolving the linked Git worktree on the node. Job `57155766` used a source archive. The archived batch script expects the original 10 kb output path, so the rerun below substitutes the fresh path.

```bash
cd "$HOME/repos/SMFNet_ultima"
export PYTHONPATH="$PWD/src:$PWD" OMP_NUM_THREADS=1
export OUT=$(mktemp -d "$SCRATCH/ultima_pilot.XXXXXX")
pixi run --frozen --manifest-path "$MANIFEST" python data_preparation/ultima/convert.py \
  --bam-dir "$RUN" --reference "$FASTA" --region chr21:30000001-30010000 --out "$OUT/merged"
pixi run --frozen --manifest-path "$MANIFEST" python "$scripts/verify.py"
D=$(mktemp -d "$SCRATCH/ultima_1mb.XXXXXX")
git rev-parse 9481c30 > "$D/commit.txt"
git archive 9481c30 data_preparation/ultima/convert.py pyproject.toml pixi.lock | tar -x -C "$D"
cp "$scripts/check.py" "$D/"
sed "s|^export PILOT=.*|export PILOT=$OUT/merged|" "$scripts/bench2.sbatch" > "$D/bench2.sbatch"
sbatch --parsable --chdir="$D" --output="$D/%j.log" "$D/bench2.sbatch" "$D"
```

The following reproduces the whole-chromosome submission **only if a fresh run is needed**. Both attempts used this command. Between attempts we ran `scancel 57161172_21`, confirmed cancellation and replaced the multi-file implementation with `f6a969f`. The launcher snapshots HEAD. It requests 3 CPUs and 16 GiB on btrippe, hns, stat or normal. Both chr21 attempts ran on hns.

```bash
export PILOT="$SCRATCH/ultima_1mb.kiu5BJ/merged"
export SAMPLES="$PILOT/samples.tsv"
RUN_TESTS=1 WALLTIME=10:00:00 bash data_preparation/ultima/submit.sh 21
```

Inspect the current job without resubmitting. The task publishes the chromosome directory after validation. The final command repeats validation after publication, including comparison of packed molecules starting in three 10 kb windows at 30, 30.5 and 30.99 Mb.

```bash
root="$SCRATCH/ultima_batch.ukBXFS"
sacct -j 57161681 -o JobID,State,Elapsed,MaxRSS,ExitCode
tail "$root/57161681_21.log"
cat "$root/results/chr21/"{summary.json,time.txt}
cd "$root"
PYTHONPATH="$PWD" pixi run --as-is --manifest-path "$MANIFEST" python -m data_preparation.ultima.validate \
  results/chr21/data chr21 --pilot "$PILOT"
```

# Related Notes

- [Conditional Fiber-seq implementation](../2026-12-16/health-status-conditional-fiberseq-setup.md) describes per-read FiLM and the risk of learning library effects.
- [chromSMF lane packing and hotspots](../2026-12-23/drosophila-pol2-smf-joint-modeling-data-assessment.md) explains the cost of high lane counts and arrival-order bias when dropping reads.
- [Figwig training baseline](../2026-11-11/fiberseq-figwig-unet-vs-cnn.md) describes the long-read loader whose spanning-read assumptions need revision here.

# Open Questions

- Confirm the enzyme, control libraries and polarity before treating conversion as accessibility. How much of the earliest signal is error?
- Test a shared DNA encoder with local denoising over short reads, per-read cell embeddings and continuous log-seconds. Keep genomic splits shared across conditions and use replicates for evaluation. Only 0.26% of trim-75 spans reached 250 bp.
- Should we balance conditions per window? Measure how much a depth-weighted sampler overrepresents GM12878 and hotspots. Decide on masking or sampling after inspecting the full chr21 spill.

# Sources

- User-provided Marinov BAM directory and reference in the commands above. The input inventory and initial four-window screen are in `$SCRATCH/ultima_smf_strand_audit_57147637.tsv`. The 10 kb pilot was `$SCRATCH/ultima_pilot.kE6sqx/merged`.
- [Audit windows](ultima-smf-time-course-figwig/windows.bed), [filter comparisons](ultima-smf-time-course-figwig/filters.tsv), [distributions](ultima-smf-time-course-figwig/distributions.tsv), [time strata](ultima-smf-time-course-figwig/by_time.tsv) and [1 Mb measurements](ultima-smf-time-course-figwig/benchmark.json).
- [Archived analysis and pilot scripts](ultima-smf-time-course-figwig/scripts/). Converter, validator and launcher are in `data_preparation/ultima/` at local SMFNet commit `f6a969f`.
