---
title: "Drosophila SMF + RNA Pol-II joint modeling: Colm Doyle's mBED data assessed on dm6 (SMF excellent at ~700x; the 2-3 hr embryo Pol II channel has no promoter signal — 1.21x bulk TSS, 703/12,635 TSSs, HMM tracts at 1.04x chance vs 1.76x for an H3K4me3 control — while S2 DMSO gives 2.52x, 3,756/12,603 TSSs and 11.3% HMM-marked molecules, so prototype on S2; proposed split train chr2L+chr3R+chrX+chr4 / val chr2R / test chr3L)"
date: 2026-12-23
project: smfnet
agent: Claude Opus 5 (Claude Code)
status: draft
sources:
  - /g/krebs/cdoyle/DrosEmbryo_SMF_analysis (EMBL Seneca)
  - Email from Colm Doyle (EMBL), four mBED paths
  - /g/krebs/boulanger/DB/Annotation_genome/Dmelanogaster/dm6
tags:
  - drosophila
  - dimelo
  - rna-pol-ii
  - multimodal
  - data-assessment
  - negative-result
---

# Summary

Colm Doyle supplied paired single-molecule SMF (chromatin accessibility, CpG/GpC
methylation) and RNA Pol-II (DiMeLo, A methylation) ONT data from *Drosophila*
embryos, for a planned multimodal discrete-diffusion model in which two masking
times are sampled independently per modality so either channel can be generated
from the other. All work below ran on **EMBL Seneca** (login node, `/g/krebs`).

Three findings, in order of importance:

1. **The SMF accessibility channel is excellent.** ~700x uniform depth, 99.3% of
   1024 bp bins usable, a clean 1.53x accessibility peak sharply at the TSS.
   Nothing about it blocks the project.
2. **The 2-3 hr embryo Pol II channel has no usable promoter signal.** Four
   independent tests agree. A positive control (H3K4me3, same lab, same embryo
   system, same HMM) passes the same tests, so this is a property of the data,
   not of the assay used to judge it. This is a **negative result** about the
   embryo RNAPII-2SP experiment.
3. **S2 cells (DMSO) do have the signal**, by every measure, and come with a
   matched accessibility mBED on the same molecules. **Decision: prototype on S2.**
   The SMF channel can additionally be trained on the embryo data, since a
   missing Pol II channel costs nothing under independent per-modality masking
   — see *Details* §5.

The reference genome question is settled from the pipeline's own recorded
parameters — UCSC **dm6**, identical for both modalities — so there was no need
to ask Colm.

![Pol II and SMF signal at CAGE TSSs, embryo vs S2](drosophila-pol2-smf-joint-modeling-data-assessment/pol2_signal.png)

*Pol II is 2.52x enriched at TSSs in S2 cells but only 1.21x in the 2-3 hr embryo,
while SMF accessibility is strong in both; per-TSS, 29.8% of S2 promoters exceed
1.5x enrichment against 5.6% in the embryo.*

# Key Points

- Both pipelines used `ref = /g/krebs/boulanger/DB/Genome_indexes/dm6.fa`
  (`BSgenome.Dmelanogaster.UCSC.dm6`), differing only in `motifs`
  (`'cpg,gpc'` vs `'a'`). `dm6.fa.fai` works directly as the chrom-sizes input
  that `figwig_loader/mbed_to_figwig.py` requires.
- dm6 is 1,870 contigs / 143,726,002 bp; the 8 main chromosomes are 137,567,484 bp
  (95.7%). The 1,862 `chrUn_*` scaffolds carry 3.1% of SMF coverage — drop them.
- Embryo SMF: 34.8 M reads, mean 3,431 bp, ~700x depth, 96.3% of bins >= 400x.
- Read lengths are heavily right-skewed: **median 1,680 bp** (embryo Pol II)
  against a 3,311 bp mean, p90 8,545 bp, max 78,225 bp.
- **Depth by training-window width** is the number that matters for long-range
  work. Embryo: 715x at 2 kb, 378x at 8 kb, 142x at 16 kb. S2: 233x at 2 kb,
  66x at 8 kb, 15x at 16 kb. The embryo supports 16 kb windows but has no Pol II
  signal; S2 has the signal but only supports ~2-4 kb. **Prototyping on S2 means
  a 2 kb window.**
- Embryo Pol II: 37.5 M reads, mean 3,307 bp, background A-methylation 0.0101,
  bulk TSS enrichment **1.21x**, only **703 of 12,635** promoters above
  (z>3 and >1.5x), median per-TSS enrichment **1.002**.
- The strongest embryo Pol II bins genome-wide are **artifacts**: contiguous
  multi-kb intergenic blocks at 25-58x background, *depleted* at TSSs (0.22x
  chance). Regions therefore cannot be selected by Pol II signal strength.
- Colm's HMM marked 3.05% of embryo Pol II reads, but those tracts sit at
  **1.04x** chance at TSSs (100-500 bp class). The H3K4me3 control gives
  **1.76x** on the identical test.
- S2 DMSO: bulk TSS **2.52x**, **3,756 of 12,603** promoters above threshold
  (29.8%), **11.3%** of molecules HMM-marked, median per-TSS enrichment 1.178.
- **Option C (model the raw Pol II methylation calls as a second channel) is
  comfortably viable on S2** and not viable on the embryo. See *Details*.
- **Asymmetric training is viable and recommended:** train the SMF channel on
  embryo R1 + R2 + S2 and the Pol II channel on S2 only, treating embryo
  molecules as having a wholly-missing Pol II channel. Pooled SMF reaches
  1,233x at 2 kb and 210x at 16 kb; Pol II stays S2-only and caps at ~2-4 kb.
  Requires sample conditioning: S2 and embryo differ in the SMF channel too
  (per-read methylation 0.368 vs 0.280).
- Proposed split: **train chr2L + chr3R + chrX + chr4, val chr2R, test chr3L**;
  drop chrY, chrM and all `chrUn_*`.

# Details

## 1. Data format, exactly as supplied

### 1.1 Directory layout and the four files from the email

Root: `/g/krebs/cdoyle/DrosEmbryo_SMF_analysis/SMF_ONT/`. Colm recommended the
**2_3hr** timepoint (zygotic genome activation) and said R1/R2 correlate well and
can be merged. His email contained a typo: both lines read `DE_SMF =`; the second
is the `dimelo` (A methylation) pipeline.

| Replicate | Modality | Path (relative to root) | Size |
|---|---|---|---|
| R1 | SMF | `20260714_..._R1/add_sequencing/merged/DE_SMF/mBED/mBED_methcalls/DE_SMF_WTemb_2_3hr_R1_merged_methcalls_llr_2.0_mot_CG-GC_methFiltered_min_0.05_max_0.95.bed.gz` | 28.6 GB |
| R1 | Pol II | `20260714_..._R1/add_sequencing/merged/dimelo/mBED/dimelo_WTemb_2_3hrs_RNAPII_2SP_R1_merged_methcalls_llr_2.0_mot_A_methUnfiltered.bed.gz` | 97.9 GB |
| R2 | SMF | `20260820_..._R2/DE_SMF/mBED/DE_SMF_WTemb_2_3hr_R2_methcalls_llr_2.0_mot_CG-GC_methFiltered_min_0.05_max_0.95.bed.gz` | 11.8 GB |
| R2 | Pol II | `20260820_..._R2/dimelo/mBED/dimelo_WTemb_2_3hrs_RNAPII_2SP_R2_methcalls_llr_2.0_mot_A_methUnfiltered.bed.gz` | 41.0 GB |

Note the **QC asymmetry**: the SMF files are `methFiltered_min_0.05_max_0.95`,
the Pol II files are `methUnfiltered`. The read sets therefore differ by
construction. (For Pol II a `methFiltered_min_0_max_1` variant also exists, which
is a no-op filter.)

### 1.2 The three derived file types that make analysis cheap

Every mBED is accompanied by two much smaller derived files, **all bgzip+tabix
indexed**. Using these avoided reading 98 GB:

- **`*_freqs_std_collapsed_*.bed.gz`** (143 MB SMF / 656 MB Pol II) — bulk
  per-site frequencies. 7 columns:
  `chrom, start, end, depth, n_methylated, frac_methylated, 3mer_context`.
  Example: `chr2L  10002  10002  378  1  0.00265  GAG`.
- **`*_read_stats_*.bed.gz`** (~1.3 GB) — per-read summary. 8 columns:
  `chrom, start, end, read_id, length, meth_rate, n_calls, motif`.
- **`*.bw`** BigWigs — present for SMF; **the Pol II BigWigs are 0 bytes**
  (`GW_SMF_a_meth_..._minCov_20.wig.gz`, both filtered and unfiltered). That
  step failed in Colm's run; worth telling him, though it did not block us.

### 1.3 The mBED record itself (7 columns, one read per line)

Verified directly on a read spanning `chr2L:96,590-100,269`:

| Col | Content | Example |
|---|---|---|
| 1-3 | `chrom`, `start`, `end` (reference span) | `chr2L  96590  100269` |
| 4 | `read_id` (UUID) | `219211e3-f2e6-4aec-b648-d9eb1b4887e2` |
| 5 | run-length call string | `2u34u4u28u36u3u8u9x6u2u10x21x11x28m2m4m...` |
| 6 | comma-separated per-call LLRs | `5.54,-4.43,-3.10,...` |
| 7 | comma-separated per-call 5-mer contexts | `TACGG,GAGCG,ACCGC,...` |

Column 5 is a sequence of `<delta><m|u|x>` tokens where `delta` is the **gap in bp
from the previous call site**, so the deltas are cumulative and sum to the read
span. `m` = methylated, `u` = unmethylated, `x` = uncertain (below the LLR
threshold). On a 31,633 bp read this gave 2,336 tokens summing to 31,613, with
**exactly 2,336 entries in each of columns 6 and 7** — one per call, so the three
columns are index-aligned.

Columns 6 and 7 are the bulk of the file size: 1,543 and 1,619 characters against
670 for column 5 on a 308-call read. **Never `cat`/`cut` these columns
interactively** — doing so twice produced 138 KB and 68 KB of junk output during
this work.

`figwig_loader/mbed_to_figwig.py` (on `main`) parses this with
`TOKEN_PATTERN = re.compile(rb"(?:[0-9]+[mux])+")` and maps
`{absent:0, m:1, u:2, x:3}`, then `to_smf` maps those to SMFNet calls via
`np.array([-1, 0, 1, -1])` — i.e. **methylated -> 0, unmethylated -> 1,
uncertain/absent -> -1**.

> **Polarity warning, and it is the opposite for the two channels.** For SMF,
> methylated = *accessible* (the methylase reached the DNA), so `m -> 0` is
> SMFNet's "accessible". For DiMeLo Pol II, methylated = *protein present*, so
> the same code path would silently encode "Pol II bound" as "accessible".
> `figwig_loader/README.txt` warns about exactly this: *"antibody-directed
> methylation does not automatically mean accessibility."* Any two-channel
> loader must not reuse `to_smf` unchanged for the Pol II channel.

### 1.4 Pipeline parameters (recorded by nf-smfont, not guessed)

From `DE_SMF/pipeline_info/params_2026-07-13_16-26-10.json`,
`20260330_DE_SMF_nf_smfont.config` and `dimelo/20260325_dimelo_nf_smfont.config`:

- `ref = /g/krebs/boulanger/DB/Genome_indexes/dm6.fa` (symlink into
  `.../Annotation_genome/Dmelanogaster/dm6/Genome_index/dm6.fa`), readable, has `.fai`
- `BSgenome = BSgenome.Dmelanogaster.UCSC.dm6`
- `motifs = 'cpg,gpc'` (DE_SMF) vs `motifs = 'a'` (dimelo) — **`ref` identical in both**
- `llr = 2.0`; `filter_read_met_rate = true`, `min_read_met_rate = 0.05` (DE_SMF only)
- basecaller bonito `dna_r10.4.1_e8.2_400bps_sup@v4.2.0`, custom Remora
  `..._5mc_CG_GC_krebslab_v1.pt`

### 1.5 The HMM segment table

`split_mbed_by_marked.py` splits an mBED into marked/unmarked **by read**, keeping
a read if it has *at least one* marked segment. Its input is the real object of
interest, a per-segment TSV:

```
read_id  chrom  start  end  classification  width_bp
```

So the HMM output is **per-molecule tract coordinates**, not a per-read bit; the
read-level split is a lossy derivative of it. These TSVs
(`dm6_HMM_regions.tsv`) **already exist for the embryo data**, including the exact
2_3hr R1 merged dataset (2.97 GB, `add_sequencing/merged/dimelo/HMM_analysis/`),
so the HMM split is not something we need to request.

**The S2 TSV is gone** — it lived at
`/scratch/cdoyle/SMF_analysis/m6A_HMM/discrete_HMM/20260615_m6A_discrete/S2_cells_DMSO_merged/dm6_HMM_regions.tsv`
and scratch has been cleaned. The generating script survives at
`/scratch/cdoyle/SMF_analysis/m6A_HMM/discrete_HMM/20260615_m6A_discrete/m6A_HMM_discrete_v11_fast_sharded.py`.
Only the already-split marked/unmarked S2 mBEDs remain.

Usefully, the S2 split was applied to the **DE_SMF (accessibility) mBED** using
read IDs from the **Pol II** HMM — which confirms the two assays share read IDs,
exactly the joint per-molecule structure the model needs.

## 2. Read counts, lengths and coverage

An early estimate of "mean read length 3.2 kb" was briefly doubted after a tabix
*position* query returned 31-33 kb reads; that was length-biased sampling (a point
query returns reads *overlapping* it, over-sampling long ones). Full passes over
the `read_stats` files confirm the original figure.

| | Embryo 2_3hr R1 SMF | Embryo 2_3hr R1 Pol II | S2 DMSO SMF | S2 DMSO Pol II |
|---|---|---|---|---|
| reads | 34,807,517 | 37,500,098 | 16,647,851 | 17,428,854 |
| mean length | 3,431 bp | 3,307 bp | 2,506 bp | 2,442 bp |
| mean calls/read | 246 | ~790 | 176 | 584 |
| call spacing | 1 per 14 bp | 1 per 4.2 bp | 1 per 14 bp | 1 per 4.2 bp |
| mean per-read meth rate | 0.28 | 0.0134 | 0.368 | 0.024 |
| >= 2,048 bp | 45.3% | 43.4% | 41.1% | 39.9% |
| >= 8,192 bp | 10.9% | 10.5% | 4.4% | 4.3% |
| >= 16,384 bp | 2.7% | 2.9% | 0.6% | 0.6% |

### 2.1 Length quantiles

The mean is a poor summary: the distribution is heavily right-skewed, so **half
the reads are under 1.7 kb** even though the mean is ~3.3 kb. Exact quantiles
from a 1 bp-resolution histogram over the six main chromosomes (chr2L, chr2R,
chr3L, chr3R, chr4, chrX = 133,880,608 bp):

| | p1 | p5 | p10 | p25 | **p50** | p75 | p90 | p95 | p99 | p99.9 | max |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Embryo Pol II | 110 | 247 | 374 | 761 | **1,680** | 3,843 | 8,545 | 12,651 | 21,401 | 31,723 | 78,225 |
| Embryo SMF | 151 | 302 | 440 | 857 | **1,818** | 4,108 | 8,930 | 13,034 | 21,740 | 32,003 | 78,225 |
| S2 Pol II | 112 | 254 | 394 | 788 | **1,620** | 3,019 | 5,437 | 7,682 | 14,117 | 24,013 | 73,749 |
| S2 SMF | 140 | 293 | 435 | 834 | **1,673** | 3,083 | 5,532 | 7,800 | 14,251 | 24,150 | 73,749 |

The embryo tail is substantially longer than S2's: p90 is 8.5 kb vs 5.4 kb and
p99 is 21.4 kb vs 14.1 kb.

### 2.2 How much data survives at each training window width

A read can only train a window it spans, so the quantity that matters for
long-range work is the **depth contributed by reads of at least that length**.
Counts are over the six main chromosomes (so totals are lower than the
all-contig counts in the table above: 34.4 M of 37.5 M embryo Pol II reads, and
16.6 M of 17.4 M S2 Pol II reads).

| window | embryo Pol II | embryo depth | S2 Pol II | S2 depth |
|---|---|---|---|---|
| 1,024 bp | 22,842,318 (66.4%) | **804x** | 11,066,973 (66.7%) | **282x** |
| 2,048 bp | 14,854,828 (43.2%) | **715x** | 6,689,214 (40.3%) | **233x** |
| 3,072 bp | 10,545,371 (30.6%) | 634x | 4,050,631 (24.4%) | 184x |
| 4,096 bp | 8,100,335 (23.5%) | 570x | 2,664,371 (16.1%) | 147x |
| 6,144 bp | 5,287,501 (15.4%) | 464x | 1,325,978 (8.0%) | 98x |
| 8,192 bp | 3,656,394 (10.6%) | **378x** | 721,506 (4.3%) | **66x** |
| 12,288 bp | 1,830,893 (5.3%) | 242x | 257,907 (1.6%) | 32x |
| 16,384 bp | 887,251 (2.6%) | **142x** | 96,665 (0.6%) | **15x** |
| 24,576 bp | 181,093 (0.5%) | 39x | 14,550 (0.1%) | 3x |

The SMF channel tracks the Pol II channel to within ~1% at every width in both
datasets (e.g. embryo SMF 3,647,286 reads / 377x at 8 kb), so the two modalities
impose the same width ceiling and the shared-molecule set is not the limiting
factor.

**This corrects an earlier reading of the threshold percentages.** "Only 10% of
reads reach 8 kb" sounds disqualifying but is not, because long reads carry
disproportionately many bases: that 10.6% of embryo reads still gives **378x at
8 kb and 142x at 16 kb**. Long-range training is comfortably supported on the
embryo data. It is **not** supported on S2, where 8 kb leaves 66x and 16 kb
leaves 15x from under 100,000 reads.

So the two datasets fail in opposite directions, which is worth stating plainly:

- **Embryo** — ample depth out to 16 kb, but no Pol II signal.
- **S2** — real Pol II signal, but only enough depth for 1-4 kb windows.

Prototyping on S2 therefore means accepting a **2 kb window** (233x / 230x, the
same width as the existing 100-epoch recipe), and treating 8 kb+ joint modelling
as something that needs either a working embryo Pol II experiment or deeper S2
sequencing. A 4 kb S2 run at ~146x is a plausible middle step.

Per-chromosome 1024 bp bin depth (main chromosomes):

| chrom | embryo SMF | embryo Pol II | S2 SMF | S2 Pol II |
|---|---|---|---|---|
| chr2L | 700x | 365x | 267x | 142x |
| chr2R | 700x | 366x | 269x | 143x |
| chr3L | 695x | 364x | 236x | 125x |
| chr3R | 687x | 359x | 250x | 133x |
| chr4 | 724x | 381x | 222x | 117x |
| chrX | 577x | 296x | 163x | 86x |
| chrY | 271x | — | — | — |
| chrM | 35,038x | — | 2,497x | 1,147x |

The chrX/autosome ratio is 0.82 in the embryo (consistent with mixed-sex embryos)
and 0.64 in S2. Embryo SMF uniformity: 99.3% of main-chromosome bins >= 100x,
96.3% >= 400x, median 681x; only 40 bins have fewer than 20 call sites.

Jointly usable bins (both channels deep enough):

- Embryo (SMF >= 100x, Pol II >= 50x): **129,603 of 130,540 = 99.3% = 132.7 Mb**
- S2 (both >= 50x): **124,369 of 130,345 = 95.4% = 127.4 Mb** (chrX worst at 83.8%)

**Drop chrY, chrM and `chrUn_*`.** chrY and chrM carry the *highest* per-read Pol II
methylation rates in both datasets (embryo chrY 0.0186 and chrM 0.0162 against
0.0134 autosomal; S2 chrY 0.0556 against ~0.019) — on a channel whose whole signal
is a ~1-2% excess, that is mismapping into repeats, not Pol II.

## 3. Why the embryo Pol II channel fails

### 3.1 Bulk TSS metaprofile

Against the top-5% Pol II CAGE TSS set (1,107 sites, 100 bp bins, +/-2 kb):

| | background rate | peak | enrichment |
|---|---|---|---|
| S2 DMSO | 0.0250 | 0.0630 | **2.52x** |
| 2-3 hr embryo | 0.0099 | 0.0120 | **1.21x** |

The embryo peak is real — exactly at offset 0, with no neighbouring bin elevated —
but the TSS-specific *absolute* excess is 0.0021 against 0.0380, roughly 18x
weaker. The 2.5x lower **background** is not explained by ZGA timing and points at
the Hia5/antibody reaction.

### 3.2 Per-TSS core-vs-flank

Core +/-250 bp vs flank 1-2 kb, binomial z, on all CAGE TSSs with >= 1,000 coverage
in both zones:

| | TSSs tested | enr > 1.5x & z>3 | enr > 2x | enr > 3x | median enr |
|---|---|---|---|---|---|
| Embryo | 12,635 | **703 (5.6%)** | 76 (0.6%) | — | **1.002** |
| S2 | 12,603 | **3,756 (29.8%)** | 1,515 (12.0%) | 235 (1.9%) | **1.178** |

The typical embryo promoter has *no* Pol II enrichment. Ignore a "z>3 alone"
count (34.9% in the embryo): at 300x depth and ~600 A sites per window a 1% shift
clears z=3 while meaning nothing biologically.

### 3.3 Top bins genome-wide are artifacts

Ranking all 130,540 embryo bins by enrichment over background, the top bins are
*depleted* at TSSs: 3.0% of the top 100 overlap a CAGE TSS against 13.4% expected
(0.22x). They form contiguous multi-kb blocks — `chr2L:6,431,744-6,435,840` (5
consecutive bins, 25-58x), `chr3L:23,372,800-23,378,944` (7 bins),
`chrX:3,605,504-3,609,600` (5 bins) — in introns and intergenic space with no
promoter. Pol II does not make kilobase domains.

**Consequence for data preparation: training regions cannot be chosen by Pol II
signal strength in either dataset; that selection returns artifacts. Region
selection must be annotation-driven.**

### 3.4 HMM tracts, with a validating positive control

Embryo 2_3hr R1 merged HMM: 40,196,029 segments; **1,534,472 marked** (mean width
431 bp) and 38,661,557 unmarked (mean 3,125 bp); **1,142,317 of 37,480,067 reads
(3.05%)** carry >= 1 marked segment. Marked widths are dominated by the shortest
bucket (844,787 under 100 bp) with a 48,709-segment tail at >= 3 kb.

Overlap of marked tract midpoints with CAGE TSS +/-500 bp (which covers 13.9% of
the main-chromosome genome):

| width class | embryo RNAPII-2SP | H3K4me3 control |
|---|---|---|
| < 100 bp | 1.14x | 1.90x |
| **100-500 bp** (Pol II-plausible) | **1.04x** | **1.76x** |
| 500 bp - 2 kb | 1.02x | 0.99x |
| > 2 kb | 0.89x | 0.80x |
| all | 1.08x | 1.84x |

H3K4me3 (`20260326_WT_embryo_2_4hr_chrSMF_H3K4me3_R1`, 6.07% of 11.2 M reads
marked) is the same lab, same embryo system, same HMM, same test, same TSS set —
and it clears 1.76x. **The test detects a promoter-localised mark when one is
present.** The embryo Pol II data gives chance. In both datasets the >2 kb class is
depleted, independently confirming the long blocks of 3.3 as artifacts.

*Caveat, labelled:* the CAGE TSS set is not embryo-specific, so some real signal
could hide behind genes inactive at 2-3 hr. But H3K4me3 at 2-4 hr clears 1.76x
against the *same* set, so that defence does not survive the control.

## 4. Option C on S2: modelling the raw Pol II calls as a second channel

Three representations were considered:

- **(A) per-read binary** — what `split_mbed_by_marked.py` emits. Wrong level for
  a per-position sequence model; collapsing a ~400 bp footprint on a 2.5 kb
  molecule to one bit discards the position.
- **(B) per-position tract occupancy** — rasterise the HMM segment TSV onto the
  read. Dense binary, same shape as the existing `smf` tensor.
- **(C) raw A-methylation calls** — `m`/`u`/`x` per A site, treated like the SMF
  channel.

**Option C is the recommended training target on S2, and the numbers support it.**

SMFNet models a distribution over molecules, not a per-molecule classification. A
Pol II tract is not a weak uniform shift; it is a **run of co-methylated A sites**,
and within-molecule covariation is what the diffusion model is good at
(cf. the covariation work in the 2026-12-02 note). The relevant question is
therefore not the genome-wide marginal rate but whether a bound molecule is
separable from an unbound one inside one training window.

At S2's density — 584 calls per 2,442 bp read, 1 per 4.2 bp — a **1024 bp window
carries ~245 A calls**:

| molecule | expected methylated calls in 1024 bp | separation from background |
|---|---|---|
| background (rate 0.024) | 5.9 | — |
| tract at local rate 0.10 | 24.5 | ~7.7 sigma |
| tract at local rate 0.30 | 73.5 | ~28 sigma |

So individual Pol II-carrying molecules are **unambiguously identifiable from raw
calls** within a single training window. The channel is sparse in the marginal but
not sparse in information.

How much of the data carries it, three independent ways that agree:

| measure | S2 DMSO | embryo |
|---|---|---|
| HMM-marked molecules | **11.3%** (1,884,180 / 16,647,850) | 3.05%, but at chance w.r.t. TSSs |
| reads with >= 5% per-read meth rate | **11.25%** | 4.70% |
| reads with >= 10% | 5.02% | 2.24% |
| implied bound fraction from bulk TSS excess (assuming ~0.30 local tract rate) | **~13%** | **<1%** |
| promoters with detectable signal | **3,756 (29.8%)** | 703 (5.6%) |

The bulk-derived ~13% and the HMM's 11.3% agree to within the uncertainty of the
assumed tract rate, which is a meaningful cross-check on both. S2 marked reads
average 4,244 bp against 2,285 bp unmarked — a length bias to control for, since a
longer read has more chance of containing a tract.

**Verdict.** On S2, roughly **one molecule in nine** carries Pol II and about
**3,800 promoters** show it: enough positives for a generative model to learn a
bimodal per-molecule distribution. On the embryo, under 1% of molecules and ~700
promoters, with the HMM unable to localise tracts to promoters at all — option C,
B and A all fail there, because there is nothing at promoters to encode.

Proposed design, to be confirmed before implementation (`AGENTS.md` requires
discussing input/output encoding changes first):

- **Train on (C)**, keeping both channels symmetric and letting the model discover
  tracts rather than inheriting the HMM's errors as ground truth.
- **Evaluate against (B)**: does the model generate molecules the HMM would segment
  as marked, at the right loci and the right frequency? Far more informative than
  per-site cross-entropy on a 2% channel.
- Keep **(B) available as an auxiliary target behind a config flag** in case raw
  calls train poorly; it is cheap to materialise from the same TSV — but the S2
  TSV must first be regenerated.
- Expect to need **per-channel loss weighting**: the Pol II channel has 3.3x more
  sites per bp than SMF and a ~50x lower positive rate.

## 5. Asymmetric training: SMF on both datasets, Pol II on S2 only

The independent per-modality masking times make this natural rather than a hack.
An embryo molecule is simply one whose **Pol II channel is entirely missing**,
which SMFNet's existing missing-call code already represents; the masked
cross-entropy then contributes no Pol II loss terms for that molecule, and the
embryo data trains only the SMF marginal. No new mechanism is needed beyond
admitting a wholly-absent channel.

The payoff is that the two datasets' weaknesses are complementary (§2.2): the
embryo has the depth and the long reads, S2 has the Pol II signal.

Pooling embryo R1 + embryo R2 + S2 for the SMF channel (R2 SMF: 14,440,918 reads,
mean 3,240 bp, 349x, p50 1,701 bp — Colm says the replicates correlate well and
can be merged):

| window | SMF pooled (R1+R2+S2) | SMF depth | Pol II (S2 only) | Pol II depth |
|---|---|---|---|---|
| 2,048 bp | 27,603,992 | **1,233x** | 6,689,214 | **233x** |
| 4,096 bp | 14,045,488 | 942x | 2,664,371 | 147x |
| 8,192 bp | 5,773,572 | **587x** | 721,506 | **66x** |
| 16,384 bp | 1,311,371 | **210x** | 96,665 | 15x |

SMF at 16 kb reaches 210x from 1.31 M molecules — a genuinely trainable
long-range accessibility model, which neither dataset supports alone. The Pol II
channel still caps at ~2-4 kb.

At a 2 kb window, S2 molecules are **~24%** of the pooled SMF set
(6,584,797 of 27,603,992), so roughly a quarter of each batch would carry
cross-modal supervision.

**The hard part is domain shift, not plumbing.** S2 cells and 2-3 hr embryos are
different biological systems, and they differ measurably in the SMF channel
itself: mean per-read methylation **0.368 (S2) vs 0.280 (embryo R1)**, and bulk
TSS accessibility enrichment 1.93x vs 1.53x. Pooling without conditioning would
have the model learn a blend of two accessibility landscapes. Two existing
mechanisms apply directly:

- the `nd_condition` branch's **zero-initialised per-read FiLM conditioning with
  label dropout for classifier-free guidance** (2026-12-16 note) — a sample /
  cell-type token is exactly the shape it already accepts;
- **`b_m` conditioning** from the cardioid work, which is the right handle for
  the 0.368 vs 0.280 global labelling difference specifically.

*Speculative, flagged as such:* with a sample token in place, one could ask the
model to generate **embryo** Pol II — transferring a cross-modal mapping learned
only on S2 to the embryo condition. That is the scientifically interesting payoff
and arguably the main reason to do asymmetric training rather than training on S2
alone, but nothing here tests whether the mapping transfers across cell types, and
there is no embryo Pol II ground truth to validate it against. Treat it as a
hypothesis, not a plan.

Open risk worth stating: the SMF channel gets ~4x more data than the Pol II
channel sees, so the shared trunk will be fit mostly by accessibility. Whether
that helps the Pol II channel (better sequence representations) or starves it
(gradient imbalance) is an empirical question; per-channel loss weighting is the
obvious knob.

## 6. Proposed chromosome split

dm6 main chromosomes: chr2L 23,513,712; chr2R 25,286,936; chr3L 28,110,227;
chr3R 32,079,331; chr4 1,348,131; chrX 23,542,271; chrY 3,667,352; chrM 19,524.

The ChromBPNet-style fold used throughout the human work (val chr8/chr20, test
chr1/chr3/chr6) does not transfer: *Drosophila* has only five usable sequences
(chr2L, chr2R, chr3L, chr3R, chrX), so holding out two arms each for val and test
would leave under half the genome. One val arm and one test arm is the right
shape, and the richest arm belongs in training.

**Train chr2L + chr3R + chrX + chr4 · validate chr2R · test chr3L.**
Drop chrY, chrM and all 1,862 `chrUn_*` scaffolds.

Balance on S2 (the prototyping dataset):

| split | chroms | usable bins | % | TSSs with Pol II signal |
|---|---|---|---|---|
| train | chr2L, chr3R, chrX, chr4 | 73,586 | 59.2% | 2,272 |
| val | chr2R | 24,122 | 19.4% | 747 |
| test | chr3L | 26,661 | 21.4% | 737 |

Per-chromosome S2 signal rates are uniform (26.7-31.8% of promoters), so no arm is
anomalous and the split is not distorted by either channel. ~740 Pol II-positive
promoters per held-out arm is thin but workable for a channel-specific metric, and
there are >24,000 windows per arm for the SMF channel. The same split applies
unchanged to the embryo data if we return to it.

# Reproducing this

All analysis scripts and the exact commands are in
[`scripts/`](drosophila-pol2-smf-joint-modeling-data-assessment/scripts/README.md),
copied out of a session scratch directory so they survive. Nothing here reads the
29-98 GB per-read mBEDs; everything uses the small derived tracks
(`*_freqs_std_collapsed_*.bed.gz`, `*_read_stats_*.bed.gz`, `dm6_HMM_regions.tsv`),
which is what made the whole assessment cheap. Total compute was a few CPU-minutes
per pass on the **Seneca login node** — no Slurm job was submitted.

Two environment notes specific to Seneca:

```bash
export PATH=/home/diamant/repos/SMFNet-dev/.pixi/envs/default/bin:$PATH   # tabix
cd /home/diamant/repos/SMFNet-dev
CONDA_OVERRIDE_CUDA=12 pixi run --frozen python -I scripts/analyze.py
```

`CONDA_OVERRIDE_CUDA=12` is required because the login node has no GPU driver and
the `gpu` pixi feature declares `system-requirements = { cuda = "12" }`.

Two mistakes worth not repeating, both recorded in `scripts/README.md`:

- Shell `join` on `chrom_bin` keys **silently drops bins** (lexicographic order:
  `chr2L_1000` before `chr2L_1001`), which gave wrong usable-bin counts until
  redone in Python (`s2_join.py`).
- A `tabix` *position* query over-samples long reads, since it returns everything
  overlapping that point. This briefly produced a spurious "reads are 31-33 kb"
  conclusion; only a full pass over `read_stats` gives the true length
  distribution.

# Related Notes

- [Covariation decline and LR annealing](../2026-12-02/covariation-decline-annealing.md):
  source of the 100-epoch recipe (10-epoch warmup, cosine to an 85% LR floor,
  Muon + EMA) intended for this model, and the reason per-molecule covariation —
  not the marginal rate — is the right lens on a sparse channel.
- [Health-status conditional SMFNet](../2026-12-16/health-status-conditional-fiberseq-setup.md):
  the `nd_condition` branch's zero-initialised FiLM conditioning is the closest
  existing mechanism to per-modality conditioning, and that branch carries
  `src/smf_net/figwig_data.py`.
- [Per-molecule m6A rate in GM12878 Fiber-seq](../2026-11-12/fiberseq-per-read-m6a-rate.md):
  directly comparable per-read methylation rates (GM12878 median 0.087) against
  S2 Pol II 0.024 and embryo Pol II 0.0134.
- [Private dev repo](../2026-11-09/private-dev-repo.md): why this work lives in
  `kundajelab/SMFNet-dev`.

# Open Questions

- **Regenerating the S2 HMM segment TSV.** Needed for the (B)-based evaluation.
  Ask Colm, or re-run `m6A_HMM_discrete_v11_fast_sharded.py` ourselves.
- **Which branch to build on.** `main` carries Till's standalone `figwig_loader/`;
  `nd_unet_figwig` / `nd_condition` carry `src/smf_net/figwig_data.py` and the
  100-epoch recipe. The two file sets are disjoint. Probably a new branch off
  `nd_condition`.
- **Encoding change needs sign-off.** `AssayType`, `get_valid_mask`, `SMFItem` and
  `CNNConfig.input_channels = 3` all assume one channel; `AGENTS.md` gates input/
  output encoding changes behind discussion.
- **Did the embryo Hia5/antibody reaction underperform?** The 2.5x lower background
  is the specific evidence to put to Colm, alongside the fact that his H3K4me3
  embryo run and his S2 RNAPII run both work.
- **QC asymmetry** between `methFiltered` SMF and `methUnfiltered` Pol II — whether
  to impose a matched filter so the shared-molecule set is consistent.
- **Where to stage converted output.** Home has ~36 GB headroom (46 GB quota);
  `/scratch` has 39 TB free and is writable. Unresolved whether to convert S2
  (9.8 GB SMF + 33.7 GB Pol II mBED) or the embryo's 214 GB.
- Whether the `chrUn_*` scaffolds and chr4 are worth keeping at all.
- For the asymmetric plan: does a sample/cell-type condition token suffice to
  keep the two accessibility landscapes separate, or does the Pol II channel
  need its own trunk? And does a cross-modal mapping learned on S2 transfer to
  the embryo condition at all — untested, and untestable without embryo Pol II
  ground truth.
- Whether to pull in the other embryo DE_SMF runs (1_2hr, and the many 2_4hr
  marks) to enlarge the SMF-only pool further.

# Sources

- Email from Colm Doyle (EMBL) with the four mBED paths, the
  1_2hr/2_3hr timepoints, the R1/R2 mergeability note, and the offer of
  HMM-split marked reads.
- `/g/krebs/cdoyle/DrosEmbryo_SMF_analysis/SMF_ONT/20260714_WT_embryo_2_3hr_chrSMF_RNAPII_2SP_R1/`
  (embryo 2_3hr R1, incl. `add_sequencing/merged/`), and `.../20260820_..._R2/`
- `/g/krebs/cdoyle/DrosEmbryo_SMF_analysis/SMF_ONT/20260319_S2_cells_chrSMF_RNAPII_2SP_DMSO_R1_R2_merge/`
  (S2 DMSO, incl. `DE_SMF/m6A_HMM_analysis/coaccess_analysis/S2_cells/DMSO_split_mBED/`)
- `/g/krebs/cdoyle/DrosEmbryo_SMF_analysis/SMF_ONT/20260326_WT_embryo_2_4hr_chrSMF_H3K4me3_R1/dimelo/HMM_analysis/dm6_HMM_regions.tsv`
  (positive control)
- `/g/krebs/boulanger/DB/Annotation_genome/Dmelanogaster/dm6/TSSs_CAGE_dm6_unique_All-TSSs_-500-500bp.bed`
  (22,138 CAGE TSS windows) and `..._top5polII_-500-500bp.bed` (1,107)
- `/g/krebs/boulanger/DB/Genome_indexes/dm6.fa` and `dm6.fa.fai`
- `figwig_loader/mbed_to_figwig.py` and `figwig_loader/README.txt` in
  `kundajelab/SMFNet-dev@main`
