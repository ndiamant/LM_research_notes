---
title: "Drosophila SMF + RNA Pol-II joint modeling: Colm Doyle's mBED data assessed on dm6 (SMF excellent at ~700x; the 2-3 hr embryo Pol II channel has no promoter signal — 1.21x bulk TSS, 703/12,635 TSSs, HMM tracts at 1.04x chance vs 1.76x for an H3K4me3 control — while S2 DMSO gives 2.52x, 3,756/12,603 TSSs and 11.3% HMM-marked molecules, so prototype on S2; proposed split train chr2L+chr3R+chrX+chr4 / val chr2R / test chr3L; two-channel figwig converter built on nd_chromsmf and all three datasets converted, which revealed the two channels are aligned independently and disagree on placement for 0.26% of shared reads; then, on review, that ONT simplex reads carry calls on one strand per molecule — + on C/A, - on G/T, 0 mixed of 40,000 — so the cg_gc mask would silently drop half the SMF data, resolved by storing a true reverse flag and canonicalising to + in the loader since the two strands' methylation rates agree to 1-2%; --target-depth 256 thinning was the wrong default and so is switching thinning off, settled at 2048 with 4,096 lanes; and read IDs are not unique within an mBED, 6,262 duplicated genome-wide but none on chr4, which was silently dropping molecules; the reconversion is now done and verified on all 18 chromosome-dataset pairs — 61.2 M molecules and 23.4 billion calls in 13.1 GB against v1's 32.5 M and 14.7 billion, and 97.89% of all 62.5 M source molecules retained against v1's 51.96% (S2 76.33% -> 95.81%, embryo R1 30.65% -> 98.35%, embryo R2 72.58% -> 99.17%, each counted against the source mBEDs after two earlier retention claims turned out to have been back-calculated from the converter's own output), which roughly doubles pooled SMF calls and retires the long-range concern; strand disagreement between the channels now rejects the pairing, 388 of 15.2 M S2 molecules, half of them with identical spans in both channels; and the smfnet-chromsmf-lanes storage format is specified in full, including the two facts a loader cannot get wrong — value 0 means both 'no molecule' and 'molecule, no call', and has_pol2 is the only thing separating 'no Pol II bound' from 'no Pol II assay')"
date: 2026-12-23
project: smfnet
agent: Claude Opus 5 (Claude Code)
status: draft
sources:
  - /g/krebs/cdoyle/DrosEmbryo_SMF_analysis (EMBL Seneca)
  - Email from Colm Doyle (EMBL), four mBED paths
  - /g/krebs/boulanger/DB/Annotation_genome/Dmelanogaster/dm6
  - kundajelab/SMFNet-dev@nd_chromsmf (data_preparation/chromSMF)
  - data_preparation/SMF-ONT/extract_mbed.py and vendor/nf-smfont (strand handling)
tags:
  - drosophila
  - dimelo
  - rna-pol-ii
  - multimodal
  - data-assessment
  - data-conversion
  - strand
  - negative-result-corrected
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

**Update 2026-12-24: the data is converted** (*Details* §7). A two-channel figwig
converter is on branch `nd_chromsmf`; all three datasets — S2 two-channel plus both
embryo SMF replicates, 32.5 M molecules and 14.7 billion calls in 7.7 GB (**the v1
build; the fourth-pass update below replaces these numbers**) — are built
and round-trip verified. Building it surfaced one fact about the supplied data that
the derived tracks could not show: **the SMF and Pol II channels are aligned
independently, and for 0.26% of shared read IDs they place the molecule somewhere
genuinely different** (§7.3). Those pairings are rejected rather than merged; merging
them fabricates molecules spanning both loci.

**Update 2026-12-24 (second pass, after a code review of the converter).** Two things
about the converted data need revising before it is trained on, both in *Details* §8-9.
ONT simplex reads carry calls on **one strand per molecule** — `+` molecules on `C`/`A`,
`-` molecules on `G`/`T` — which the strand-collapsed derived tracks of §§1-6 hid
completely. A loader using the existing `cg_gc` eligible-site mask would silently drop
about half the SMF data. Separately, the `--target-depth 256` thinning used for the §7.2
files **was the wrong default**: extra lanes are nearly free on disk, unthinned S2 chr4 is
lossless at 4,096 lanes, and thinning therefore discarded more molecules than simply
raising the cap would have. Both point to one reconversion.

**Update 2026-12-24 (third pass).** Both are settled and the reconversion is running.
Strand is **recorded** per molecule, inferred from dm6 at every call position, and the
two strands turn out to measure the same thing to within 1-2%, so the loader can
canonicalise everything to `+` orientation for free — *Details* §8.2 (Option A). Thinning
is **retained but defanged**, `--target-depth 2048 --max-lanes 4096`, which is inactive
outside the 0.35% of the genome that is coverage hotspots and keeps 99.1% of chr4's
records against 78.9% before (§9.4). Two further silent-failure paths closed on the way:
duplicate read IDs within one mBED were dropping molecules on five of six chromosomes
(§7.4), and molecules of undetermined strand were being written as `+` (§7.5). **chr4 has
now proven unrepresentative three times** — on the pairing threshold, the hotspot rate and
the duplicate IDs — so nothing here is believed until chrX agrees.

**Update 2026-12-24 (fourth pass). The reconversion is done and measured** — all three
datasets, 18 chromosomes, every one round-trip verified: **61.2 M molecules and 23.4
billion calls in 13.1 GB**, against v1's 32.5 M and 14.7 billion (§9.5). Counted against
the source mBEDs, the build **holds 97.89% of all 62.5 M molecules Colm's pipelines
called, against v1's 51.96%**. Embryo R1 gains **3.21x** because it was the replicate v1
thinning hurt worst — 30.65% retained then, 98.35% now — which retires the long-range
concern §9.1 raised: pooled SMF calls roughly double and §5's 16 kb argument is back on its
original footing. Strand splits 49.97-50.22% on every chromosome and `strand unknown` is
**0** across all 23.4 billion calls. One rule changed as a result: **strand disagreement
between the two channels now rejects the pairing** (§8.2), decided on the full six-chromosome
count rather than chr4's — it costs 388 molecules' Pol II channels of 15.2 M, and on chrX
50 of the 99 cases had *identical* spans in both channels, so no span-based check could
have caught them.

**Update 2026-12-24 (fifth pass).** §7.1 is now a full specification of the storage format
rather than a sketch of the encoding — the three files per chromosome, the lane-packing
invariant and the three ways it can be misread, the molecule table's columns and dtypes,
the metadata, how to read a molecule or a window back, and what differs from the fiberseq
layout it is modelled on. Writing it out turned up two wrong retention claims in the
fourth pass, both since corrected and both the same mistake: **a retention figure
back-calculated from the converter's own output rather than counted against its input.**
Depth thinning discards molecules before any counter sees them, so `0 skipped and
0 dropped` does not mean lossless. Counting the source mBED records directly gives
**97.89% of 62.5 M molecules retained across the three datasets**, against v1's 51.96% —
embryo R1 at 98.35% rather than the "~99.9%" previously asserted, embryo R2 at 99.17%
rather than "exactly lossless".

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
- **ONT simplex reads carry calls on one strand per molecule** (`+` -> SMF on `C`,
  Pol II on `A`; `-` -> `G` and `T`), verified at 20,000 reads per channel with **zero
  mixed and zero undeterminable** reads, split ~50/50. `get_valid_mask` for `cg_gc`
  returns top-strand `C` only, so a loader using it loses ~half the SMF data silently.
  §8.
- **The two strands measure the same thing** — per-read methylation 0.0194 (`+`) vs
  0.0191 (`-`) for Pol II, 0.3449 vs 0.3438 for SMF — so canonicalising every molecule
  to `+` orientation in the loader costs nothing. **Decision: store raw coordinates plus
  a true `reverse` flag; canonicalise at sampling time (Option A).** §8.2.
- **Thinning to 256x was the wrong default**, but turning thinning *off* is also wrong:
  the lane cap then decides what is lost, arrival-order-biased. **Adopted
  `--target-depth 2048 --max-lanes 4096`**, which is inactive outside the hotspots
  (1.5-3.2% of reads, 0.2-0.4% of sites) and keeps 99.1% of chr4's records against
  78.9% before. §9.4.
- **Read IDs are not unique within an mBED:** 6,262 duplicated across the six S2 SMF
  files at a uniform ~0.04% — and **none on chr4**, the chromosome an earlier version
  generalised the opposite claim from. The merge was silently dropping them. §7.4.
- **The two channels are aligned independently.** For 0.26% of shared read IDs
  (41,536 of 15.8 M) the SMF and DiMeLo mBEDs place the molecule at genuinely
  different loci; those pairings must be rejected, not merged over their union. Rates
  vary 9x across chromosomes (chr4 0.041%, chrX 0.368%). §7.3.
- **Discarding Pol II reads with no SMF partner costs 2.8% of the Pol II methylated
  calls** while dropping 5.0% of the records, because those reads are half the length of
  paired ones. Confirmed on all six chromosomes. **Decision: ignore them.** §9.3.
- **The storage format is `smfnet-chromsmf-lanes` v1** — three files per chromosome
  (`.fw` lane-packed calls, `.molecules.npz` table, `.meta.json` provenance), one `uint8`
  per base holding both channels at `value = smf + 3 * pol2`, **opposite polarity between
  them**. Two facts are load-bearing for any loader: **`value == 0` means "no molecule"
  and "molecule, no call" alike**, so a window is uninterpretable without the table's
  `[start, end)`; and **`has_pol2` is the only thing separating "no Pol II bound" from "no
  Pol II assay"**. Full spec in §7.1.
- **Converted data exists and is current:** branch `nd_chromsmf`, `value = smf + 3 * pol2`
  per base, **61.2 M molecules / 23.4 billion calls / 13.1 GB** under
  `/scratch/diamant/chromsmf/`, 18 of 18 chromosomes round-trip verified. Use
  `v3_S2_DMSO` + `v2_embryo_R1` + `v2_embryo_R2`. §7, §9.5. The v1 build (512 lanes,
  thinned to 256x, no strand, 32.5 M molecules) is superseded but kept on disk.
- **The build holds 97.89% of all 62.5 M source molecules against v1's 51.96%** — S2
  76.33% -> 95.81%, embryo R1 30.65% -> 98.35%, embryo R2 72.58% -> 99.17%, each measured
  against a direct count of the source mBED records rather than inferred from the output.
  This roughly doubles pooled SMF calls (7.29 G -> 14.25 G) and retires the long-range
  concern in §9.1. The `target / median_depth` thinning model predicts v1's loss to within
  0.2-2.5 points on the autosomes but is **4-14 points out on chrX**, whose depth is the
  most skewed in every dataset. §9.5.
- **Strand disagreement between the channels now rejects the pairing** — 388 of 15.2 M S2
  molecules (0.0025%), and on chrX 50 of 99 such pairs had *identical* spans in both
  channels, so `spans_overlap` could never have caught them. §8.2.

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
  sites per bp than SMF and a ~15x lower positive rate (0.024 vs 0.368 in S2).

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

## 7. The figwig converter, and what building it revealed about pairing

*Added 2026-12-24.* The data is now converted. Branch
[`nd_chromsmf`](https://github.com/kundajelab/SMFNet-dev/tree/nd_chromsmf) off
`nd_condition`, 15 commits through `a3033f0`, in `data_preparation/chromSMF/` with
43 tests in `tests/test_chromsmf_figwig.py`. This resolves the "which branch" and
"where to stage output" questions below.

### 7.1 The `smfnet-chromsmf-lanes` format, in full

*Expanded 2026-12-24.* Converting one chromosome writes **three files** side by side,
and all three matter:

| file | what it is |
|---|---|
| `<chrom>.fw` | the calls, as a figwig file: one `uint8` track per lane |
| `<chrom>.molecules.npz` | the molecule table — where each molecule sits and which lane holds it |
| `<chrom>.meta.json` | the table's metadata as a readable sidecar, plus the full command line |

The writer is `LaneWriter` in `data_preparation/chromSMF/chromsmf_figwig.py`; the layout
string recorded in every file is `smfnet-chromsmf-lanes`, version 1.

#### Lane packing

Molecules are packed into **lanes** — the rows of a genome browser's pileup. Each
molecule takes the lowest-numbered lane whose previous occupant has already ended by its
start, so the lane count a chromosome needs is its **maximum depth**, not its molecule
count. The figwig file is therefore one `uint8` track per lane, named `lane0 …
lane{n-1}`, each the full length of the chromosome and mostly zero.

Three consequences are worth stating plainly, because each is a way to misread the file:

- **A lane is not a read group.** Lane 7 holds thousands of unrelated molecules at
  different loci along the chromosome. Nothing links two molecules sharing a lane, and
  nothing keeps a molecule's neighbours in the pileup stable from one window to the next.
  Molecules are identified only through the table.
- **`value == 0` is ambiguous**: it means "no molecule here" and "a molecule with no call
  here" alike. A window cannot be interpreted without the table — the table's
  `[start, end)` is the only thing separating *outside the read* from *inside the read,
  no call*.
- **Depth past the cap is dropped, not wrapped.** `--max-lanes` is hard: a molecule
  arriving when every lane is busy is discarded and counted in `n_dropped` (§9.5 has the
  rates; worst case anywhere is 0.308%).

#### The value encoding

One `uint8` per base per molecule holds both channels: **`value = smf + 3 * pol2`**,
range 0-8, decoded as `(value % 3, value // 3)` — `decode()` in the module. Per channel:

| code | SMF channel | Pol II channel |
|---|---|---|
| 0 | no call, or no molecule | no call, or no molecule |
| 1 | accessible (mBED `m`) | no Pol II (mBED `u`) |
| 2 | protected (mBED `u`) | Pol II present (mBED `m`) |

which gives this table of lane values:

| value | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|---|
| SMF | — | open | closed | — | open | closed | — | open | closed |
| Pol II | — | — | — | absent | absent | absent | **present** | **present** | **present** |

**The two channels have opposite polarity**, and this is the single most dangerous
thing in the format: SMF methylated means *accessible*, DiMeLo methylated means
*protein occupied*. The mapping arrays are therefore written out separately —
`SMF_FROM_MBED = [0, 1, 2, 0]` and `POL2_FROM_MBED = [0, 2, 1, 0]`, both indexed by the
mBED state (`0` none, `1` `m`, `2` `u`, `3` `x`) — rather than shared, and asserted
against each other in the tests. Uncertain (`x`) calls become no call in both channels.
**Code minus one is the SMFNet call** in either channel, matching the fiberseq layout:
`-1` no call, `0` accessible / no Pol II, `1` protected / Pol II present.

#### The molecule table

`np.load("<chrom>.molecules.npz")` yields seven parallel arrays, one row per molecule
written, **sorted by `start`** (stable sort), plus the metadata blob:

| key | dtype | meaning |
|---|---|---|
| `start`, `end` | `int64` | the molecule's span, half-open, in **raw dm6 coordinates** |
| `lane` | `int16` | which track of the `.fw` holds it — hence the 32,767-lane ceiling |
| `reverse` | `bool` | true if the molecule was sequenced on the minus strand (§8) |
| `has_smf`, `has_pol2` | `bool` | which channels this molecule actually carries |
| `read_id` | `S36` | the mBED read ID (a UUID); **not unique within a file**, see §7.4 |
| `metadata` | JSON in a `str` scalar | the dict below |

Two of these columns carry the load for everything else in this note:

- **`has_pol2` is what lets an SMF-only sample sit in the same pooled set** (§5). It is
  false for every molecule of both embryo replicates, and false for the 0.73% of S2
  molecules whose Pol II partner was absent or rejected. A loader **must mask the Pol II
  channel for those molecules rather than read their zeros as "no Pol II bound"** —
  nothing in the `.fw` itself distinguishes the two, since both are code 0.
- **`reverse` is the molecule's true strand, and the coordinates are left as the mBED
  had them.** The file is deliberately *not* canonicalised; flipping to `+` orientation
  is the loader's job (§8.2, Option A).

`metadata` carries the layout and channel description, every setting the run used
(`smf_mbed`, `pol2_mbed`, `keep_unmatched`, `target_depth`, `salt`, `max_lanes`), the
full `command` line, and the counts: `n_molecules`, `n_dropped`, `n_lanes`,
`chrom_length`, `n_smf_calls`, `n_pol2_calls`, `n_with_smf`, `n_with_pol2`, and the
per-class pairing tallies `both`, `smf_only`, `pol2_only`, `skipped`, `span_mismatch`,
`disjoint`, `minus_strand`, `strand_unknown`, `strand_mismatch`, `duplicate_read_id`.
`<chrom>.meta.json` is this same dict, so a conversion can be audited — including which
mBEDs and which flags produced it — without loading the table at all. Every per-chromosome
figure in §9.5 was read from these sidecars rather than re-derived.

The table is not a rounding error on disk: `np.savez` is uncompressed and `read_id` is
fixed-width 36-byte ASCII, 63% of the table's bytes, so the tables are **3.3 GB of the
13.1 GB build** and 1.7 GB of embryo R1 alone. Compressing them or dropping `read_id`
after verification would be an easy win if space ever matters; it does not today.

#### Reading it back

One molecule is three lines, and this is exactly what `verify_chromsmf_figwig.py` does:

```python
with np.load(table_path(path)) as t:
    start, end, lane = int(t["start"][i]), int(t["end"][i]), int(t["lane"][i])
values = FigWigReader(path).read(chrom, [start], end - start, tracks=[lane]).reshape(-1)
smf_code, pol2_code = decode(values)
```

A *window* instead means reading all lanes over `[start, start + width)` and using the
table to find which rows overlap it. `figwig_windows.py` reads only `start`/`end` from
these tables, so the existing region-selection step runs against them unchanged.

#### Container parameters, and what differs from the fiberseq layout

The figwig container uses a **4,096-base tile with 32 lanes per group**, rather than
figwig's default 16,384-base tile, which reads a 2 kb window of 32 molecules about 2x
faster. Calls are written in blocks of `64 x 4096 = 262,144` bases as molecules pass out
of scope. Input must arrive sorted by start to within `REORDER_SLACK = 100,000` bases,
and nothing appears at the output path unless the writer's context manager exits
cleanly — a failed conversion leaves no half-written file to mistake for a good one.

This follows `data_preparation/fiberseq/calls_figwig.py` (layout `smfnet-lanes`)
deliberately, so the downstream tooling is shared. Three things differ:

1. **Two channels in one byte** instead of one call per byte — the whole point.
2. **`has_smf` / `has_pol2`** replace fiberseq's `haplotype` column, because the relevant
   per-molecule fact here is which assay the molecule carries.
3. **`reverse` is populated** rather than written `False` throughout (§8.2). The v1 files
   in §7.2 predate this and have it `False` everywhere, which is a lie, not a default.

`MAX_LANES` in `chromsmf_figwig.py` and `--max-lanes` in `chromsmf_to_figwig.py` both
default to 4,096 (single source of truth).

#### Depth thinning

`--target-depth` (now **2,048**; it was 256 for the v1 files) hashes the read ID with
blake2b and accepts the molecule with probability `target / local_depth`, local depth
taken from a 128 bp grid built in a prior pass over the SMF mBED. The decision is
therefore **stable across runs and identical for both channels of a molecule**, and it is
taken *before* the call string is decoded, which is most of the per-record cost.

Thinned molecules are never yielded, which has a consequence that matters for reading
§9.5: **they reach no counter.** `n_molecules + n_dropped` equals the source record total
only on a chromosome where no site exceeds the target. §9 is the story of choosing this
number, and getting it wrong twice.

> **Historical note — see §9.** An earlier draft claimed 512 lanes would "drop 99%" of
> molecules without thinning; that conflated *fraction of embryo R1 molecules at a locus
> with depth > 512* (98-99% because embryo R1 median depth is ~850x) with *fraction
> dropped* (~43% on embryo R1, and only 7.0% on S2 chr4, falling to 0% at 4,096 lanes for
> 3 MB more on disk). Thinning to 256 therefore discarded far more data than raising the
> lane cap would (the superseded v1 build below), and the current build uses 2,048 / 4,096
> as a hotspot-only backstop.

### 7.2 Converted output

**This is the build to train on.** All eighteen chromosome-dataset pairs round-trip
verified against the source mBEDs with `verify_chromsmf_figwig.py`, under
`/scratch/diamant/chromsmf/`, converted at `--target-depth 2048 --max-lanes 4096` with
strand recorded and strand-disagreeing pairs rejected:

| sample | directory | molecules | with Pol II | SMF calls | Pol II calls | `.fw` | `.npz` |
|---|---|---|---|---|---|---|---|
| S2 DMSO (two-channel) | `v3_S2_DMSO` | 15,233,174 | 15,121,848 (99.27%) | 2,761,074,485 | 9,165,979,914 | 4.8 GB | 829 MB |
| embryo 2-3hr R1 (SMF only) | `v2_embryo_R1` | 31,625,036 | 0 | 8,076,138,281 | — | 3.5 GB | 1.7 GB |
| embryo 2-3hr R2 (SMF only) | `v2_embryo_R2` | 14,320,968 | 0 | 3,408,227,687 | — | 1.5 GB | 779 MB |
| **total** | | **61,179,178** | | **14,245,440,453** | **9,165,979,914** | **9.8 GB** | **3.3 GB** |

**61.2 M molecules and 23.4 billion calls in 13.1 GB**, taken from the `.meta.json`
sidecars. Per chromosome, and against v1, see §9.5. Molecules dropped past the 4,096-lane
cap total 21,650 across all three datasets (0.035%). Note that the Pol II channel is
carried by 99.27% of S2 molecules and by none of the embryo's — which is the asymmetry
§5's training plan is built on, made explicit per molecule rather than per file.

The directory names are an artifact of how the reconversion went, not a versioning
scheme: `v2_*` was the first run at the new settings, and S2 was then rebuilt as `v3_*`
when the strand-rejection rule of §8.2 was adopted. **`v2_S2_DMSO` is still on disk and
is not the one to use** — see the caution at the end of §9.5.

#### The superseded v1 files

| sample | molecules | paired | SMF calls | Pol II calls | size |
|---|---|---|---|---|---|
| S2 DMSO (two-channel) | 12,136,486 | 99.71% | 2,240,330,098 | 7,384,907,163 | 4.6 GB |
| embryo 2-3hr R1 (SMF only) | 9,856,756 | — | 2,534,649,000 | — | 1.7 GB |
| embryo 2-3hr R2 (SMF only) | 10,481,116 | — | 2,517,784,388 | — | 1.7 GB |

32.5 M molecules and 14.7 billion calls in 8.0 GB, in `S2_DMSO`,
`embryo_2_3hr_R1_smf` and `embryo_2_3hr_R2_smf`. **512 lanes, thinned to 256x, `reverse`
written `False` throughout** — superseded as a training input by §8.2 and §9.4 but kept
on disk as a fallback and for diffing against the current build. They are reproducible in
~2.7 CPU-hours, so nothing here is precious. The whole set is 21 GB including both
builds, which is small enough that the `/scratch`-vs-home question is moot either way.

### 7.3 The two channels are aligned separately, and 0.26% disagree about where the read is

**This is a property of the supplied data, not of the converter, and it was not
visible from the derived tracks used for §§1-6.** The SMF and DiMeLo calls are
basecalled and aligned independently, so a read ID present in both mBEDs is not
always at the same locus in both.

The metric is **reciprocal overlap as a fraction of the shorter span**: for spans
`[s1,e1)` and `[s2,e2)`, `overlap = min(e1,e2) - max(s1,s2)` over
`shorter = min(e1-s1, e2-s2)`. Normalising by the shorter span (not the union)
deliberately ignores end-trimming and containment, which are benign and routine, so
the metric falls only when the two alignments genuinely sit apart.

Measured on all six S2 chromosomes with `check_pairing.py` (columns are mutually
exclusive and sum to shared IDs):

| chrom | shared IDs | identical | >=0.99 | .9-.99 | .5-.9 | <0.5 | no overlap | rejected |
|---|---|---|---|---|---|---|---|---|
| chr2L | 3,105,511 | 3,067,595 | 28,803 | 17 | 96 | 180 | 8,820 | 0.290% |
| chr2R | 3,409,924 | 3,366,502 | 31,418 | 33 | 65 | 56 | 11,850 | 0.349% |
| chr3L | 3,277,796 | 3,239,856 | 30,885 | 33 | 49 | 36 | 6,937 | 0.213% |
| chr3R | 3,985,787 | 3,940,712 | 38,303 | 33 | 47 | 68 | 6,624 | 0.168% |
| chr4 | 142,930 | 141,646 | 1,225 | 1 | 0 | 0 | 58 | 0.041% |
| chrX | 1,879,202 | 1,855,171 | 17,042 | 18 | 64 | 42 | 6,865 | 0.368% |
| **all** | 15,801,150 | 15,611,482 | 147,676 | 135 | 321 | 382 | 41,154 | **0.263%** |

Such a molecule is **unpaired**: the SMF alignment is kept and the Pol II placement
discarded. Pairing one invents a molecule spanning both loci, carrying SMF calls at
one end and Pol II calls at the other — on chr4 a median of 17.5 kb of lane each,
**1.19 Mb of fabricated coverage on a 1.35 Mb chromosome**.

Two cautions about that table. The distribution is bimodal but the middle is a thin
tail, not an empty gap: 456 pairs genome-wide lie between 0.5 and 0.99, so
`MIN_RECIPROCAL_OVERLAP` can sit anywhere in that range and 0.5 is just a round number
in the sparse region. And **chr4 is not representative** — it is the best-behaved
chromosome by 4-9x, with nothing below 0.99 except the fully disjoint.

The 0.5 threshold does, however, earn its place almost everywhere: `check_pairing.py`
reports that the overlapping group reaches below `--min-overlap` on **five of the six
chromosomes**, chr4 again the sole exception. It was adopted on chrX evidence alone and
I expected it might be over-fitted to that chromosome; chrX was simply where it was
first noticed.

### 7.4 Read IDs are not unique within an mBED

*Added 2026-12-24.* A paired record is usually one read in two places, but not always:
the same read ID can appear **twice in the same file**, as two alignments of one read.
Genome-wide, the S2 SMF mBEDs carry **6,262** duplicated IDs:

| chrom | duplicated SMF read IDs | rate |
|---|---|---|
| chr2L | 1,284 | 0.041% |
| chr2R | 1,422 | 0.041% |
| chr3L | 1,332 | 0.040% |
| chr3R | 1,658 | 0.041% |
| chr4 | **0** | **0%** |
| chrX | 566 | 0.030% |

The rate is strikingly uniform at ~0.04% — and **chr4 has none at all**, which is why an
earlier version of §7.3 claimed read IDs were unique and inferred from that claim that
every disagreeing pair was one read placed twice. Some fraction of the 41,154 "no
overlap" rows is instead duplicate alignments; the converter does not distinguish the
two cases, and neither does the table above it.

This mattered because the merge buffers unmatched records keyed by read ID, so a second
record with the same ID **overwrote the first and dropped it silently** — never yielded,
never counted. Fixed; the displaced record is now released as unmatched and reported as
`duplicate read IDs`. The loss was ~6,000 molecules of 15.8 M, so the practical cost was
negligible, but it was a silent path on five of six chromosomes and chr4 is the one place
it could not have been caught.

### 7.5 Five bugs, and why the obvious checks missed them

Worth recording, because each hid from a check that looked sufficient:

1. **`--slack` defaulting to 0 — the consequential one.** The merge streams both files
   in coordinate order and buffers a record until the other stream passes its start by
   `--slack`. At zero, a record is released as unmatched the instant the other stream
   steps past it, so over deep coverage *every* molecule whose two alignments do not
   start at the identical base was unpaired: 340 on chr4 (0.24%), of which only 58
   deserved it. Default is now 10,000; slack 2,000 and 100,000 give identical output,
   so no real pair needs more than ~2 kb.
2. **Pairing by read ID alone**, fixed by the overlap test in §7.3.
3. **A bare overlap test**, generalised from chr4 before the other five chromosomes
   were measured. Corrected to the 0.5 threshold.
4. **Duplicate read IDs overwriting each other in the merge buffer** (§7.4), silent on
   five of six chromosomes.
5. **Molecules of undetermined strand written as `+`.** Once strand is recorded (§8),
   writing `reverse = False` for a molecule whose strand could not be inferred is the
   *dangerous* default under Option A: it hands a possible `G`/`T` molecule to the `+`
   pool, where the loader's eligible-site mask blanks its calls. Those molecules are
   now dropped and counted (`strand unknown`). Zero of them on chr4, but the cost of
   being wrong is silent data loss rather than a crash, so the safe branch is cheap.

The call-by-call verifier **cannot** catch any of these: it clips each mBED record to
the molecule's window, so two records at unrelated loci both land inside their union
span and compare equal. It now also checks that a molecule's span is the union of its
sources' spans. And the `disjoint` counter read a reassuring **0** on real data for a
while — not because the data was clean, but because zero slack had already thrown
those pairs away for the wrong reason, along with 282 good ones. A clean number from a
check that cannot fail is worth distrusting.

Note also that the run-time `disjoint` counter and `check_pairing.py` measure
different things and will not agree: chrX reports 513 against 6,907 rejectable pairs
in the raw mBEDs, because a pair starting more than `--slack` apart never meets in the
merge at all and is simply released unmatched, and because thinning removes reads
first. The molecule's fate is the same; only the accounting route differs.

## 8. Strand: ONT simplex reads carry calls on one strand per molecule

*Added 2026-12-24, prompted by a code review of the §7 converter.* This is a property of
the data that §§1-6 missed entirely, because the derived tracks are strand-collapsed.

ONT simplex sequencing reads **one strand per molecule**, unlike PacBio CCS Fiber-seq.
So a `+` molecule carries SMF calls on reference `C` (in `CG|GC`) and Pol II calls on
reference `A`; a `-` molecule carries SMF on `G` and Pol II on `T`. Verified by looking
up every call position against dm6 for 400 S2 chr4 reads per channel:

| channel | all-`A` / all-`C` reads | all-`T` / all-`G` reads | mixed |
|---|---|---|---|
| Pol II | 194 | 206 | **0** |
| SMF | 188 | 212 | **0** |

Every read is 100% pure on one base; the split is ~50/50 and there are no ambiguous
reads in the sample. Repeated at **20,000 reads per channel**, the result holds exactly:
**0 mixed reads and 0 reads with no strand-diagnostic base**, splitting 10,080/9,920
(Pol II) and 10,050/9,950 (SMF). Strand is therefore recoverable for every molecule in
practice, not merely for most.

Crucially, **the two strands measure the same thing**:

| channel | `+` reads | `-` reads | `+` meth rate | `-` meth rate |
|---|---|---|---|---|
| Pol II | 10,080 | 9,920 | 0.0194 | 0.0191 |
| SMF | 10,050 | 9,950 | 0.3449 | 0.3438 |

A 1-2% difference on rates that differ 18x between channels. There is no strand-specific
bias to preserve, so **canonicalising every molecule to one orientation loses nothing** —
which is what makes Option A below cheap rather than a compromise.

This also explains §2's otherwise odd "1 Pol II call per 4.2 bp"
in a 58% AT genome — single-strand `A`-only calling predicts ~1 per 3.4 bp before LLR
filtering, where both strands would predict ~1 per 1.7 bp.

Two independent confirmations inside the repo: `data_preparation/SMF-ONT/extract_mbed.py`
already infers strand from the reference and shifts minus-strand events onto the cytosine
anchor (skipping ambiguous reads), and `compute_masks_cg_gc` sets `C = dna == 1` for
*both* the CG and GC masks, so `get_valid_mask` for `cg_gc` returns top-strand `C` only.

### 8.1 What this breaks downstream

1. **A loader using `cg_gc_accessibility` would silently drop ~half the SMF data.** Every
   `-`-strand molecule's calls sit on `G` and would be masked to `-1`, while its `T`-strand
   Pol II calls survive — so half the sampled reads would be blank in SMF.
2. **Widening eligible sites is necessary but not sufficient.** Even with `{C, G}` and
   `{A, T}`, no real molecule carries calls on both strands. Unmasking both at sampling
   time generates molecules at **twice the training call density**, with `+` and `-`
   sites co-occurring as they never do in the data. Sampling has to unmask one strand
   per molecule (half `{C_in_CG_GC, A}`, half `{G_in_CG_GC, T}`).
3. **Reverse complement is a plain flip here, and must not use the cytosine shift.**
   Keeping raw genomic coordinates makes RC exact — flipping a `+` molecule's `(C, A)`
   gives a valid `-` molecule's `(G, T)`, with no CpG/GpC shift and no lossy `CGC`/`GCG`
   collapse. `reverse_complement_dna_and_smf` is built for the collapsed convention (its
   docstring assumes "calls sit on top-strand cytosines") and is the wrong helper for this
   layout. `FigwigSMFDataset` never reads `table["reverse"]` anyway; it takes
   `reverse_complement` as an argument.

So raw genomic coordinates are the *better* convention for this data, not a deficiency —
the converter's README previously said the opposite and has been corrected.

### 8.2 The decision: store raw, canonicalise in the loader (Option A)

The two halves of this are separable, and separating them is the whole of the answer.

**Storage keeps the truth.** The converter writes raw genomic coordinates and the real
`reverse` flag, inferred per molecule by looking every call position up against dm6
(not a sample of them — an early version checked only the first eight calls, which is
exactly the shortcut that would miss a chimeric record). Mixed-strand records would be
rejected; none exist. Both channels' strands are inferred independently and compared.

**The loader canonicalises per window orientation.** Because all `reads_per_region` in
one item share a single DNA sequence `[B, 4, L]`, canonicalisation operates at the
**item/orientation level** (not by flipping individual `-` reads against a forward DNA
window): a forward item (`rc = False`) draws only `+` molecules (`~reverse`), and an RC
item (`rc = True`, 50% in training) takes `rc(dna)`, draws only `-` molecules (`reverse`),
and plain-flips their call arrays along `L`. Validation/evaluation scores both
orientations per region. The model therefore only ever sees SMF on `C`-in-`CG|GC` and
Pol II on `A`. This is **Option A**, and it is preferred over carrying mixed strands
through the model because:

- the eligible-site mask stays a function of sequence alone, so `get_valid_mask` needs
  one new rule (`a`, for Pol II) rather than a strand argument threaded through it;
- sampling needs no per-molecule strand draw, and cannot produce the doubled call
  density of §8.1 item 2;
- it costs nothing, per the per-strand rates above.

RC here is a **plain flip**, not `reverse_complement_dna_and_smf`: on raw coordinates,
flipping a `-` molecule's `(G, T)` gives a valid `+` molecule's `(C, A)` exactly, with no
CpG/GpC shift and no lossy `CGC`/`GCG` collapse. The existing helper is built for the
collapsed top-strand convention and is the wrong tool for this layout.

Recording strand also buys a **pairing check independent of §7.3**: a genuine pair's two
records must come from the same strand, and that test shares no assumption with span
overlap.

**Decision (2026-12-24): strand disagreement rejects the pairing**, discarding the Pol II
placement and keeping the SMF record, exactly as a disjoint pair is handled. Measured over
the complete S2 set:

| chrom | mismatches | per 100,000 molecules |
|---|---|---|
| chr2L | 53 | 1.72 |
| chr2R | 81 | 2.54 |
| chr3L | 87 | 2.69 |
| chr3R | 65 | 1.66 |
| chr4 | 3 | 2.11 |
| chrX | 99 | **5.93** |
| **all** | **388** | **2.55** (0.00255%) |

Three things decided it. The rule is **sound a priori** — a molecule is sequenced on one
strand, so a pair whose records disagree is either a bad alignment or two reads sharing an
ID, and neither should be merged. It is **nearly free**: 388 of 15,233,174 molecules lose
their Pol II channel, 298,827 Pol II calls of 9.17 billion (0.0033%), with the molecule
count and the SMF channel unchanged. And it is **genuinely independent of span overlap**,
which is the part that needed measuring rather than asserting: the check only ever sees
pairs that already passed `spans_overlap`, and on chrX only 49 of the 99 mismatched pairs
had differing spans at all — **the other 50 had identical start and end coordinates in
both channels** and came from opposite strands, so no span-based test, however tight,
could have found them.

chrX's rate is 2.2-3.6x every autosome's, mirroring its position as worst chromosome for
pairing disagreement (§7.3), retention and lane pressure (§9.5). chr4's figure rests on 3
events and is statistically compatible with almost anything; it is in the table for
completeness, not as evidence.

This was deliberately held as a counter until all six chromosomes reported, because "the
rule is sound and 3 is a tiny number" from chr4 alone is the same reasoning that produced
bug 3 in §7.5.

None of the loader half is implemented. `AGENTS.md` gates input/output encoding changes
behind discussion, and this is one.

## 9. Depth thinning: wrong at 256x, wrong switched off, right at 2048x

### 9.1 The lane budget is nearly free

figwig packs molecules into lanes, needs at least as many lanes as the maximum depth, and
drops molecules that find no free lane. Unthinned on S2 chr4:

| max lanes | molecules kept | dropped | file |
|---|---|---|---|
| 512 | 133,429 | 7.00% | 41 MB |
| 1,024 | 137,513 | 4.16% | 43 MB |
| 2,048 | 141,363 | 1.47% | 44 MB |
| 4,096 | **143,478** | **0.00%** | 44 MB |
| *thinned to 256* | *113,165* | *0.03% past lanes* | *41 MB* |

**Disk cost of extra lanes is negligible** — empty lanes compress away — so thinning to
256 discards 30,313 molecules on chr4 that a higher cap would have kept for 3 MB. The
binding cost of a high cap is *writer memory*, `BLOCK x n_lanes`, about 1 GB at 4,096
lanes and ~16 GB at the 62,000 that fully lossless conversion of the deepest chromosome
would need.

Thinning does have one real virtue I under-stated at first: it changes *which* molecules
are lost. Dropping past the lane cap discards whichever molecules arrive once lanes are
full, which within a pileup tracks start coordinate; thinning discards a uniform random
sample per locus. That argues for a high cap **plus** thinning as a backstop, not for
thinning as the primary mechanism.

Corrected retention figures for what is on disk now (the review's 27% compared
genome-wide read totals against six-chromosome output):

| dataset | median local depth (128 bp grid) | SMF records | written | kept |
|---|---|---|---|---|
| S2 DMSO | 145-299 | 15,900,049 | 12,136,486 | **76.33%** |
| embryo R1 | 631-887 | 32,154,657 | 9,856,756 | **30.65%** |
| embryo R2 | 261-371 | 14,440,918 | 10,481,116 | **72.58%** |

*(Record counts for the two embryo replicates were measured later, for §9.5; this table
originally carried "~30% (depth/target)" and "high; at target" in their place.)*

S2's median local depth is at or below the 256 target, so its loss is concentrated above
it; embryo R1 sits 2.5-3.5x above target, so it is thinned to ~30% almost everywhere.
Because thinning ignores read length, embryo R1's 16 kb full-span depth falls from §2.2's
**142x to ~40x**, pulling pooled 16 kb SMF from the 210x argued for in §5 to roughly 90x.
That constrains a later long-window phase, not the current S2-only 2 kb prototype.

> **Superseded for the current build.** Everything in this subsection describes the v1
> files at `--target-depth 256`. At the adopted 2,048 (§9.4) embryo R1 retains **98.35%**
> rather than 30.65%, both now measured against a count of the source records, so the
> 142x -> 40x collapse and the 210x -> 90x pooling loss **do not apply**; see §9.5. The
> table's own "~30% (depth/target)" and "high; at target" entries were estimates, and the
> measured values are 30.65% and 72.58%. The subsection is kept because the lane sweep and
> the arrival-order-bias argument are what chose the setting.

Do **not** fix this with length-biased selection on S2: §4 measured HMM-marked S2 reads
at 4,244 bp against 2,285 bp unmarked, so preferring long reads would inflate the apparent
Pol II bound fraction. A length-filtered companion file is only safe for embryo, which has
no Pol II channel to distort.

### 9.2 The hotspots

From per-site `called_sites` in the collapsed frequency track, against a genome median of
~235x per site: 26,341 sites exceed 2,000x, forming **101 regions covering 0.47 Mb, 0.35%
of the six-chromosome genome**, peaking at 2,000-44,357x (~190x over-representation).
Mostly 4-7.5 kb wide, largest 27 kb.

Duplicated 25-mers within each window, against mid-arm controls:

| region | peak | dup 25-mers |
|---|---|---|
| chr2L:21,426,673 | 9,454x | **88.9%** |
| chrX:23,213,741 | 14,213x | **55.5%** |
| chr2R:6,346,969 | **44,357x** | 12.2% |
| chrX:3,753,480 | 38,544x | 12.1% |
| chr3L:20,476,986 | 21,314x | 5.0% |
| 5 mid-arm controls | ~235x | 0-0.5% |

Hotspots are strongly repeat-enriched against controls, and `chr2L:21.43 Mb` is a clear
collapsed tandem array — that coordinate coincides with the reported position of the
histone gene cluster (~100 tandem copies of a 5 kb unit), though no gene or repeat
annotation is available on Seneca to confirm the identity. **But the two highest-coverage
hotspots are not locally repetitive**, so collapsed tandem arrays do not explain them;
the likely mechanism is *dispersed* repeat families whose copies mismap onto one
assembled locus, which a within-window test cannot detect. Settling it needs genome-wide
k-mer multiplicity.

Discarding reads in hotspots is not quite free: **10 of 101 regions overlap a CAGE TSS
window and 19 of 101 overlap an S2/OSC DHS** (median distance to the nearest TSS 8,150 bp).
That is under 0.09% of the ~22,000 regulatory features, and in those places there are
thousands of molecules where training needs tens — but it is not zero, and an earlier
claim here that window selection "would never pick them" was wrong.

### 9.3 Pol II-only reads: 4.7% of records, 2.6% of the signal

`--keep-unmatched smf` discards reads the SMF mBED does not have. Read counts overstate
what that costs, because those reads are short. Measured on **all six chromosomes**
(job 577849):

| class | reads | % reads | A calls | methylated | % of meth | meth rate |
|---|---|---|---|---|---|---|
| paired | 15,759,614 | 95.01% | 9,531,403,356 | 186,464,700 | **97.20%** | 0.0196 |
| rejected pairing | 41,536 | 0.25% | 15,691,497 | 435,664 | 0.23% | 0.0278 |
| Pol II-only | 786,747 | **4.74%** | 225,828,637 | 4,934,747 | **2.57%** | 0.0219 |

So discarding both non-paired classes drops 4.99% of the records but **2.80% of the Pol II
methylated calls**. Per chromosome the Pol II-only share runs 4.27% (chr4) to 5.17%
(chrX) of reads and 2.03% to 2.94% of methylated calls, so chr4 — unusually for this
project — was representative here.

Mean length is **1,077-1,285 bp against ~2,500 bp for paired reads**, which is the whole
of the discrepancy. Their methylation rate (0.0219) sits 12% above the paired set's
(0.0196), so they are not a population enriched for footprints in any way that matters;
dropping them costs ~2.6% of the signal roughly uniformly. Note methylated calls are a
*proxy*: at a ~2% genome-wide rate most `m` calls are background, so this is "2.6% of the
data in which footprints would be found", not 2.6% of footprints.

The reverse case is much rarer: **92,637 SMF records genome-wide** (0.59%) have no Pol II
record claiming their ID at all. Those are kept, as Pol II-blank molecules.

Likely cause, which ties to the QC asymmetry already open below: the SMF mBED is
`methFiltered_min_0.05_max_0.95` while the Pol II mBED is `methUnfiltered`, so a
Pol II-only read is mostly a read the SMF filter excluded — and short reads are exactly
those whose SMF methylation fraction most easily falls outside 0.05-0.95 by chance. On
that reading these are reads whose SMF channel was judged unreliable, which is a better
argument for dropping them than "they have no SMF channel". **Decision: ignore them.**

### 9.4 Settings adopted: `--target-depth 2048 --max-lanes 4096`

An earlier draft of this section recommended `--target-depth 0` (no thinning at all)
with a high lane cap. That is worse than it looks: with thinning off, the lane cap alone
decides what is lost, and loss past the cap is arrival-order-biased within a pileup
rather than a uniform sample. The adopted setting instead puts the thinning target *far
above* normal depth, so it is inactive everywhere except the §9.2 hotspots, where it
degrades gracefully instead of letting the cap truncate.

The justification is how little read mass sits above 2,048x:

| target | embryo R1 loss / reads above | sites above | S2 loss / reads above | sites above |
|---|---|---|---|---|
| 256 (old default) | **69.3% lost** (~99% above) | — | **23.7% lost** | — |
| **2,048** | **1.65% lost** (1.531% above) | 0.354% | **4.19% lost** (3.231% above) | 0.220% |

So the new target touches 1.5-3.2% of reads over 0.2-0.4% of sites — against a default
that was reshaping the majority of the data. And 4,096 lanes is both lossless on chr4
(§9.1) and comfortably inside the writer's `int16` lane column (32,767) at ~1 GB of block
buffer.

### 9.5 The reconversion, measured on all eighteen chromosome-dataset pairs

*Added 2026-12-24.* All three datasets have been reconverted at these settings and every
chromosome round-trip verifies. S2, per chromosome:

| chrom | molecules | retained of SMF records | dropped past 4,096 lanes | minus-strand | lanes used |
|---|---|---|---|---|---|
| chr2L | 3,083,163 | 98.77% | 0.012% | 50.05% | 4,096 |
| chr2R | 3,188,141 | 92.83% | 0.075% | 49.99% | 4,096 |
| chr3L | 3,238,120 | 98.24% | 0.101% | 50.05% | 4,096 |
| chr3R | 3,912,063 | 97.68% | 0.009% | 50.02% | 4,096 |
| chr4 | 142,230 | 99.13% | 0% | 49.97% | 3,096 |
| chrX | 1,669,457 | **87.89%** | **0.308%** | 50.22% | 4,096 |
| **all** | **15,233,174** | **95.81%** | 0.076% | 50.05% | — |

And across datasets, against the v1 build:

| dataset | median local depth | v1 molecules | v2/v3 molecules | gain | SMF calls | Pol II calls | size |
|---|---|---|---|---|---|---|---|
| S2 DMSO | 145-299 | 12,136,486 | 15,233,174 | 1.26x | 2,761,074,485 | 9,165,979,914 | 5.6 GB |
| embryo R1 | 631-887 | 9,856,756 | **31,625,036** | **3.21x** | 8,076,138,281 | — | 5.2 GB |
| embryo R2 | 261-371 | 10,481,116 | 14,320,968 | 1.37x | 3,408,227,687 | — | 2.3 GB |
| **all** | — | **32,474,358** | **61,179,178** | **1.88x** | **14,245,440,453** | **9,165,979,914** | **13.1 GB** |

**23.4 billion calls against v1's 14.7 billion, for 13.1 GB against 8.0 GB.** Five things
in this worth keeping:

1. **Retention is now measured against the source, not inferred.** This bullet previously
   back-calculated it from the molecule counts, which is wrong twice over: the `v2/v3
   molecules` column is not the source record total, because **thinned molecules reach no
   counter** (§7.1), and the two figures it quoted were chr2L's, not the dataset's. The
   denominator has to come from counting mBED records directly, which has now been done
   for both embryo replicates (job **591858**, and six serial `tabix | wc -l` passes for
   R2). S2's record total was already measured for §9.1. Against the source:

   | dataset | source records | v1 kept | current build kept |
   |---|---|---|---|
   | S2 DMSO | 15,900,049 | 76.33% | **95.81%** |
   | embryo R1 | 32,154,657 | 30.65% | **98.35%** |
   | embryo R2 | 14,440,918 | 72.58% | **99.17%** |
   | **all three** | **62,495,624** | **51.96%** | **97.89%** |

   **The build holds 97.89% of every molecule Colm's pipelines called, against v1's
   51.96%.** That is the cleanest single statement of what the reconversion bought.

2. **The thinning model predicts v1's loss well on autosomes and badly on chrX.** Expected
   v1 retention is `target / median_depth` once the median exceeds the target:

   | chrom | R1 median | R1 v1 kept | predicted | R2 median | R2 v1 kept | predicted |
   |---|---|---|---|---|---|---|
   | chr2L | 849 | 29.60% | 30.15% | 353 | 70.47% | 72.52% |
   | chr2R | 858 | 29.26% | 29.84% | 355 | 69.65% | 72.11% |
   | chr3L | 851 | 29.64% | 30.08% | 354 | 70.48% | 72.32% |
   | chr3R | 844 | 30.14% | 30.33% | 350 | 71.78% | 73.14% |
   | chr4 | 887 | 28.62% | 28.86% | 371 | 66.87% | 69.00% |
   | chrX | **631** | **36.27%** | **40.57%** | **261** | **83.82%** | **98.08%** |
   | **all** | — | **30.65%** | 31.65% | — | **72.58%** | 76.32% |

   On the autosomes it over-predicts by 0.2-0.6 points (R1) and 1.4-2.5 points (R2) —
   expected, since thinning uses *local* depth and a median understates how much read mass
   sits above the target. **On chrX it is out by 4.3 and 14.3 points.** chrX is the most
   skewed chromosome in both replicates — median 631 against a 61,920x peak in R1, median
   261 against 28,210x in R2 — so a large share of its reads sit far above target even
   where the median barely exceeds it. A median-based prediction is only trustworthy where
   the depth distribution is tight, which is the same fact §9.2 is about. In the current
   build chrX is correspondingly the worst chromosome in both: 93.46% retained in R1 and
   95.54% in R2, against 98.7-99.8% on every autosome.

   Two claims this replaces. **Embryo R2's build is not "exactly lossless"** (99.17%): that
   came from reading `0 skipped and 0 dropped` off the metadata, but `skipped` counts
   min-calls and Pol II-only rejections, `dropped` counts the lane cap, and *neither sees
   thinning* — and `dropped` was 3,404 anyway. Four of R2's six chromosomes peak above the
   2,048 target, so thinning did act: 116,546 molecules, 0.81%. And **embryo R1 retains
   98.35%, not the "~99.9%" earlier passes of this note asserted** — that figure was an
   inference from the molecule-count ratio, never a measurement. The direction of both
   errors is the same: a counter reading zero is evidence only about what that counter
   counts.
3. **This retires the §9.1 degradation.** Embryo R1 retains **98.35%** where v1 retained
   30.65%, so the 16 kb full-span depth collapse described there (142x to ~40x, pooling
   210x to ~90x) **does not apply to this build**; pooled SMF calls roughly double, 7.29 G
   to 14.25 G. One thing this is *not*: a re-measurement of depth by training-window width.
   §2.2's 715x / 378x / 142x came from `read_stats` passes over the raw mBEDs, and 98.35%
   retention of *molecules* does not mechanically transfer to depth at a given width,
   because thinning ignores read length while those figures are length-dependent. The
   loss is small enough that the figures almost certainly survive, but "almost certainly"
   is the honest word until it is measured on the `.fw` files — see *Open Questions*.
4. **4,096 lanes is the right cap.** Embryo R1 chrX peaks at **61,920x** local depth, the
   deepest point in the dataset and the source of the ~62,000-lane lossless figure; at
   target 2,048 it converts in 4,096 lanes losing 0.10%. Worst case anywhere is S2 chrX
   at 0.308%.
5. **Strand splits 49.97-50.22% on every chromosome** of 15.2 M molecules, and
   `strand unknown` is **0** across all 23.4 billion calls in both datasets. Inference has
   never once failed or abstained on real data.

**chrX is the worst chromosome everywhere, in all three datasets** — on retention (87.89%
S2, 93.46% R1, 95.54% R2, against 92.8-100% on the autosomes), on lane pressure (0.308%
dropped), on the accuracy of the thinning model (bullet 2), and on strand mismatch (§8.2).
The common cause is skew: its median depth is the lowest of the six in every dataset (145x
in S2, 631x in R1, 261x in R2) while its peak is among the highest (41,241x, 61,920x,
28,210x), so an unusually large share of its reads sit inside hotspots, which is exactly
where thinning acts. **It is also a training chromosome under the §6 split** — worth
remembering when its molecule counts come in low.

A caution for anyone comparing numbers: **S2 exists in two builds at these settings.** v2
(job 580710) predates the strand-rejection rule of §8.2; v3 (job 582306) applies it, and
is the one to use. They differ only in 388 molecules' Pol II channels and 298,827 Pol II
calls (0.0033%) — identical molecule count, identical SMF channel.

# Reproducing this

All analysis scripts and the exact commands for §§1-6 are in
[`scripts/`](drosophila-pol2-smf-joint-modeling-data-assessment/scripts/README.md),
copied out of a session scratch directory so they survive. Nothing there reads the
29-98 GB per-read mBEDs; everything uses the small derived tracks
(`*_freqs_std_collapsed_*.bed.gz`, `*_read_stats_*.bed.gz`, `dm6_HMM_regions.tsv`),
which is what made the whole assessment cheap. Total compute was a few CPU-minutes
per pass on the **Seneca login node** — no Slurm job was submitted.

The §7 conversion is the exception: it reads the full mBEDs and ran on Slurm
(`htc-el8`, account `krebs`), one chromosome per array task, from
`data_preparation/chromSMF/` on `nd_chromsmf`:

```bash
S2=/g/krebs/cdoyle/DrosEmbryo_SMF_analysis/SMF_ONT/20260319_S2_cells_chrSMF_RNAPII_2SP_DMSO_R1_R2_merge
OUT=/scratch/diamant/chromsmf/S2_DMSO; mkdir -p "$OUT/logs"
SMF=$S2/DE_SMF/mBED/S2_cells_RNAPII_2SP_DMSO_Cs_merged_methcalls_llr_2.0_mot_CG-GC_methFiltered_min_0.05_max_0.95.bed.gz \
POL2=$S2/dimelo/mBED/dimelo_S2_cells_DMSO_R1_R2_merge_methcalls_llr_2.0_mot_A_methUnfiltered.bed.gz \
FASTA=/g/krebs/boulanger/DB/Genome_indexes/dm6.fa.fai OUT=$OUT \
  sbatch -p htc-el8 -A krebs -o "$OUT/logs/%A_%a.log" chromsmf_to_figwig.sbatch
```

Omit `POL2` for an SMF-only sample; the sbatch runs `verify_chromsmf_figwig.py`
before reporting `DONE`. Final job IDs: **552046** (S2), **549766** / **549767**
(embryo R1 / R2), **552063** (the §7.3 pairing check). Cost was ~2.7 CPU-hours in
total; the longest task was S2 chr3R at 17 min, peak 6.0 GB against a 16 GB request.
The pairing check peaked at **8.4 GB against an 8 GB request** — request 16 GB if
rerunning it.

The §9.3 genome-wide Pol II accounting is job **577849**, `check_pairing.py` over the
six chromosomes, 9-11 GB peak and ~2 min per chromosome. The v2 reconversion at the
§8.2 / §9.4 settings is jobs **580710** (S2), **580711** / **580712** (embryo R1 / R2),
writing to `/scratch/diamant/chromsmf/v2_*` with v1 left in place; same sbatch, with
`-p htc-el10` and `--mem=16G --time=2:00:00` added. `htc-el8` had 3,079 jobs pending
against `htc-el10`'s 598 when these were submitted, which is worth checking with
`squeue -p <partition> -h -t pending | wc -l` before choosing. Because the sbatch
invokes the `.py` at execution time rather than copying it, a pending array task picks
up code edits made after submission — convenient here, a trap if not intended.

S2 was then converted once more as job **582306** -> `v3_S2_DMSO`, after the §8.2
strand-rejection rule landed. That is the build to use for S2; embryo is unaffected,
because the rule needs two channels. Submitting one dataset looks like:

```bash
S2=/g/krebs/cdoyle/DrosEmbryo_SMF_analysis/SMF_ONT/20260319_S2_cells_chrSMF_RNAPII_2SP_DMSO_R1_R2_merge
OUT=/scratch/diamant/chromsmf/v3_S2_DMSO; mkdir -p "$OUT/logs"
TARGET_DEPTH=2048 MAX_LANES=4096 \
SMF=$S2/DE_SMF/mBED/S2_cells_RNAPII_2SP_DMSO_Cs_merged_methcalls_llr_2.0_mot_CG-GC_methFiltered_min_0.05_max_0.95.bed.gz \
POL2=$S2/dimelo/mBED/dimelo_S2_cells_DMSO_R1_R2_merge_methcalls_llr_2.0_mot_A_methUnfiltered.bed.gz \
FASTA=/g/krebs/boulanger/DB/Genome_indexes/dm6.fa.fai OUT="$OUT" \
  sbatch -p htc-el10 -A krebs --mem=24G --time=1:00:00 -o "$OUT/logs/%A_%a.log" \
         chromsmf_to_figwig.sbatch
```

Copy the embryo mBED paths out of a previous run's log rather than retyping them: R1's
sits under an extra `mBED_methcalls/` level that the derived tracks beside it do not have,
and R2's has neither that level nor R1's `add_sequencing/merged`.

Resource notes at these settings, measured: peak RSS **16.5 GB** on S2 chr2R and 12.0 GB on
chr2L against a 24 GB request, so 24 GB is right and trimming it risks an OOM on chr3R.
Each chromosome takes 40 s (chr4) to 16 min (chr3R); the whole 18-task set is ~2.6
CPU-hours. Wall-clock is dominated by queue wait, and a **1-hour** `--time` gets backfilled
far better than 4 hours for a 19-minute job — three arrays sat 30 minutes at `--time=4:00:00`
and six tasks started within minutes of `scontrol update jobid=<id> TimeLimit=01:00:00`.

The per-chromosome tables in §9.5 come from a small log parser kept with the session
scratch, which reads the settings header, the `wrote` line's counters, and the verifier's
verdict, and refuses to call a chromosome good unless both `OK: every sampled call
round-trips` and `DONE` are present. The same numbers are in the `.meta.json` sidecars
and can be read without the logs:

```bash
python - <<'PY'
import glob, json
for f in sorted(glob.glob("/scratch/diamant/chromsmf/v3_S2_DMSO/*.meta.json")):
    m = json.load(open(f))
    print(m["chrom"], m["n_molecules"], m["n_dropped"], m["n_lanes"],
          m["n_smf_calls"], m["n_pol2_calls"], m["target_depth"])
PY
```

Checking the **source** record total per chromosome — the denominator the retention
figures in §9.5 need, and which no counter in the converter produces, because thinned
molecules are discarded before they reach one — means counting mBED lines directly. That
is a full decompression pass (12 GB for embryo R2, 29 GB for R1), so it goes to Slurm as
one task per chromosome;
[`count_records.sbatch`](drosophila-pol2-smf-joint-modeling-data-assessment/scripts/count_records.sbatch)
is six lines around `tabix "$MBED" "$CHROM" | wc -l`, submitted as job **591707** for
embryo R1. Embryo R2's counts were taken the slow way first, as six serial `tabix` streams
on the login node, which took about eight minutes — submit the array instead. Check the
partition before doing so: `htc-el8` had 2,987 jobs pending against `htc-el10`'s 140 when
this ran, and the first submission (591701, `htc-el8`) was cancelled and resubmitted
rather than waited on.

Three Seneca-specific gotchas for the batch path. A batch script is not a login shell,
so `~/.local/bin` must be put on `PATH` explicitly for `pixi`. `NUMBA_CACHE_DIR`
must point at node-local storage, because array tasks starting together otherwise
compile figwig's kernels into the same shared-filesystem directory and can fail with a
stale file handle. And **`sbatch -o` must name a path on a shared filesystem**: `/tmp` is
node-local here, so an array pointed at a `/tmp/...` log directory runs, reports
`COMPLETED`, and leaves nothing behind — the first R1 count (job 591707) was lost exactly
that way and had to be rerun to `/scratch/diamant/chromsmf/counts/`.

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

Two more from the §7 work:

- **chr4 is the wrong chromosome to validate on.** It is the smallest and runs fastest,
  which makes it the natural test case, but it is also the best-behaved by 4-9x on
  every pairing measure. A rule generalised from it (the bare overlap test) had to be
  corrected once the other five were measured. Validate on chr4 *and* chrX.
- **`--keep-unmatched smf` is silent.** A molecule whose pairing is rejected looks
  identical in the output to one the Pol II file never had. Only the `disjoint`
  counter in the metadata distinguishes them, so read it.
- **`bedtools` is not installed on Seneca.** An intersect with `2>/dev/null` returned a
  clean "0 of 101 hotspot regions overlap a TSS", which was `command not found` counted
  as zero. A positive control — intersecting the two annotations with each other, which
  must overlap — caught it; the true answers are 10 and 19 (§9.2). Third instance in this
  project of a reassuring number coming from a check that could not fail, after the
  `disjoint` counter reading 0 and the call-by-call verifier passing mispaired molecules.
  **Give every "zero problems" result a positive control before believing it.**
- **Read `data_preparation/SMF-ONT/` before touching ONT mBED data.** The §7 converter was
  written without it, and it already contains strand inference from the reference
  (`extract_mbed.py`) — the exact thing §8 turned out to need.
- **Do not re-implement a decoder that already exists and is tested.** A throwaway script
  to measure strand purity re-derived the mBED cumulative-delta decoding, got the position
  offset wrong, and reported 19,999 of 20,000 reads as mixed-strand — flatly contradicting
  a verified 0-of-800. Redone with `mbed_io.decode_calls`, two directories away: 0 mixed,
  0 unclassifiable. The wrong answer was *more alarming* than the right one, which is the
  direction that wastes the most time.
- **`rm -f` on a log glob during a resubmit destroyed four completed results.** The
  chr2L/2R/3L/3R pairing logs from job 551212 had just finished when the glob cleared the
  directory; they had to be recomputed. Logs from a finished run are results, not
  scratch — move them aside rather than deleting, or write each run to its own directory.
- **A wrapper's fallback defaults silently shadowed the tool's own.** `chromsmf_to_figwig
  .sbatch` carried `TARGET_DEPTH=${TARGET_DEPTH:-256}` / `MAX_LANES=${MAX_LANES:-512}` and
  always passed the flags, so raising the converter's CLI defaults to 2048/4096 changed
  nothing for any batch run — and the log header printed `target_depth=256 max_lanes=512`
  as though that were the intended setting, which is what finally gave it away. A whole
  six-chromosome reconversion ran and verified clean at the old settings before this was
  spotted. The sbatch now passes each flag only when the submitter sets one. **Defaults
  belong in exactly one place**; a wrapper that repeats them is a second source of truth
  that no test compares against the first.
- **Calling a build lossless on the strength of counters that cannot see the loss.** The
  previous pass of §9.5 read `0 skipped and 0 dropped` off embryo R2's metadata and
  concluded the conversion was exactly lossless, making its molecule count the source
  record total and the basis of a retention check. But `skipped` counts min-calls and Pol
  II-only rejections and `dropped` counts the lane cap, while **depth thinning discards
  molecules before any counter sees them** — and `dropped` was not even zero (3,404). The
  real figure, measured by counting mBED records, is 99.17%. Two lessons, both already
  written elsewhere in this list and both re-learned anyway: a counter reading zero is
  evidence only about what that counter counts, and a denominator that comes from the same
  program as the numerator is not a check. **Where a pipeline discards input silently, the
  only honest denominator is a count of the input.**
- **Quoting one chromosome's number as the dataset's.** The same bullet gave embryo R1 and
  R2 retention as "30.0%" and "70.8%", which were chr2L's ratios, in a sentence about the
  datasets. Genome-wide R2 is 72.58%. The error was invisible because chr2L is the first
  log in the directory and the numbers were plausible — per-chromosome figures and
  dataset figures should never be written in the same units without saying which is which.
- **Retyping a path instead of copying it from the previous run's log.** Embryo R1's SMF
  mBED sits under an extra `mBED_methcalls/` level that the derived tracks beside it do
  not have, and R2's path has neither that level nor R1's `add_sequencing/merged`. The
  v2 submission dropped `mBED_methcalls/` and both embryo jobs died in under a second.
  Cheap only because the sbatch checks its inputs exist first: without that guard the run
  would have produced six empty `.fw` files, and the round-trip verifier samples molecules
  *from the table*, so an empty table has nothing to disagree with and reports `OK`.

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
- ~~**Which branch to build on.**~~ **Resolved:** `nd_chromsmf`, off `nd_condition`.
- ~~**Per-strand masks and one-strand-per-read sampling.**~~ **Resolved: Option A**
  (§8.2) — store raw coordinates plus a true `reverse` flag, canonicalise per window
  orientation in the loader (forward `dna` + `+` reads only, or `rc(dna)` + flipped `-`
  reads only; eval runs both orientations). The per-strand methylation rates differ by
  1-2%, so nothing is lost. Eligible sites stay a function of sequence alone; what
  remains is implementation: an `a` target rule for the Pol II channel, strand-filtered
  item orientation in `FigwigSMFDataset` (a plain flip, *not*
  `reverse_complement_dna_and_smf`), and per-strand depth checks in region selection.
  **Not started — gated on sign-off per `AGENTS.md`.**
- ~~**Whether strand disagreement should reject a pairing.**~~ **Resolved: yes** (§8.2),
  on the full six-chromosome count — 388 of 15.2 M S2 molecules (0.0025%), and the check
  is measurably independent of span overlap rather than merely argued to be, since 50 of
  chrX's 99 cases had identical spans in both channels. S2 was reconverted for it as
  `v3_S2_DMSO` (job 582306).
- **What the highest-coverage hotspots actually are.** The top two are not locally
  repetitive (§9.2), so collapsed tandem arrays do not explain them. Genome-wide k-mer
  multiplicity would settle whether dispersed repeat families are mismapping there. No
  gene or repeat annotation for dm6 is available on Seneca.
- ~~**Lane budget for the deepest chromosomes.**~~ **Resolved by not needing it:** a
  fully lossless cap would be ~62,000 lanes, which both exceeds the writer's `int16` lane
  column (32,767) and costs ~16 GB of writer memory at the current `BLOCK`. With
  `--target-depth 2048` the cap never binds — chr4 uses 3,096 of 4,096 and drops nothing
  — so the question is moot unless thinning is removed. Reducing `BLOCK` remains the
  lever if a truly lossless build is ever wanted.
- **Encoding change needs sign-off.** `AssayType`, `get_valid_mask`, `SMFItem` and
  `CNNConfig.input_channels = 3` all assume one channel; `AGENTS.md` gates input/
  output encoding changes behind discussion.
- **Did the embryo Hia5/antibody reaction underperform?** The 2.5x lower background
  is the specific evidence to put to Colm, alongside the fact that his H3K4me3
  embryo run and his S2 RNAPII run both work.
- **QC asymmetry** between `methFiltered` SMF and `methUnfiltered` Pol II — whether
  to impose a matched filter so the shared-molecule set is consistent.
- ~~**Where to stage converted output.**~~ **Resolved:** `/scratch/diamant/chromsmf/`,
  and the question turned out not to matter — the current build is 13.1 GB and 21 GB with
  the superseded v1 files still beside it, which fits in home's headroom if `/scratch` is
  ever purged. Re-converting is ~2.6 CPU-hours, so the files are reproducible rather than
  precious. Worth knowing if space ever does bind: **3.3 GB of the 13.1 is the molecule
  tables**, which are uncompressed `np.savez` with a fixed-width 36-byte `read_id` per
  molecule (§7.1).
- ~~**Whether to keep Pol II-only reads.**~~ **Resolved: ignore them**, and confirmed on
  all six chromosomes (job 577849). They are 4.74% of Pol II records but only 2.57% of
  methylated calls, because they average 1,077-1,285 bp against ~2,500 bp, and their
  methylation rate sits within 12% of the paired set's, so no distinct population is lost
  (§9.3).
- **Whether the pairing disagreement in §7.3 is worth raising with Colm.** 0.26% is
  small enough to discard, but it may indicate the two pipelines differ in more than
  trimming — and if the DiMeLo alignments are the weaker set, that bears on the
  channel we are trying to model. The per-chromosome spread (chr4 0.041% against chrX
  0.368%) hints at repeat content driving it. The §7.4 duplicate read IDs belong in the
  same conversation: ~0.04% of reads are aligned twice within one file, which is a
  property of his alignment step rather than of anything downstream.
- ~~**v2 reconversion results.**~~ **Resolved:** all 18 chromosome-dataset pairs converted
  and verified, §9.5. 61.2 M molecules, 23.4 billion calls, 13.1 GB.
- **Re-measuring depth by training-window width on the converted files.** §2.2's 715x /
  378x / 142x and §5's pooled 1,233x / 210x come from `read_stats` passes over the raw
  mBEDs, not from the `.fw` files. §9.5 now establishes retention properly — 98.35% for
  embryo R1, 97.89% across all three datasets, measured against a count of the source
  records — which makes it very likely those figures survive, but **retention of molecules
  is not depth at a width**: thinning ignores read length, so a loss concentrated in
  hotspots could still fall unevenly across widths. The `start`/`end` columns of the
  molecule tables answer it directly and cheaply; this is the obvious next measurement,
  and the one place a number in §§2.2/5 could still be wrong for the current build.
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
- `data_preparation/chromSMF/` on `kundajelab/SMFNet-dev@nd_chromsmf` — the §7
  converter, its `README.md`, and `check_pairing.py`, which produces the §7.3 table
