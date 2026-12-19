---
title: "What the 59 cardioid BPNet peak sets are (Ci = CRISPRi control, Myocd = MYOCD KD, numbers = shared cell-state clusters), a 654k-element consensus merge, inferred cluster identities, and a molecule-level probe in the 002_1/002_3 Fiber-seq showing even single-set peaks are open in a real minority of molecules rather than being peak-caller noise; recommended SMFNet candidate regions are the merge of all 59 sets kept at n_sets >= 2 (434,804 elements)"
date: 2026-12-18
project: cardioid
agent: Claude Code
status: draft
sources:
  - Peak sets downloaded 2026-12-18 to $SCRATCH/cardioid_peaks/peaks/ (see the download note)
  - Metzl-Raz, Zhao et al., bioRxiv 10.1101/2025.10.15.680997, full text via Europe PMC PMC12632746
  - Fiber-seq figwigs $SCRATCH/fiberseq/{002_1,002_3}/figwig
  - ENCODE cCRE V4 for RUES2-derived cardiomyocytes, ENCFF465WPJ
  - Scripts copied to cardioid-peak-sets-structure-and-fiberseq-match/scripts/ from $SCRATCH/smfnet_condition/cardioid/
tags: [cardioid, peaks, chrombpnet, bpnet, cell-states, crispri, myocd, fiberseq, candidate-regions, smfnet, consensus-peaks]
---

# Summary

Two questions about the 59 cardioid peak sets downloaded today
([download note](cardioid-bpnet-peaks-download.md)): what they are, and which of them match
the 002_1/002_3 Fiber-seq cardioids that the
[health-status conditional SMFNet work](../../smfnet/2026-12-16/health-status-conditional-fiberseq-setup.md)
needs candidate regions for.

**What they are.** The paper's Fig. 5 describes a CRISPR-interference experiment: control and
MYOCD-knockdown cardioids, sampled at days 0-1, 1.5-2, 3, 5 and 10. So `Ci` is almost certainly
the CRISPRi control and `Myocd` the MYOCD KD (inferred; the directory does not say). The numbers
are cell-state clusters from a clustering shared by the two conditions, and `Combin_30`/`Combin_31`
continue that numbering. Evidence for the shared numbering: of the 26 `Ci_k` clusters that have a
`Myocd_k` counterpart, the counterpart is the top-Jaccard neighbour for 18 (20 counting two exact
ties) and in the top 3 for 23. Build is hg38.

**No peak set corresponds to our samples.** These are from the lab's reference line, not the 002
family. What they give us is a cell-state-resolved reference, and since our cardioids are
unperturbed, the `Ci_*` sets are the relevant control arm.

**Candidate regions: merge everything, then drop singletons.** Merging summits within 250 bp gives
**654,330 consensus elements**. For scale, the paper's own consensus peakset is 628,378 elements,
though that is for the main differentiation atlas rather than this CRISPRi experiment, and it was
built differently (greedy non-overlapping 500 bp summit-centred bins ordered by MACS3 p-value, versus
250 bp single-linkage here). A molecule-level probe in our own Fiber-seq shows the sets form
a smooth frequency ladder with no cliff: even elements present in just one of the 59 sets have about
20x more fully-open molecules than their own flanks, so they are rare-state CREs, not noise. The
cutoff is therefore a training-budget decision. Recommendation: **all 59 sets merged, kept at
`n_sets >= 2`, which is 434,804 elements (14% of the genome, 2.6x the GM12878 candidate set)**,
carrying `n_sets` as a column so the threshold can be raised later without rebuilding.

A filter idea that **failed**: requiring a peak in a matched `Ci_k`/`Myocd_k` pair as a
reproducibility criterion that would not penalise rare states. In the 2-4 set tier, pair-reproducible
peaks had *lower* Fiber-seq excess accessibility than non-reproducible ones (0.0383 vs 0.0446). The
criterion carries no information about whether a peak is real.

# Key Points

- `Ci` = CRISPRi control, `Myocd` = MYOCD knockdown, numbers = cell-state clusters shared by both
  conditions (inferred from the paper, not documented in the directory).
- 59 sets merge to 654,330 consensus elements at a 250 bp summit tolerance; 219,526 are in exactly
  one set, 19,110 in all 59.
- Peaks in few sets are genuinely open in a few percent of molecules. They are not peak-caller noise,
  but at our depth (about 50 molecules per locus) they carry 0.4-1 open molecule per region, so they
  are usable as training data and useless for per-region proband/father tests.
- The matched-pair reproducibility filter does not separate real peaks from noise; drop the idea.
- Recommended candidates: merge of all 59, `n_sets >= 2`, 434,804 elements.
- Cluster identities inferred from marker-locus peak density (below) are a working map only; the
  authors' labels would be better.
- Weak and confounded, but the clusters whose specific peaks are most accessible in our Fiber-seq are
  the pre-cardiac mesoderm ones (1, 5, 6), not the ventricular CM ones (7, 24). Possibly relevant to
  which differentiation day the Fiber-seq cardioids were harvested, which is still unknown.

# Details

## Structure of the peak sets

All files are 1 kb fixed-width narrowPeak with summits at offset 500, called independently per
cluster, so coordinates rarely coincide exactly between sets (45 of about 2,100 chr21 starts shared
between `Ci_0` and `Myocd_0`). `scripts/peak_matrix.py` merges summits within 250 bp by single
linkage along the sorted order and writes a 654,330 x 59 boolean membership matrix. The paper's own
consensus procedure (Methods 5.8) instead sorts 500 bp summit-centred bins by MACS3 p-value and adds
them greedily if they do not overlap an accepted bin, giving 628,378 peaks for the main atlas; worth
copying if we ever need a non-overlapping set.

Build is hg38, not hg19: `Ci_0` has chr3 peaks ending at 198,157,750, past hg19's chr3 length of
198,022,430.

Thresholding the merge:

| Threshold | Elements | % genome at 1 kb | vs GM12878 (167,468 windows) |
| --- | --- | --- | --- |
| all | 654,330 | 21.1% | 3.9x |
| `n_sets >= 2` | 434,804 | 14.0% | 2.6x |
| `n_sets >= 3` | 358,088 | 11.6% | 2.1x |
| `n_sets >= 5` | 281,435 | 9.1% | 1.7x |
| `n_sets >= 10` | 197,623 | 6.4% | 1.2x |

Restricting to the control arm (`Ci_*` plus `Combin_*`) instead of all 59 removes roughly a fifth of
the elements at each threshold (528,928 for the full union).

## Inferred cluster identities

`scripts/cluster_states.py` scores each set by the fraction of consensus elements within 100 kb of a
marker gene's TSS that it contains, normalised by the set's genome-wide peak rate, then z-scored
across sets. Without the normalisation the ranking is just set size. Markers are from the paper's
Fig. 1-2 and 5.

| Likely state | Control clusters (highest z first) |
| --- | --- |
| pluripotent | Ci_11, Ci_3, Ci_0, Ci_8, Ci_12 |
| mesendoderm | Ci_13, Ci_17, Ci_14, Ci_27 |
| pre-cardiac mesoderm | Ci_22, Ci_5, Ci_6, Ci_1 |
| ventricular CM | Ci_7, Ci_24 |
| pacemaker-like CM | Ci_29, Ci_10 |
| endothelial | Ci_18, Combin_31 |
| endoderm / hepatoblast | Ci_26, Ci_19, Ci_21 |
| epicardial / mesenchymal | Ci_20, Ci_16, Ci_25 |
| non-neural ectoderm | Ci_28 |

`Myocd_15-0`, `Myocd_15-1` and `Myocd_25` score highest of all sets on the vCM markers while having
no `Ci` counterpart, which fits the paper's description of KD-specific alternative developing-CM
states that did not cluster with control vCMs. This map is an inference from locus-level peak
density; it should be checked against the authors' cluster labels.

The inference agrees with the Jaccard dendrogram, which groups Ci_0/2/3/4/8/11/12 (early), Ci_1/5/6/22
(mesoderm), Ci_7/16/20/24/25 (late), Ci_19/21/26 (endoderm).

## The tier probe: are low-tier peaks real?

The first pass averaged per-CRE core accessibility and looked discouraging: mean excess over flanks
was 0.031 for single-set elements and 0.043 for 2-4, against 0.248 for elements in 55 or more sets.
But a mean cannot distinguish "uniformly slightly open" from "fully open in a few percent of cells",
and the second is exactly what a rare-state CRE looks like in bulk Fiber-seq.

`scripts/molecule_tiers.py` pools the per-molecule accessible fraction over the core (summit +/- 150 bp)
and compares it against a null built from the same molecules' flanks (1-3 kb) over an equally sized
random subset of A/T sites, which matches both the library's m6A labelling rate and the sampling noise
of a short core. Fraction of molecules more than 50% open, chr20, all consensus elements:

| n_sets | 002_3 father | 002_1 proband | flank null | open molecules per region (father) |
| --- | --- | --- | --- | --- |
| 1 | 0.69% | 0.49% | 0.03% | 0.4 |
| 2-4 | 1.29% | 0.97% | 0.03% | 0.7 |
| 5-9 | 2.01% | 1.71% | 0.04% | 1.1 |
| 10-19 | 3.26% | 2.53% | 0.04% | 1.8 |
| 20-34 | 4.91% | 4.17% | 0.04% | 2.7 |
| 35-49 | 7.61% | 6.28% | 0.06% | 4.1 |
| 50-59 | 23.6% | 19.9% | 0.07% | 12.2 |

Every tier sits 15-25x above its null, so every tier contains real accessibility. There is no cliff to
put a cutoff at. The proband column is lower at every tier before flank subtraction, which is the known
labelling gap (genome m6A 0.081 vs 0.098); after subtracting flanks the two samples agree closely
(0.2207 vs 0.2189 excess in the top tier), so the gap is handled.

A weaker, independent check: single-set elements are near an active cardiomyocyte cCRE only 4% of the
time and near no ENCODE registry element at all 23% of the time, against 82% and 0% for elements in
40-59 sets. This is suggestive but cannot be decisive, because the ENCODE annotation is RUES2
cardiomyocytes and says nothing about endoderm or ectoderm states.

## Which clusters' peaks are most accessible in our Fiber-seq

`scripts/aggregate_probe.py` averages excess accessibility (core mean minus flank rate) over the peaks
specific to each cluster. Because clusters differ in how specific their specific peaks are, the raw
ranking is confounded by tier composition; the numbers below are standardised to a common `n_sets`
mix (`per_cluster_tier_adjusted.tsv`).

Most accessible: Myocd_1 (0.0511), Ci_1 (0.0504), Ci_5 (0.0478), Ci_6 (0.0474), Myocd_5 (0.0474),
Myocd_6 (0.0473) — all pre-cardiac mesoderm by the inferred map. Least accessible: Myocd_15-1 (0.0202),
Combin_30 (0.0223), Ci_26 (0.0245), Myocd_26, Myocd_20, Ci_28, Ci_20. The vCM clusters Ci_7 (0.0351)
and Ci_24 (0.0410) are mid-to-low.

Read this cautiously. The spread is small (0.020-0.051 against 0.248 at shared peaks), and the ranking
could reflect how distinctive a cluster is as much as how abundant its cells are in our organoids. If
it is real, it suggests the Fiber-seq cardioids are mesoderm/progenitor-weighted rather than terminal
CM, which would bear on the harvest-day question.

Nearly every cluster shows proband below father by about 0.004 (z around -5). That is a residual global
offset, not per-cluster biology; the flank correction does not fully remove the labelling difference at
weakly accessible sites. The exceptions are the pacemaker-CM clusters Ci_10, Ci_29, Myocd_10, Myocd_29
and Ci_28/Myocd_28, which sit at or just above zero. A hint only, and it needs the offset handled
properly before it means anything.

## Commands

Environment, from an interactive allocation on a compute node (job 56072917, sh04-03n07):

```bash
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH \
       PIXI_CACHE_DIR=$SCRATCH/pixi-cache CONDA_OVERRIDE_CUDA=12.0 \
       NUMBA_CACHE_DIR=$L_SCRATCH_JOB/numba_cache
PIXI="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
export PYTHONPATH=$HOME/repos/SMFNet_condition/src   # figwig_data.MoleculeLanes
cd $SCRATCH/smfnet_condition/cardioid
FASTA=/scratch/groups/btrippe/ndiamant/reference/hg38.fa
```

Never use a new worktree's own pixi manifest: `$HOME` is near quota.

```bash
# consensus membership matrix (654,330 x 59) -> consensus.npz
$PIXI python -I peak_matrix.py --peaks $SCRATCH/cardioid_peaks/peaks --out consensus.npz

# inferred cluster cell states
$PIXI python -I cluster_states.py --refgene $SCRATCH/smfnet_condition/composition/refGene.txt.gz

# per-CRE contrast over cluster-specific (n<=5) and shared (n>=55) elements, 7 non-test chromosomes
$PIXI python cre_contrast.py --cres probe_regions.bed \
    --figwig-dirs $SCRATCH/fiberseq/002_3/figwig $SCRATCH/fiberseq/002_1/figwig \
    --fasta $FASTA --chroms chr2 chr5 chr7 chr11 chr19 chr20 chr22 \
    --core 150 --min-molecules 10 --workers 7 --out cluster_probe.tsv
$PIXI python -I aggregate_probe.py cluster_probe.tsv per_cluster_accessibility.tsv

# molecule-level tier ladder over all consensus elements on one chromosome
$PIXI python molecule_tiers.py --regions all_consensus_probe.bed \
    --figwig-dir $SCRATCH/fiberseq/002_3/figwig --fasta $FASTA --chrom chr20 --max-per-tier 3000
```

`probe_regions.bed` and `all_consensus_probe.bed` are written from `consensus.npz` with a few lines of
numpy (BED5: chrom, centre-500, centre+500, the `+`-joined set names or `SHARED`, `n_sets`).
Outputs live in `$SCRATCH/smfnet_condition/cardioid/`, which is purged after 90 days.

Note on `cre_contrast.py`: copied here unchanged from the 2026-12-16 note's scripts folder, where it is
documented.

# Related Notes

- [Downloaded cardioid BPNet peak sets from mitra](cardioid-bpnet-peaks-download.md): where these
  files came from, how they were verified, and the corrupt `Ci_2` record that `peak_matrix.py` skips.
- [Health-status conditional SMFNet on iPSC Fiber-seq](../../smfnet/2026-12-16/health-status-conditional-fiberseq-setup.md):
  the project these candidate regions are for; also the source of `cre_contrast.py`, the labelling-gap
  measurement and the no-region-filter figwig conversion.

# Open Questions

- Are `Ci` and `Myocd` really CRISPRi control and MYOCD KD, and what do the cluster numbers index?
  Worth asking Ryan Zhao, along with the authors' cluster labels, which would replace the inferred map.
- Which differentiation day were the 002_1/002_3 Fiber-seq cardioids harvested? The cluster ranking
  weakly suggests a progenitor-weighted sample.
- Does the residual proband-below-father offset at weak peaks go away with a better labelling
  correction (per-molecule efficiency matching rather than flank subtraction)?
- Run `select_regions.py` on the merged BED with pooled depth across both samples to get the actual
  `kept_windows.bed`; `figwig_windows.py` still needs a pooled-depth option.

# Sources

- Metzl-Raz E, Zhao R, Deshpande S, et al. "Deep learning the dynamic regulatory sequence code of
  cardiac organoid differentiation." bioRxiv 2025.10.15.680997;
  full text via Europe PMC, PMC12632746. MYOCD CRISPRi knockdown is Fig. 5.
- Peak sets: <https://mitra.stanford.edu/kundaje/ryanzhao/cardioid/peaks/> (downloaded 2026-12-18).
- ENCODE cCRE V4, RUES2-derived cardiomyocytes: ENCFF465WPJ (annotation ENCSR890QVX, DNase ENCSR842KCP).
- Scripts: [scripts/](cardioid-peak-sets-structure-and-fiberseq-match/scripts/).
