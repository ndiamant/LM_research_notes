# Scripts for the 2026-12-23 Drosophila Pol II / SMF data assessment

Run on EMBL Seneca login node. Every path below is absolute and on `/g/krebs`.
All of these read only the small derived files (`*_freqs_std_collapsed_*.bed.gz`,
`*_read_stats_*.bed.gz`, `dm6_HMM_regions.tsv`) — never the 29-98 GB per-read
mBEDs. `$S` is a scratch directory for intermediates.

`tabix` comes from the project pixi env:

```bash
export PATH=/home/diamant/repos/SMFNet-dev/.pixi/envs/default/bin:$PATH
cd /home/diamant/repos/SMFNet-dev   # for `pixi run`
```

Python is run through pixi; `CONDA_OVERRIDE_CUDA=12` is required on the login
node, which has no GPU driver:

```bash
CONDA_OVERRIDE_CUDA=12 pixi run --frozen python -I <script>.py
```

## 1. Bin the bulk frequency tracks at 1024 bp

```bash
zcat <freqs.bed.gz> | awk -F'\t' -v B=1024 \
  '{b=int($2/B); k=$1"\t"b; n[k]++; c[k]+=$4; m[k]+=$5}
   END{for(k in n) print k"\t"n[k]"\t"c[k]"\t"m[k]}' > $S/<mod>_bins.tsv
```

Produces `smf_bins.tsv`, `pol2_bins.tsv`, `s2_smf_bins.tsv`, `s2_pol2_bins.tsv`.
~24 s for the 143 MB SMF track, a few minutes for the 656 MB Pol II track.

## 2. Per-read statistics

One `awk` pass over `*_read_stats_*.bed.gz` accumulating per-chromosome read
counts, lengths, call counts and methylation rates, plus length and
methylation-rate histograms. ~1.5-3 min per file.

## 3. Joint bin analysis and chromosome split

- `analyze.py` — embryo: joins the two binned tracks, computes depth, Pol II
  enrichment over background, CAGE-TSS overlap, per-chromosome summaries and the
  usable-bin counts. Writes `bins.npz`.
- `s2_join.py` — the same join for S2. **Use this rather than shell `join`**: a
  `join` on these keys silently drops bins because the sort order is
  lexicographic (`chr2L_1000` vs `chr2L_1001`), which produced wrong usable-bin
  counts on the first attempt.
- `topbins.py` — ranks bins by Pol II enrichment and tests TSS overlap of the top
  N; this is what showed the strongest bins are artifacts.

## 4. TSS metaprofiles

Extract the frequency track around the 1,107 top-5% Pol II CAGE TSSs, then build
a 100 bp-binned profile over +/-2 kb:

```bash
BED=/g/krebs/boulanger/DB/Annotation_genome/Dmelanogaster/dm6/TSSs_CAGE_dm6_unique_top5polII_-500-500bp.bed
awk -F'\t' '{c=int(($2+$3)/2); s=c-2000; if(s<1)s=1; print $1":"s"-"(c+2000)"\t"$1"\t"c}' $BED > $S/top5_regions.txt
cut -f1 $S/top5_regions.txt | tr '\n' ' ' | xargs tabix <freqs.bed.gz> > $S/<MOD>_top5_raw.bed
```

then `meta.py` (prints the profile and peak/flank ratio).

## 5. Per-TSS core-vs-flank enrichment

A single `awk` pass over the Pol II frequency track that pre-loads all 22,138
CAGE TSS centres into a 100 bp bin -> TSS map, accumulates coverage and
methylation in the core (+/-250 bp) and flank (1-2 kb) zones per TSS, and emits
`chrom, centre, core_rate, flank_rate, enrichment, z`. Requires >= 1,000 coverage
in both zones. See the `tss_pol2.tsv` / `s2_tss_pol2.tsv` block in the note.

## 6. HMM marked-tract statistics and the TSS test

```bash
T=.../add_sequencing/merged/dimelo/HMM_analysis/dm6_HMM_regions.tsv
awk -F'\t' 'NR>1{...}' "$T"     # segment counts, widths, marked read fraction
```

then the same TSS-bin lookup applied to marked segment midpoints, stratified by
width class. The H3K4me3 positive control runs the identical code against
`20260326_WT_embryo_2_4hr_chrSMF_H3K4me3_R1/dimelo/HMM_analysis/dm6_HMM_regions.tsv`.

## 7. Figure

`figure.py` builds `pol2_signal.png` (three panels: Pol II metaprofile, SMF
metaprofile, per-TSS enrichment ECDF) from the `*_top5_raw.bed` extracts and the
two `*tss_pol2.tsv` files. Colours are slots 1-2 of the validated default
categorical palette; 150 dpi, ~148 KB.

## Scratch directory

The Python scripts read their intermediates from `$SMFNET_SCRATCH` (default: the
current directory). Set it to wherever step 1-2 wrote the `*_bins.tsv`,
`*_top5_raw.bed` and `*tss_pol2.tsv` files:

```bash
export SMFNET_SCRATCH=/scratch/diamant/pol2_assessment
```

The original run used a session scratch directory that no longer exists, so the
intermediates must be regenerated from steps 1-2 and 4-5 before the analysis
scripts will run.

## 8. Read-length quantiles and depth by window width

`read_length_quantiles.sh <LABEL> <read_stats.bed.gz>` builds a 1 bp-resolution
length histogram over the six usable chromosomes and reports exact quantiles plus,
for each candidate training width, the number of reads at least that long and the
depth they contribute. ~2-3 min per file; run the four in parallel.

Watch the genome constant: the six usable chromosomes sum to **133,880,608 bp**
(chr2L 23,513,712 + chr2R 25,286,936 + chr3L 28,110,227 + chr3R 32,079,331 +
chr4 1,348,131 + chrX 23,542,271). A first run of this used 134,880,608 and
understated every depth by 0.75%.

## 9. Source record counts per chromosome (`count_records.sbatch`)

The retention figures in the note's §9.5 need a denominator the converter cannot
supply: molecules rejected by depth thinning are discarded before they reach any
counter, so `n_molecules + n_dropped` from a `.meta.json` undercounts the source.
Counting mBED records directly is a full decompression pass (12 GB for embryo R2,
29 GB for R1), so run it as one array task per chromosome:

```bash
MBED=/g/krebs/cdoyle/DrosEmbryo_SMF_analysis/SMF_ONT/20260714_WT_embryo_2_3hr_chrSMF_RNAPII_2SP_R1/add_sequencing/merged/DE_SMF/mBED/mBED_methcalls/DE_SMF_WTemb_2_3hr_R1_merged_methcalls_llr_2.0_mot_CG-GC_methFiltered_min_0.05_max_0.95.bed.gz
mkdir -p /scratch/diamant/chromsmf/counts
sbatch --export=ALL,MBED="$MBED" -p htc-el10 -A krebs --array=0-5 --mem=4G \
       -o /scratch/diamant/chromsmf/counts/R1_%a.log count_records.sbatch
```

`-o` must name a **shared** path. `/tmp` is node-local on Seneca, so an array
pointed at a `/tmp/...` directory reports `COMPLETED` and leaves no output at all.

Each task is one `tabix "$MBED" "$CHROM" | wc -l`, 4 GB and under two minutes.
Done serially on the login node instead, embryo R2's six chromosomes took about
eight minutes; R1 is 2.4x the file.
