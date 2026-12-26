---
title: Public no-DAR Fiber-seq BAM/CRAM inventory across Vollger et al. (Stergachis Lab) and HPRC2 S3 buckets
date: 2026-12-25
project: smfnet
agent: Antigravity (Gemini)
status: draft
sources:
  - SMFNet_public repo, data_preparation/fiberseq/ (README.md, fiberbam_to_calls.py, calls_to_h5.py)
  - Vollger et al., "Somatic epimutations cap genetic determinism in the human diploid chromatin epigenome" (Cell 2026 / bioRxiv 10.1101/2024.06.14.599122)
  - Lucas, Hebbar, Liao et al. (HPRC), "HPRC2: A human pangenome reference with near-complete coverage of common genetic variation" (bioRxiv 10.64898/2026.07.21.739710v1)
  - Minkina, Vollger, Stergachis et al., "Genetic drivers of chromatin variation across the human pangenome" (bioRxiv)
  - Live S3 audit on Sherlock (aws-cli/2.27.49, samtools): s3://stergachis-manuscript-data/, s3://stergachis/public/ (https://s3.kopah.uw.edu), s3://human-pangenomics/submissions/
tags: [smfnet, fiberseq, m6a, hprc2, data-inventory, s3, pacbio, ont, disk-budget]
---

# Summary

We audited the two public Fiber-seq sources relevant to SMFNet—the Stergachis Lab / Vollger et al. releases (where our GM12878 BAM comes from) and the HPRC2 preprint (`10.64898/2026.07.21.739710v1`) plus its live S3 mirrors—directly on S3 (`--no-sign-request`, no data access request / DAR) using `aws-cli/2.27.49` and `samtools` on Sherlock.

There are **90 new open-access PacBio HiFi Fiber-seq datasets** (**91 including GM12878**) available without a DAR across both ecosystems, falling into three tiers of immediate readiness:

1. **Ready-to-use aligned hg38 PacBio HiFi BAMs/CRAMs (m6A `MM`/`ML` already called):** **27 new datasets** (**26 with median depth >= 20x**, excluding 14x CHM1) totaling **1.81 TB** (1.77 TB without CHM1; 1.54 TB using Kopah's filtered CRAMs for HG002/K562/CHM13). This includes **COLO829BL** (319x), **COLO829T** melanoma, **HG002** (118x), **K562** (27x), **CHM13** (22x), **GM20129**, **HG02630**, and **20 HPRC2 LCLs** (~35x median, 27.7–33.4 GB each as `embed_ref=1` hg38 CRAMs).
2. **Unaligned open-access PacBio HiFi with m6A already called (`jasmine_26.1.3`, kinetics stripped):** **30 additional HPRC datasets** (**3.11 TB** download; ~0.9 TB once aligned to hg38 and compressed to CRAM), comprising **5 lines from the WUSTL PacBio submission** (`HG06799–HG06802, HG06805`, of which at least `HG06800–HG06802` are **hiPSCs**) and **25 Year 7 LCLs** (`HG08444–HG08602`).
3. **Unaligned raw-kinetics PacBio HiFi BAMs (require `ft predict-m6a` + alignment):** **33 additional HPRC datasets** (**14.47 TB** transient download across 30 TopUp LCLs, 2 Year 5 LCLs, and 1 UW prep-pilot LCL).

Separately, HPRC hosts **open-access ONT Simplex Fiber-seq** (**23 aligned HPRC2 CRAMs** at 2.54 TB, of which 18 are not in R2 PacBio, plus **31 additional unaligned Year 1 ONT LCLs** and **3 ONT hiPSCs**). We classify ONT Simplex as **Tier 2**: single-strand reads carry m6A on only one strand per molecule (~half the A/T site density per read), and HPRC2 explicitly notes reduced TF footprinting resolution relative to PacBio.

# Key Points

- **SMFNet compatibility criteria** (from `SMFNet_public/data_preparation/fiberseq/`):
  - **Tier 1 (PacBio HiFi):** Circular consensus reads both strands (`A+a` and `T-a`), calling every reference A and T (~58% of bases) per molecule with high footprinting resolution; drop-in compatible with `fiberbam_to_calls.py`.
  - **Tier 2 (ONT Simplex):** Single-strand reads call `A+a` on the read strand only (mirroring the single-strand ONT behavior documented in the [Drosophila SMF/Pol-II note](../2026-12-23/drosophila-pol2-smf-joint-modeling-data-assessment.md)), cutting per-molecule A/T coverage in half with lower TF footprinting resolution; the companion HPRC chromatin study (Minkina et al.) omitted ONT replicates from downstream population analyses.
  - **Depth vs. `--min-molecules 32`:** GM12878 (134–136x) keeps 99.9% of active cCRE windows at `calls_to_h5.py`'s default `--min-molecules 32` full-span filter. At HPRC2's ~35x median depth (or K562's 27x / CHM13's 22x), roughly half or more of single-sample 2,114 bp windows will fall below 32 full-span molecules unless `--min-molecules` is lowered or LCL donors are pooled/jointly trained.
- **Cell-type diversity vs. donor diversity:**
  - **HPRC2 R2** is **100% LCLs** (same cell type as GM12878, spanning diverse donors/haplotypes). The only non-LCL samples found in open HPRC submissions are **hiPSCs** (`HG06800–HG06802`, and potentially `HG06799`/`HG06805`).
  - **Cell-type diversity without a DAR** currently comes from **COLO829T** (melanoma), **K562** (erythroleukemia), **CHM13** (haploid mole), **HG06800–HG06802** (hiPSCs, align-only), and **HG02630** (note: verify whether the 2023 `HG02630_WGS.haplotagged.bam` is LCL or neurosphere).
  - **COLO829BL caveat:** Although `COLO829BL` is the deepest public dataset (319x across two replicates, 518 GB), our earlier [GM12878 data-prep note](../2026-10-05/fiberseq-gm12878-data-preparation.md) recorded that COLO829BL has roughly half the m6A rate of GM12878 (consistent with Vollger et al.'s reported 3.81% / 4.49% baseline methylation rates across replicates).
- **Many Stergachis S3 folders have tracks only, not BAMs:**
  - `s3://stergachis-manuscript-data/2024/Vollger_et_al/FIRE/` has 31 sample directories, but **only 4 `.fire.bam` files** (`GM12878`, `COLO829BL` rep 1 & 2, `COLO829T`). The other 27 directories (including `K562-PS00075`, `HG002`, `ST001-liver`, `ST001-lung`, `UDN*`, `PS00*`) hold peaks/bigWigs/decorators only.
  - `s3://stergachis/public/AlphaGenome-datasets/Fiber-seq/` (Kopah) lists 17 cell-line datasets (HepG2, Panc1, Caco-2, THP-1, Hap1, Jurkat, HEK293T, K562, H1, H9, GM12878), but hosts **only pileup BEDs and bigWigs**—zero BAMs/CRAMs.
  - Vollger et al.'s primary/clinical cohorts (**13 patient fibroblast lines**, **9 healthy donors of CD4+/CD8+ T cells**, and **primary thyroid tissue**) are **controlled access** (UDN / GREGoR / human-subject DAR required) and have no public BAMs in these buckets.

# Details

## 1. Ready-to-Use Aligned PacBio HiFi (hg38, m6A `MM`/`ML` Called, No DAR)

All files below were verified via `aws s3 ls --no-sign-request`. Header and read-tag inspection with `samtools view` confirmed `MM`/`ML` tags on Kopah `broadly-consented` CRAMs (`K562-fire-v0.1-filtered.cram` and `K562-PS00075.cram`) and `HPRCv2/FIRE-bams/*.shared.ref.cram` (`hg38.analysisSet.fa`, `embed_ref=1`, `MM:Z:A+a...`, `ML:B:C,...`, `HP:i:`).

| Sample / Cohort | Count | Cell Type | Median Cov | Format & S3 Size | S3 Location (`--no-sign-request`) |
| :--- | :---: | :--- | :---: | :--- | :--- |
| **GM12878** *(baseline)* | 1 | LCL | **134x** | **326.25 GB** `.fire.bam` *(also 208.29 GB HPRCv2 CRAM; 212.44 GB / 55.62 GB Kopah input/filtered CRAM)* | `s3://stergachis-manuscript-data/2024/Vollger_et_al/FIRE/GM12878/fire/GM12878.fire.bam` |
| **COLO829BL** (2 reps) | 1 | B-lymphoblastoid | **~319x** | **518.11 GB** (`240.60 GB` + `277.51 GB` `.fire.bam`) | `s3://stergachis-manuscript-data/2024/Vollger_et_al/FIRE/PS00338_COLO829BL_1/fire/` & `PS00356_COLO829BL_2/fire/` |
| **COLO829T** | 1 | Melanoma | Deep *(unverified exact)* | **235.48 GB** `.fire.bam` | `s3://stergachis-manuscript-data/2024/Vollger_et_al/FIRE/COLO_T_2_PS00_418_451_488/fire/` |
| **HG002** (GM24385) | 1 | LCL (GIAB) | **118x** | **165.12 GB** input CRAM *(41.52 GB filtered CRAM; also 163.20 GB `HG002.shared.ref.cram` + 24.50 GB `HG002_PS01015` in HPRCv2)* | `s3://stergachis/public/FIRE/broadly-consented/` *(Kopah)* |
| **K562** (`PS00075`) | 1 | Erythroleukemia | **27x** | **81.01 GB** input CRAM *(24.02 GB filtered CRAM)* | `s3://stergachis/public/FIRE/broadly-consented/` *(Kopah)* |
| **CHM13** | 1 | Haploid mole | **22x** | **64.17 GB** hg38 CRAM *(8.73 GB filtered CRAM; also 57.83 GB T2Tv2.0 CRAM)* | `s3://stergachis/public/FIRE/broadly-consented/` *(Kopah)* |
| **CHM1** *(low depth)* | 1 | Haploid mole | **14x** | **34.82 GB** hg38 CRAM *(6.76 GB filtered CRAM)* | `s3://stergachis/public/FIRE/broadly-consented/` *(Kopah)* |
| **GM20129** | 1 | LCL | ~30x *(inferred)* | **46.30 GB** `.haplotagged.bam` | `s3://stergachis-manuscript-data/2023/Vollger_et_al_long-read_multi-ome/` |
| **HG02630** | 1 | LCL / neurosphere *(verify)* | ~30x *(inferred)* | **41.70 GB** `.haplotagged.bam` | `s3://stergachis-manuscript-data/2023/Vollger_et_al_long-read_multi-ome/` |
| **HPRC2 PacBio LCLs** | **20** | LCLs (diverse) | **~35x** *(median 108.1 Gb, N50 23.2 kb)* | **619.0 GB** total (`27.7–33.4 GB` each, `.shared.ref.cram`; `.dsa.cram` is `560.4 GB`) | `s3://stergachis/public/HPRCv2/FIRE-bams/` *(Kopah; mirrored byte-for-byte in `s3://human-pangenomics/submissions/CAF2E30D-FC17-45EC-945F-B6B683D354EC--R2_FIBERSEQ_CRAMS/`)* |
| **Total new (excl. GM12878)** | **27** *(26 >= 20x)* | **6+ cell types/lines** | — | **1.81 TB** *(1.77 TB excl. CHM1; 1.54 TB w/ filtered CRAMs)* | |

The 20 HPRC2 PacBio LCLs are: `HG01123`, `HG01258`, `HG01358`, `HG01361`, `HG01891`, `HG02071`, `HG02074`, `HG02132`, `HG02135`, `HG02257`, `HG02486`, `HG02559`, `HG02572`, `HG02717`, `HG02886`, `HG03516`, `HG03804`, `HG03942`, `HG04160`, `HG04187`. (Five of these—`HG01358`, `HG01891`, `HG02257`, `HG02486`, `HG02559`—also have ONT Simplex CRAMs in HPRC2.)

*Note on `2023/Vollger_et_al_long-read_multi-ome/`*: This folder also holds ~30x `GM12878_WGS.haplotagged.bam` (67.55 GB) and `HG002_WGS.haplotagged.bam` (48.73 GB), which are subsets of the deeper GM12878/HG002 datasets above, so they are not counted separately. `2025/Min-Hwan_Sohn_et_al/` holds two small (~9 GB) DiMeLo BAMs (`colo829_dimelo.bam`, `colo829bl_dimelo.bam`), not Fiber-seq.

## 2. Unaligned Open-Access PacBio HiFi in `s3://human-pangenomics/submissions/` (No DAR)

Deduplicating against the 20 HPRC2 PacBio CRAMs above yields **63 additional unique HPRC PacBio Fiber-seq samples** (**83 unique HPRC PacBio samples total**, excluding GM12878 and HG002). Fail-read and unassigned BAMs were excluded from all size sums.

| Submission Prefix (`s3://human-pangenomics/submissions/...`) | New Samples | Cell Type | Processing Needed | Pass BAM Size | Sample IDs |
| :--- | :---: | :--- | :--- | :---: | :--- |
| `4f00ec2d-4533-40e3-b0ca-624ab5a559d9--WUSTL_HPRC_PacBio_FiberSeq/*/PacBio_HiFi/jasmine_26.1.3/` | **5** *(+20 already in R2)* | **hiPSCs** *(at least `HG06800–6802` confirmed hiPSC via UCSC ONT mirror; verify `HG06799`, `HG06805`)* | **Align only** (verified `jasmine 26.1.3` `MM:Z:A+a.` called, kinetics stripped `-x fi,fp,fn,ri,rp,rn`) | **0.70 TB** *(median 139.9 GB/sample)* | `HG06799`, `HG06800`, `HG06801`, `HG06802`, `HG06805` |
| `a6dbdf5c-14f6-4df9-a9fe-b78181b7f6f2--WUSTL_HPRC_HiFi_Year7_LCL_FiberSeq/*/PacBio_HiFi/jasmine_26.1.3/` | **25** | LCLs | **Align only** (verified `jasmine 26.1.3` `MM:Z:A+a.` called, kinetics stripped) | **2.41 TB** *(median 96.6 GB/sample)* | `HG08444`–`HG08602` (25 lines) |
| `0c651245-694f-46eb-ac13-c9d62238b243--WUSTL_HPRC_Fiberseq_TopUp_30_Samples_Seq_By_PacBio/` | **30** | LCLs | **`ft predict-m6a` + align** (raw kinetics BAMs) | **12.56 TB** *(median 373.0 GB/sample)* | `HG00423`–`NA21106` (30 lines) |
| `609e4464-8af6-4a46-8259-f12a92ce8eb2--WUSTL_HPRC_Y5_Fiber-Seq/` | **2** | LCLs | **`ft predict-m6a` + align** (raw kinetics BAMs) | **1.37 TB** *(~685 GB/sample)* | `HG02624`, `HG03672` |
| `5b8d2cf3-8091-4b7b-819e-b49fa14133fd--UW_HPRC_Fiber-Seq/` | **1** | LCL (prep-condition pilot: fresh, frozen, DMSO, plus no-FS control) | **`ft predict-m6a` + align** (raw kinetics BAMs; exclude `noFS` barcode) | **0.54 TB** | `NA19390` |
| **Subtotal (unaligned PacBio)** | **63** | **LCLs + hiPSCs** | 30 align-only / 33 raw kinetics | **3.11 TB** (align-only) + **14.47 TB** (raw kinetics) | |

## 3. Open-Access ONT Simplex Fiber-seq (Tier 2 — Single-Strand m6A, No DAR)

| Source / Submission | Samples | Cell Type | Status | Size |
| :--- | :---: | :--- | :--- | :---: |
| Kopah `s3://stergachis/public/HPRCv2/FIRE-bams/*_ONT.shared.ref.cram` | **23** *(18 ONT-only + 5 overlapping R2 PacBio)* | LCLs | Aligned hg38 CRAM, Dorado v1.1.1 `sup@v5.2.0` (`MM`/`ML` called; median 106.9 Gb, N50 64.0 kb) | **2.54 TB** (`85.5–127.1 GB` each; **1.97 TB** for the 18 ONT-only; `.dsa.cram` is `1.84 TB`) |
| `s3://human-pangenomics/submissions/5D3EAF77-65E9-4D81-9B03-F4C562E2839C--UCSC_HPRC_ONT_hiPSCs_FIBERSEQ/` | **3** *(overlap w/ PacBio `HG06800–6802`)* | hiPSCs | Unaligned Dorado `1.0.0` `supv5.2.0_6mA` BAMs (pod5 tarballs also present, excluded here) | **0.27 TB** *(median 93.7 GB/sample)* |
| `s3://human-pangenomics/submissions/5ECA1D3E-1C37-44B7-BA20-576417F786F0--UCSC_HPRC_ONT_YEAR1_FIBERSEQ/` | **54** *(31 beyond R2 CRAMs)* | LCLs | Unaligned Dorado `1.1.1` / `1.3.x` / `1.4.0` `sup5.2.0_5mCG_5hmCG_6mA` BAMs | **~7.02 TB** deduplicated latest Dorado (~3.9 TB for the 31 new; 12.59 TB raw incl. older Dorado versions) |

## 4. Controlled-Access / Paper-Reported Datasets Not Open as BAMs on S3

For completeness, Vollger et al. (`10.1101/2024.06.14.599122`) also reports PacBio HiFi Fiber-seq for:
- **Open-access cell lines not present as BAMs on the audited S3 buckets:** `A549`, `Jurkat`, `THP-1` (plus `HepG2`, `Panc1`, `Caco-2`, `Hap1`, `HEK293T`, `H1`, `H9` as pileups only in Kopah `AlphaGenome-datasets/Fiber-seq/`). Note that raw SRA reads may exist for some (e.g., K562 `SRX20077598–SRX20077600`, GM12878 `PRJNA1233341`), and our earlier [GM12878 data-prep note](../2026-10-05/fiberseq-gm12878-data-preparation.md) already flagged Jurkat for half depth and read-strand calling asymmetry.
- **Controlled-access primary/clinical cohorts (require DAR via UDN / GREGoR / dbGaP / SMaHT):** **13 patient-derived fibroblast lines** (with parental WGS), **activated sorted CD4+/CD8+ T cells from 9 healthy donors** (~30x reported for CD8+), and **primary thyroid tissue** (multi-donor; exact N and depths in Vollger et al. Table S4).

## 5. Practical Disk & Processing Rollup for SMFNet

- **Best immediate multi-cell-type starter pack (no alignment/calling):** `COLO829BL` (319x) + `COLO829T` + `HG002` (118x) + `K562` (27x) + `CHM13` (22x) = **5 datasets, ~1.06 TB** (~828 GB using Kopah's filtered CRAMs for HG002/K562/CHM13).
- **Full ready-to-use PacBio HiFi bundle (no alignment/calling, >= 20x):** above + `GM20129` + `HG02630` + **20 HPRC2 LCLs** = **26 new datasets, ~1.77 TB** (~1.54 TB with filtered CRAMs).
- **Next easiest expansion (m6A already called by `jasmine_26.1.3`, align-only):** **+30 PacBio samples** (**5 hiPSC-batch lines** + **25 Year 7 LCLs**) = **3.11 TB** download (~0.9 TB as aligned hg38 CRAMs).
- **Maximum no-DAR PacBio HiFi scale:** **90 new datasets** (**91 incl. GM12878**) if streaming/calling the 33 raw-kinetics HPRC submissions (**14.47 TB** transient download).

## 6. Command Provenance

All live checks ran on Sherlock on `2026-12-25` using `module load system aws-cli/2.27.49` and `module load biology samtools`:

```bash
module load system aws-cli/2.27.49
module load biology samtools

# 1. Stergachis AWS S3 (Vollger et al. 2024 FIRE + 2023 multi-ome)
aws s3 ls --no-sign-request --recursive s3://stergachis-manuscript-data/2024/Vollger_et_al/FIRE/
aws s3 ls --no-sign-request --recursive s3://stergachis-manuscript-data/2023/

# 2. Stergachis UW Kopah Ceph S3 (HPRCv2 FIRE CRAMs, broadly-consented CRAMs, AlphaGenome pileups)
aws s3 ls --no-sign-request --endpoint-url https://s3.kopah.uw.edu s3://stergachis/public/HPRCv2/FIRE-bams/
aws s3 ls --no-sign-request --endpoint-url https://s3.kopah.uw.edu --recursive s3://stergachis/public/FIRE/broadly-consented/
aws s3 ls --no-sign-request --endpoint-url https://s3.kopah.uw.edu --recursive s3://stergachis/public/AlphaGenome-datasets/Fiber-seq/
for s in CHM1 CHM13 CHM13_DSA GM12878 HG002 K562; do
  echo -n "$s: "
  aws s3 cp --no-sign-request --endpoint-url https://s3.kopah.uw.edu \
    s3://stergachis/public/FIRE/broadly-consented/$s/additional-outputs-v0.1/coverage/$s-v0.1-median-coverage.txt -
done

# 3. HPRC public S3 submissions (8 Fiber-seq submissions found)
aws s3 ls --no-sign-request s3://human-pangenomics/submissions/ | grep -i -E "fiber|m6a|hia5|fire"
# Recursive listings run on:
#   0c651245-694f-46eb-ac13-c9d62238b243--WUSTL_HPRC_Fiberseq_TopUp_30_Samples_Seq_By_PacBio/
#   4f00ec2d-4533-40e3-b0ca-624ab5a559d9--WUSTL_HPRC_PacBio_FiberSeq/
#   5b8d2cf3-8091-4b7b-819e-b49fa14133fd--UW_HPRC_Fiber-Seq/
#   609e4464-8af6-4a46-8259-f12a92ce8eb2--WUSTL_HPRC_Y5_Fiber-Seq/
#   CAF2E30D-FC17-45EC-945F-B6B683D354EC--R2_FIBERSEQ_CRAMS/
#   a6dbdf5c-14f6-4df9-a9fe-b78181b7f6f2--WUSTL_HPRC_HiFi_Year7_LCL_FiberSeq/
#   5D3EAF77-65E9-4D81-9B03-F4C562E2839C--UCSC_HPRC_ONT_hiPSCs_FIBERSEQ/
#   5ECA1D3E-1C37-44B7-BA20-576417F786F0--UCSC_HPRC_ONT_YEAR1_FIBERSEQ/

# 4. Header & MM/ML tag spot-checks (embed_ref=1 CRAMs + jasmine_26.1.3 BAM)
samtools view -H https://s3.kopah.uw.edu/stergachis/public/HPRCv2/FIRE-bams/HG01123_PS00971_PacBio.shared.ref.cram | grep "^@PG"
samtools view https://s3.kopah.uw.edu/stergachis/public/HPRCv2/FIRE-bams/HG01123_PS00971_PacBio.shared.ref.cram chr21:10000000-10050000 \
  | head -n 1 | tr "\t" "\n" | grep -E "^(MM|ML|HP):"
samtools view https://s3.kopah.uw.edu/stergachis/public/FIRE/broadly-consented/K562/K562-fire-v0.1-filtered.cram chr21:10000000-10050000 \
  | head -n 1 | tr "\t" "\n" | grep -E "^(MM|ML|HP):"
aws s3 cp --no-sign-request \
  s3://human-pangenomics/submissions/a6dbdf5c-14f6-4df9-a9fe-b78181b7f6f2--WUSTL_HPRC_HiFi_Year7_LCL_FiberSeq/HG08602/PacBio_HiFi/jasmine_26.1.3/m84081_260728_184628_s1.hifi_reads.bc2026.bam - \
  | samtools view - | head -n 1 | tr "\t" "\n" | grep -E "^(MM|ML):"
```

# Related Notes

- [GM12878 Fiber-seq data preparation](../2026-10-05/fiberseq-gm12878-data-preparation.md): Establishes our `fiberseq_m6a` data pipeline (`data_preparation/fiberseq/`), the GM12878 baseline, and earlier QC observations (COLO829BL's lower m6A rate, Jurkat's strand asymmetry).
- [Per-molecule m6A rate in GM12878 Fiber-seq](../2026-11-12/fiberseq-per-read-m6a-rate.md): Documents per-molecule m6A distributions and the absence of a read-level methylation filter in our pipeline, relevant when mixing datasets with different labelling efficiencies (e.g., COLO829BL vs. GM12878 vs. HPRC2).
- [Drosophila SMF + RNA Pol-II joint modeling data assessment](../2026-12-23/drosophila-pol2-smf-joint-modeling-data-assessment.md): Documents the single-strand calling behavior of ONT simplex reads (`+` vs. `-` strand) and loader implications, directly relevant if HPRC2 ONT Simplex Fiber-seq is ever considered.

# Open Questions

- **Kopah `filtered.cram` vs. `fire-input-data/*.cram`:** `K562-fire-v0.1-filtered.cram` (24.0 GB) carries the same `MM`/`ML` tags as `K562-PS00075.cram` (81.0 GB) at 3–4x smaller size, but we did not yet check whether `filtered.cram` drops any reads (e.g., low-MAPQ, short, or non-FIRE-passing molecules) or only strips base quality scores/auxiliary tags. Verify molecule counts on chr21 before choosing `filtered.cram` over `fire-input-data/*.cram`.
- **`jasmine_26.1.3` vs. `fibertools-rs` m6A calibration:** The 30 align-only HPRC PacBio datasets (`WUSTL_HPRC_PacBio_FiberSeq` 5-sample batch and `WUSTL_HPRC_HiFi_Year7_LCL_FiberSeq`) have `MM:Z:A+a.` called by PacBio `jasmine 26.1.3` rather than `ft predict-m6a`. Confirm that `ML >= 230` produces comparable m6A precision/recall and per-read rates before mixing them with `fibertools`-called BAMs.
- **Cell type of `HG06799`, `HG06805`, and 2023 `HG02630`:** `HG06800`, `HG06801`, and `HG06802` are confirmed hiPSCs via `UCSC_HPRC_ONT_hiPSCs_FIBERSEQ`; verify whether `HG06799` and `HG06805` in the same WUSTL PacBio submission are also hiPSCs, and whether `2023/Vollger_et_al_long-read_multi-ome/HG02630_WGS.haplotagged.bam` is neurosphere or LCL.
- **Per-sample QC (coverage, m6A rate, strand symmetry):** Exact coverage of `COLO829T`, per-sample depth ranges across the 20 HPRC2 PacBio CRAMs and 63 unaligned HPRC PacBio submissions, and A-vs-T strand symmetry / m6A rate distributions have not yet been measured on chr21.
- **Converting directly to figwig / calls without storing raw BAMs:** Because HPRC2 `.shared.ref.cram` files have `embed_ref=1` and `samtools` supports streaming HTTPS/S3 URLs, we could potentially convert samples one at a time directly to calls/figwig and delete intermediate BAMs/CRAMs to stay well below the raw 1.8–4.9 TB totals.

# Sources

- Local pipeline: `SMFNet_public/data_preparation/fiberseq/README.md`, `fiberbam_to_calls.py`, `calls_to_h5.py`
- Vollger et al. (*Cell* 2026 / bioRxiv `10.1101/2024.06.14.599122`): <https://doi.org/10.1101/2024.06.14.599122>
- Stergachis Lab Fiber-seq publication data portal: <https://stergachislab.github.io/Fiber-seq-publication-data/>
- Zenodo processed FIRE data (`10.5281/zenodo.14511246`): <https://doi.org/10.5281/zenodo.14511246>
- HPRC2 preprint (`10.64898/2026.07.21.739710v1`): <https://www.biorxiv.org/content/10.64898/2026.07.21.739710v1.full>
- Stergachis AWS S3 bucket: `s3://stergachis-manuscript-data/2024/Vollger_et_al/FIRE/` and `s3://stergachis-manuscript-data/2023/Vollger_et_al_long-read_multi-ome/`
- Stergachis UW Kopah S3 endpoint (`https://s3.kopah.uw.edu`): `s3://stergachis/public/FIRE/broadly-consented/`, `s3://stergachis/public/HPRCv2/FIRE-bams/`, `s3://stergachis/public/AlphaGenome-datasets/Fiber-seq/`
- HPRC AWS S3 bucket: `s3://human-pangenomics/submissions/` (8 Fiber-seq submissions listed above)
