---
title: "Revised cardioid candidate regions (control-only non-overlapping 500 bp consensus, n_sets >= 10 active / >= 2 exclude, 379,291 pooled-depth windows), audit of the 2026-12-18 merge and scattered flank null, pooled-depth figwig_windows.py (742abfe), and launch of 100-epoch from-scratch health-status conditional SMFNet on H100"
date: 2026-12-19
project: smfnet
agent: Antigravity
status: draft
sources:
  - Prior note: projects/cardioid/2026-12-18/cardioid-peak-sets-structure-and-fiberseq-match.md
  - Prior note: projects/smfnet/2026-12-16/health-status-conditional-fiberseq-setup.md
  - Josh Rico note on Fiber-seq harvest stage (day 3.5 cardioid differentiation, different iPSC line from days 0-10 atlas)
  - SMFNet-dev branch nd_condition commit 742abfe (detached training worktree $SCRATCH/src/SMFNet_condition_train1)
  - ENCODE cCRE V4 registry $SCRATCH/smfnet_condition/encode/ENCFF465WPJ.bed.gz
  - Scripts copied to cardioid-ci-regions-and-scratch-training/scripts/ from $SCRATCH/smfnet_condition/
tags: [smfnet, fiberseq, cardioid, conditioning, candidate-regions, consensus-peaks, figwig, training, h100]
---

# Summary

Reviewed the [2026-12-18 cardioid peak-set merge recommendation](../../cardioid/2026-12-18/cardioid-peak-sets-structure-and-fiberseq-match.md) (merging all 59 sets at `n_sets >= 2`, 434,804 elements) alongside new sample metadata from Josh Rico confirming that the `002_1`/`002_3` Fiber-seq organoids were harvested at **day 3.5** of the same cardiac organoid differentiation protocol (expecting mostly mesoderm and pre-cardiac mesoderm, some endoderm and ectoderm, and possibly persistent pluripotent/epiblast-like cells, rather than day 5–10 terminal lineages).

Auditing the previous note's scripts turned up four concrete issues with the 59-set `n_sets >= 2` merge:

1. **Invalid scattered flank null in `molecule_tiers.py`:** the 15–25× enrichment claim for low-tier peaks (`0.69%` vs `0.03%` >50%-open molecules) compared a **contiguous** 301 bp core against ~170 **scattered** A/T sites drawn uniformly across 4 kb of flanks, which destroys nucleosome/MSP spatial autocorrelation. Replacing it with a contiguous ±150 bp flank window (+2 kb) raises the flank >50% rate ~15× to `0.41%–0.91%`.
2. **Asymmetric `Ci_*` + `Myocd_*` pooling at `n_sets >= 2`:** 26 of 28 control clusters have a matched MYOCD-KD counterpart, so single-state wrong-day peaks get `n_sets = 2` and pass, ectopic KD-only peaks (`Myocd_15-0` + `Myocd_15-1`) pass, while unperturbed vCM clusters missing KD counterparts (`Ci_7`, `Ci_24`) are penalized.
3. **Single-linkage chaining and reassignment bug in `peak_matrix.py`:** 250 bp single-linkage chained summits up to 2,915 bp on `chr20` alone (853 clusters > 500 bp), and `mask[np.searchsorted(edges, s[chrom]), i] = True` reassigned edge summits to the nearest consensus median rather than their original group.
4. **Over-broad active set for `select_regions.py`:** 434k 1 kb peaks (more than half carrying <1 open molecule per region) would mark most thinned ENCODE cCREs active, starving 1:1 GC-matched background and diluting active enrichment.

To fix this simply and without hand-guessing unlabelled cluster IDs, we built a **control-only (`28 Ci_*`) greedy non-overlapping 500 bp summit consensus** (`500,951` elements), used `n_sets >= 10` (`132,775` elements; 9.2–25.0× over contiguous flanks) as `--active-peaks` and `n_sets >= 2` (`333,753` elements) as `--exclude-peaks` against ENCODE cCRE V4 (`ENCFF465WPJ.bed.gz`), added pooled and per-condition depth filtering to `figwig_windows.py` (`742abfe`), produced **379,291** GC-matched windows (`>= 32` pooled spanning molecules, `>= 10` per sample), and launched the **100-epoch from-scratch conditional Fiber-seq recipe** on the H100 (`9irlyifc`).

# Key Points

- **Day 3.5 sample identity (Josh Rico):** the 59 ChromBPNet peak sets cover days 0–10 of cardiac organoid differentiation, whereas the `002_1` (proband) and `002_3` (father) Fiber-seq organoids were harvested at **day 3.5** in a different iPSC line. That matches the 2026-12-18 accessibility probe directly (pre-cardiac mesoderm `Ci_1/5/6` highest, late day 5–10 vCM/epicardial/KD states lowest).
- **Contiguous flank null (`chr20`, `002_3` father, 28 `Ci_*` sets):**
  - `n_sets = 1`: `0.88%` core vs `0.41%` contiguous flank (`2.17×`, 0.4 open mols/region)
  - `n_sets = 2`: `1.45%` vs `0.50%` (`2.90×`, 0.7 open mols/region)
  - `n_sets = 3–4`: `1.86%` vs `0.52%` (`3.58×`, 0.9 open mols/region)
  - `n_sets = 5–7`: `2.99%` vs `0.52%` (`5.72×`, 1.5 open mols/region)
  - `n_sets = 8–11`: `3.97%` vs `0.43%` (`9.24×`, 2.0 open mols/region)
  - `n_sets = 12–17`: `4.83%` vs `0.47%` (`10.18×`, 2.4 open mols/region)
  - `n_sets = 18–23`: `7.42%` vs `0.66%` (`11.28×`, 3.7 open mols/region)
  - `n_sets = 24–28`: `22.64%` vs `0.91%` (`24.96×`, 11.3 open mols/region)
- **Control-only non-overlapping 500 bp consensus (`build_ci_consensus.py`):** 28 `Ci_*` sets only (all `Myocd_*` and `Combin_*` dropped), greedy non-overlapping 500 bp summit-centred bins ranked by distinct-set count within ±250 bp (tie-broken by raw summit count), mirroring Metzl-Raz & Zhao Methods 5.8 without needing MACS3 p-values. Gives `500,951` consensus elements (`n>=2`: 333,753; `n>=5`: 206,084; `n>=8`: 155,608; `n>=10`: 132,775).
- **Pooled `figwig_windows.py` (`742abfe` on `dev/nd_condition`):** `--figwig-dir` now accepts multiple directories (`nargs="+"`) and adds `--min-per-condition` (default `0`). Full test suite: 396 passed, 1 skipped; ruff clean.
- **Final region set (`kept_n10/kept_windows.bed`, 379,291 windows):**
  - `select_regions.py` on ENCODE cCRE V4 (`ENCFF465WPJ.bed.gz`, 2,348,854 cCREs → 1,174,636 thinned at 1,057 bp, `chr1–22,X,Y`), `--active-peaks ci_n10.bed` (132,775), `--exclude-peaks ci_n2.bed` (333,753) → `193,009` active, `753,876` background, `227,751` dropped as ambiguous.
  - `figwig_windows.py` across `002_3` and `002_1` with `--min-molecules 32 --min-per-condition 10` → `192,424` active kept (`585` low depth), `186,867` GC-matched background kept (`97.1%` 1:1 match).
  - ChromBPNet fold 0 + `chrY`: **train** `272,609` (`136,564` active GC `0.4725`, `136,045` bg GC `0.4671`), **val** (`chr8, chr20`) `28,512` (`13,938` active, `14,574` bg), **test** (`chr1, chr3, chr6`) `78,170` (`41,922` active, `36,248` bg).
- **Training launch:** 100-epoch from-scratch conditional Fiber-seq recipe running on H100 (`sh04-03n07`, job `56418060`, 29+ h left), detached worktree `$SCRATCH/src/SMFNet_condition_train1` (`742abfe`), `1,065` steps/epoch (`~2.9 it/s`, ~8–9 h total), logging `val/loss`, `val/loss_cond0`, `val/loss_cond1`, `val/loss_uncond`, `val/loss_cre`, and `val/loss_bg` to W&B run `9irlyifc`.

# Details

## Contiguous flank null check (`probe_ci_tiers.py`)

To test whether the 2026-12-18 low-tier enrichment was inflated by breaking spatial autocorrelation, [`probe_ci_tiers.py`](cardioid-ci-regions-and-scratch-training/scripts/probe_ci_tiers.py) evaluated `chr20` on `002_3` (father) using 28 `Ci_*` sets only, comparing each molecule's accessible fraction in the contiguous core (`summit ± 150 bp`) against a contiguous ±150 bp flank window centred at `+2000 bp` on the same molecules (requiring ≥20 called A/T sites in both windows). Full table:

| `Ci` `n_sets` | `chr20` peaks | Core mean | Flank mean | Excess | Core >50% | Contig flank >50% | Ratio | Open mols / region (50×) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | 4,588 | 0.1491 | 0.1175 | +0.0316 | 0.88% | 0.41% | 2.17× | 0.4 |
| 2 | 1,637 | 0.1599 | 0.1220 | +0.0379 | 1.45% | 0.50% | 2.90× | 0.7 |
| 3–4 | 1,673 | 0.1662 | 0.1205 | +0.0457 | 1.86% | 0.52% | 3.58× | 0.9 |
| 5–7 | 1,154 | 0.1816 | 0.1200 | +0.0616 | 2.99% | 0.52% | 5.72× | 1.5 |
| 8–11 | 961 | 0.1942 | 0.1241 | +0.0701 | 3.97% | 0.43% | 9.24× | 2.0 |
| 12–17 | 874 | 0.2041 | 0.1236 | +0.0804 | 4.83% | 0.47% | 10.18× | 2.4 |
| 18–23 | 615 | 0.2363 | 0.1272 | +0.1092 | 7.42% | 0.66% | 11.28× | 3.7 |
| 24–28 | 1,450 | 0.3447 | 0.1308 | +0.2139 | 22.64% | 0.91% | 24.96× | 11.3 |

The same run also measured single-linkage chaining at 250 bp across the 28 `Ci_*` sets on `chr20`: `12,952` groups, max span `2,915 bp`, `853` groups (`6.6%`) > 500 bp, and `132` > 1,000 bp.

## Consensus merge and region selection

[`build_ci_consensus.py`](cardioid-ci-regions-and-scratch-training/scripts/build_ci_consensus.py) loads summits from the 28 `Ci_*_peaks_bpnet.narrowPeak` files (skipping the corrupt `Ci_2` record), counts distinct sets with a summit within ±250 bp of each unique coordinate via prefix sums, and greedily accepts highest-count positions while suppressing candidates within `< 500 bp` so every output interval `[c-250, c+250)` is strictly non-overlapping.

Why `n_sets >= 10` on all 28 `Ci_*` sets instead of hand-subsetting clusters to day 3.5: the inferred cluster-to-state map from 2026-12-18 is approximate (for example `Ci_16`, inferred as epicardial, ranked 6th highest in Fiber-seq accessibility while inferred mesendoderm clusters `Ci_13`/`Ci_17` ranked low). Until Ryan Zhao's official `cluster -> (day, cell_type)` mapping is available, taking control-only `n_sets >= 10` (`132,775` peaks) with `n_sets >= 2` (`333,753` peaks) as `--exclude-peaks` stays 100% orthogonal to the Fiber-seq data, avoids cherry-picking unverified cluster IDs, achieves a clean 97.1% 1:1 GC match against ENCODE cCRE V4, and keeps training time (~8–9 h) well inside the allocation. (`kept_n8` was also built for comparison: `436,395` total windows, `313,083` train.)

Note on `pixi run` regex quoting: passing `--chroms '^chr(\d+|X|Y)$'` through `pixi run` stripped the backslash before `d`, matching only `chrX` and `chrY` (69,316 cCREs). Switching to `--chroms '^chr([0-9]+|X|Y)$'` fixed it (all 24 chromosomes, 2,348,854 cCREs).

## Code change (`nd_condition` commit `742abfe`)

- `data_preparation/fiberseq/figwig_windows.py`: changed `--figwig-dir` to `nargs="+"` (summing `molecules` and `full_span` across sample tables) and added `--min-per-condition` (default `0`, requiring each sample individually to reach that full-span depth).
- `tests/test_condition.py`: added `test_figwig_windows_pooled_and_per_condition_depth` covering single-sample failure, pooled pass with `--min-per-condition 3`, and strict fail with `--min-per-condition 4`.
- Verified with `ruff check`, `ruff format --check`, and `pytest -q` (`396 passed, 1 skipped`), committed and pushed to `dev/nd_condition` (`742abfe`), and checked out detached at `$SCRATCH/src/SMFNet_condition_train1`.

## Commands and provenance

Interactive allocation: job `56418060`, node `sh04-03n07`, 1× H100 80GB HBM3, 8 CPUs (~29 h remaining at launch). Shared pixi env (no local `.pixi` created; `$HOME` at 91%):

```bash
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH \
       PIXI_CACHE_DIR=$SCRATCH/pixi-cache CONDA_OVERRIDE_CUDA=12.0
PIXI="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
```

1. **Consensus merge (`Ci_*` only, non-overlapping 500 bp):**

```bash
$PIXI python $SCRATCH/smfnet_condition/cardioid/build_ci_consensus.py \
  --peaks-dir $SCRATCH/cardioid_peaks/peaks \
  --out-bed $SCRATCH/smfnet_condition/cardioid/ci_consensus_500bp.bed
```

2. **Candidate selection and pooled depth filtering:**

```bash
OUT=$SCRATCH/smfnet_condition/regions_ci_v1
mkdir -p $OUT
awk '$5 >= 2'  $SCRATCH/smfnet_condition/cardioid/ci_consensus_500bp.bed > $OUT/ci_n2.bed
awk '$5 >= 10' $SCRATCH/smfnet_condition/cardioid/ci_consensus_500bp.bed > $OUT/ci_n10.bed

$PIXI python $HOME/repos/SMFNet_condition/data_preparation/fiberseq/select_regions.py \
  --ccre $SCRATCH/smfnet_condition/encode/ENCFF465WPJ.bed.gz \
  --active-peaks $OUT/ci_n10.bed \
  --exclude-peaks $OUT/ci_n2.bed \
  --blacklist /scratch/groups/btrippe/ndiamant/hg38-blacklist.v2.bed.gz \
  --fasta /scratch/groups/btrippe/ndiamant/reference/hg38.fa \
  --chroms '^chr([0-9]+|X|Y)$' \
  --out $OUT/candidates_n10.bed

$PIXI python $HOME/repos/SMFNet_condition/data_preparation/fiberseq/figwig_windows.py \
  --figwig-dir $SCRATCH/fiberseq/002_3/figwig $SCRATCH/fiberseq/002_1/figwig \
  --candidates $OUT/candidates_n10.bed \
  --min-molecules 32 --min-per-condition 10 \
  --out-dir $OUT/kept_n10
```

3. **Training launch ([`train_cardioid_cond_scratch_100ep.sh`](cardioid-ci-regions-and-scratch-training/scripts/train_cardioid_cond_scratch_100ep.sh)):**

```bash
bash $SCRATCH/smfnet_condition/train_cardioid_cond_scratch_100ep.sh
```

- Run name: `cardioid_002_cond_fiberseq_figwig_alphagenome_unet_attn_muon_ema_k9_dilated_ci_n10_scratch_floor85_100ep`
- Output dir: `/scratch/users/diamant/smf_models/cardioid_002_cond_fiberseq_figwig_alphagenome_unet_attn_muon_ema_k9_dilated_ci_n10_scratch_floor85_100ep`
- Log: `/scratch/users/diamant/smf_models/cardioid_002_cond_fiberseq_figwig_alphagenome_unet_attn_muon_ema_k9_dilated_ci_n10_scratch_floor85_100ep.log`
- W&B: <https://wandb.ai/diamant-stanford-university/SMFNet/runs/9irlyifc>
- Verified on Epoch 0: `272,609` train / `28,512` val regions loaded, `8.7 M` trainable / `98.7 M` total params, `1,065` steps/epoch, `~2.87 it/s`, `92–99%` GPU util, `49.4 GB` VRAM.

# Related Notes

- [Cardioid peak sets structure and Fiber-seq match](../../cardioid/2026-12-18/cardioid-peak-sets-structure-and-fiberseq-match.md): source of the 59-set analysis and `per_cluster_tier_adjusted.tsv`; this note audits and revises its merge recommendation and scattered flank null.
- [Downloaded cardioid BPNet peak sets](../../cardioid/2026-12-18/cardioid-bpnet-peaks-download.md): provenance of `$SCRATCH/cardioid_peaks/peaks/` and the corrupt `Ci_2` record skipped by `build_ci_consensus.py`.
- [Health-status conditional SMFNet setup](../2026-12-16/health-status-conditional-fiberseq-setup.md): documents `nd_condition`, the unfiltered figwig conversions for `002_1` and `002_3`, and the global labelling gap (0.081 vs 0.098).
- [Covariation decline and the 100-epoch recipe](../2026-12-02/covariation-decline-annealing.md): defines the 100-epoch `min_lr_fraction=0.85` Muon + EMA recipe used here.

# Open Questions

- **Official cluster-to-day labels:** once Ryan Zhao or Josh Rico provides `cluster -> (day, cell_type)`, check how many day 3.5 lineage-specific peaks (e.g. ectoderm `Ci_28`, pre-cardiac mesoderm `Ci_1/5/6/22`) fell below `n_sets >= 10` and whether a day-3.5-restricted merge improves coverage of rare day 3.5 states.
- **Efficiency-controlled differential benchmark:** which of the selected active regions on non-test chromosomes (`chr8, chr20` and training chroms) actually differ between `002_1` and `002_3` once per-molecule enzyme labelling efficiency is removed? (In progress while this run trains.)
- **From-scratch vs fine-tuned (`init_weights`):** compare this from-scratch run against a run initialized from the GM12878 epoch-99 recipe checkpoint and against an unconditional pooled baseline.
- **Residual labelling effect in condition FiLM:** compare `val/loss_uncond - val/loss` inside `cre_bed` vs background once epochs finish, since the recipe has no per-molecule efficiency input.

# Sources

- SMFNet-dev `nd_condition` commit `742abfe`: `data_preparation/fiberseq/figwig_windows.py`, `data_preparation/fiberseq/select_regions.py`, `tests/test_condition.py`.
- GM12878 recipe template: `$SCRATCH/smfnet_figwig/recipe/train_fiber_recipe100.sh`.
- ENCODE cCRE V4 registry: `$SCRATCH/smfnet_condition/encode/ENCFF465WPJ.bed.gz` (RUES2-derived cardiomyocytes, `ENCSR890QVX`).
- hg38 blacklist v2: `/scratch/groups/btrippe/ndiamant/hg38-blacklist.v2.bed.gz`.
- Scripts archived in [scripts/](cardioid-ci-regions-and-scratch-training/scripts/): `build_ci_consensus.py`, `probe_ci_tiers.py`, `train_cardioid_cond_scratch_100ep.sh`.
