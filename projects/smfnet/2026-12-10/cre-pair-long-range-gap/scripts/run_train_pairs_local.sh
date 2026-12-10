#!/bin/bash
# Training-chromosome CRE pairs (chr12, chr18; both in the 16 kb models' train_chrm): pair table, pair-dense
# windows, samples of masked and flow e25 (512 reads), long16.py -- as the val run (run_pair_windows_local.sh).
# The sampler is pointed at chr12/chr18 by relabelling them as its val split (no effect on the models).
set -uo pipefail
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH PIXI_CACHE_DIR=$SCRATCH/pixi-cache PYTHONFAULTHANDLER=1
export CONDA_OVERRIDE_CUDA=12.0 PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True NUMBA_CACHE_DIR=/tmp/numba_cache_pairs
PIXI="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
CODE=$HOME/repos/SMFNet_flowmatching_runs3; export PYTHONPATH=$CODE/src
R=$SCRATCH/smfnet_figwig; OUT=$R/eval16_pairs_train; F=$SCRATCH/fiberseq/GM12878; PT=$R/long_range/cre_pairs_train1218
mkdir -p $OUT
M=/scratch/users/diamant/smf_models/GM12878_fiberseq_figwig_16kb_flank1024_alphagenome_unet_attn_muon_ema_k9_dilated_recipe85_25ep_b2095
cd $CODE; git log -1 --oneline; nvidia-smi --query-gpu=name --format=csv,noheader
echo "=== pair table $(date)"
[ -f $PT/cre_pairs.tsv ] || $PIXI python scripts/build_cre_pairs.py hydra.run.dir=$PT figwig_dir=$F/figwig efficiency_dir=$F/efficiency \
    elements_bed=/scratch/groups/btrippe/ndiamant/fiberseq/GM12878/candidates.bed "chromosomes=[chr12,chr18]" || exit 1
echo "=== windows $(date)"
[ -f $OUT/pair_windows.bed ] || CHROMS=chr12,chr18 $PIXI python $R/recipe/build_pair_windows.py $PT/cre_pairs.tsv $OUT 1000 || exit 1
$PIXI python $R/recipe/pair_exposure.py $F/kept_windows.bed $PT/cre_pairs.tsv
DATA="data=figwig data.cfg.fasta_path=/scratch/groups/btrippe/ndiamant/reference/hg38.fa \
  data.cfg.figwig_dir=$F/figwig data.cfg.regions_bed=$OUT/pair_windows.bed \
  data.cfg.region_length=18498 data.cfg.model_input_length=18432 data.cfg.dna_flank=1024 \
  data.cfg.min_read_fraction=0.75 data.cfg.min_overlap=500 data.cfg.min_spanning_molecules=32 \
  \"data.cfg.train_chrm=[chr2,chr4,chr5,chr7,chr9,chr10,chr11,chr13,chr14,chr15,chr16,chr17,chr19,chr21,chr22,chrX]\" \
  \"data.cfg.val_chrm=[chr12,chr18]\" \"data.cfg.test_chrm=[chr1,chr3,chr6]\" data.cfg.max_regions_per_split=1000"
complete() { $PIXI python -c "import h5py, sys; f = h5py.File(sys.argv[1]); assert len(f['regions']) == f.attrs['num_regions']" "$1" 2>/dev/null; }
for GEN in masked flow; do
  S=$OUT/samples_${GEN}_e25
  if [ -f $S/samples.h5 ] && ! complete $S/samples.h5; then rm -f $S/samples.h5; fi
  echo "=== sample $GEN $(date)"
  [ -f $S/samples.h5 ] || eval $PIXI python scripts/sample.py hydra.run.dir=$S "checkpoint='$M"_$GEN"/periodic/epoch24.ckpt'" $DATA \
      regions.source=split regions.split=val sampling.reads_per_region=512 sampling.reads_per_chunk=128 sampling.regions_per_batch=8
  complete $S/samples.h5 || { echo "FAILED $GEN"; exit 1; }
done
echo "=== long16 $(date)"
$PIXI python $R/recipe/long16.py $OUT/long16_pairs.json $PT/cre_pairs.tsv \
    masked_e25=$OUT/samples_masked_e25/samples.h5 flow_e25=$OUT/samples_flow_e25/samples.h5
$PIXI python $R/recipe/pairs_compare.py $OUT/long16_pairs_pairs_masked_e25.tsv $OUT/long16_pairs_pairs_flow_e25.tsv 512 > $OUT/pairs_compare.txt
echo "=== done $(date)"
