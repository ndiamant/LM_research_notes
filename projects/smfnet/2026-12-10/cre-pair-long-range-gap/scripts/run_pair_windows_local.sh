#!/bin/bash
# Pair-dense val windows (build_pair_windows.py): sample masked and flow (16 kb matched pair, epoch 25)
# on the local GPU, then long16.py (CRE pairs, decay, spread) on both. Settings as eval16_sample.sbatch.
set -uo pipefail
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH PIXI_CACHE_DIR=$SCRATCH/pixi-cache PYTHONFAULTHANDLER=1
export CONDA_OVERRIDE_CUDA=12.0 PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True NUMBA_CACHE_DIR=/tmp/numba_cache_pairs
PIXI="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
CODE=$HOME/repos/SMFNet_flowmatching_runs3; export PYTHONPATH=$CODE/src
OUT=$SCRATCH/smfnet_figwig/eval16_pairs; F=$SCRATCH/fiberseq/GM12878
M=/scratch/users/diamant/smf_models/GM12878_fiberseq_figwig_16kb_flank1024_alphagenome_unet_attn_muon_ema_k9_dilated_recipe85_25ep_b2095
DATA="data=figwig data.cfg.fasta_path=/scratch/groups/btrippe/ndiamant/reference/hg38.fa \
  data.cfg.figwig_dir=$F/figwig data.cfg.regions_bed=$OUT/pair_windows.bed \
  data.cfg.region_length=18498 data.cfg.model_input_length=18432 data.cfg.dna_flank=1024 \
  data.cfg.min_read_fraction=0.75 data.cfg.min_overlap=500 data.cfg.min_spanning_molecules=32 \
  \"data.cfg.train_chrm=[chr2,chr4,chr5,chr7,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr21,chr22,chrX]\" \
  \"data.cfg.val_chrm=[chr8,chr20]\" \"data.cfg.test_chrm=[chr1,chr3,chr6]\" data.cfg.max_regions_per_split=1000"
cd $CODE; git log -1 --oneline; nvidia-smi --query-gpu=name --format=csv,noheader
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
$PIXI python $SCRATCH/smfnet_figwig/recipe/long16.py $OUT/long16_pairs.json $SCRATCH/smfnet_figwig/long_range/cre_pairs_val/cre_pairs.tsv \
    masked_e25=$OUT/samples_masked_e25/samples.h5 flow_e25=$OUT/samples_flow_e25/samples.h5
echo "=== done $(date)"
