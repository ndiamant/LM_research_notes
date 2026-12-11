# Pair-dense CRE-pair evaluation of the 2026-11-26 capacity runs (2026-12-11): tasks 0-5 =
# {base (additive emission + jitter + short batches), attn4 (4 bottleneck attention layers), coarse_dil
# (unet_coarse_dilations=[2,4,8,16])} x {val pair windows (chr8, chr20), train pair windows (chr12, chr18)},
# epoch 25 (epoch24-step91275.ckpt). Masked diffusion with the additive emission head, so sampled as the
# arch runs' own val samples were (long_range/eval_arch_runs.sbatch: efficiency_dir given, 512 reads,
# 8 x 128 per pass, default steps). All three with code 0d3f031 (loads the coarse-dilation model).
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH PIXI_CACHE_DIR=$SCRATCH/pixi-cache PYTHONFAULTHANDLER=1
export CONDA_OVERRIDE_CUDA=12.0 PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
export NUMBA_CACHE_DIR=${L_SCRATCH:-/tmp}/numba_cache_${SLURM_JOB_ID:-local}
PIXI="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
export CODE=$HOME/repos/SMFNet_unet_figwig_arch  # detached at 0d3f031
export PYTHONPATH=$CODE/src
MODELS=(base attn4 coarse_dil base attn4 coarse_dil); SPLITS=(val val val train train train)
NAME=${MODELS[$SLURM_ARRAY_TASK_ID]}; SPLIT=${SPLITS[$SLURM_ARRAY_TASK_ID]}
TAG=arch_${NAME}_e25
M=/scratch/users/diamant/smf_models/GM12878_fiberseq_figwig_16kb_flank1024_additive_emission_jitter_mixed
case $NAME in base) CKPT=${M}_unet_attn_muon_ema_k9_dilated/epoch24-step91275.ckpt;;
  *) CKPT=${M}_${NAME}_unet_attn_muon_ema_k9_dilated/epoch24-step91275.ckpt;; esac
R=$SCRATCH/smfnet_figwig; F=$SCRATCH/fiberseq/GM12878
if [ $SPLIT = val ]; then
  OUT=$R/eval16_pairs; PAIRS=$R/long_range/cre_pairs_val/cre_pairs.tsv
  CHRS="\"data.cfg.train_chrm=[chr2,chr4,chr5,chr7,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr21,chr22,chrX]\" \"data.cfg.val_chrm=[chr8,chr20]\""
else
  # chr12 and chr18 relabelled as the sampler's val split (no effect on the model)
  OUT=$R/eval16_pairs_train; PAIRS=$R/long_range/cre_pairs_train1218/cre_pairs.tsv
  CHRS="\"data.cfg.train_chrm=[chr2,chr4,chr5,chr7,chr9,chr10,chr11,chr13,chr14,chr15,chr16,chr17,chr19,chr21,chr22,chrX]\" \"data.cfg.val_chrm=[chr12,chr18]\""
fi
S=$OUT/samples_$TAG
DATA="data=figwig data.cfg.fasta_path=/scratch/groups/btrippe/ndiamant/reference/hg38.fa \
  data.cfg.figwig_dir=$F/figwig data.cfg.regions_bed=$OUT/pair_windows.bed data.cfg.efficiency_dir=$F/efficiency \
  data.cfg.region_length=18498 data.cfg.model_input_length=18432 data.cfg.dna_flank=1024 \
  data.cfg.min_read_fraction=0.75 data.cfg.min_overlap=500 data.cfg.min_spanning_molecules=32 \
  $CHRS \"data.cfg.test_chrm=[chr1,chr3,chr6]\" data.cfg.max_regions_per_split=1000"
complete() { $PIXI python -c "import h5py, sys; f = h5py.File(sys.argv[1]); assert len(f['regions']) == f.attrs['num_regions']" "$1" 2>/dev/null; }
