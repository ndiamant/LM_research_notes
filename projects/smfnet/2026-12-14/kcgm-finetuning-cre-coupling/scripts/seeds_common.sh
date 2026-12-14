# Independent-seed samples of the 16 kb flow e25 model on the pair-dense val windows (2026-12-12):
# tasks 0-2 = sampling.seed 1, 2, 3 (seed 0 is eval16_pairs/samples_flow_e25). ODE, 32 steps, 512 reads,
# 8 regions x 128 reads per pass, as the seed-0 run.
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH PIXI_CACHE_DIR=$SCRATCH/pixi-cache PYTHONFAULTHANDLER=1
export CONDA_OVERRIDE_CUDA=12.0 PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
export NUMBA_CACHE_DIR=${L_SCRATCH:-/tmp}/numba_cache_${SLURM_JOB_ID:-local}
PIXI="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
export CODE=$HOME/repos/SMFNet_flowmatching_runs3  # detached at d79a770
export PYTHONPATH=$CODE/src
SEEDS=(1 2 3); SEED=${SEEDS[$SLURM_ARRAY_TASK_ID]}
CKPT=/scratch/users/diamant/smf_models/GM12878_fiberseq_figwig_16kb_flank1024_alphagenome_unet_attn_muon_ema_k9_dilated_recipe85_25ep_b2095_flow/periodic/epoch24.ckpt
R=$SCRATCH/smfnet_figwig; OUT=$R/kcgm/seeds; F=$SCRATCH/fiberseq/GM12878
BED=$R/eval16_pairs/pair_windows.bed
S=$OUT/samples_flow_e25_seed$SEED
DATA="data=figwig data.cfg.fasta_path=/scratch/groups/btrippe/ndiamant/reference/hg38.fa \
  data.cfg.figwig_dir=$F/figwig data.cfg.regions_bed=$BED \
  data.cfg.region_length=18498 data.cfg.model_input_length=18432 data.cfg.dna_flank=1024 \
  data.cfg.min_read_fraction=0.75 data.cfg.min_overlap=500 data.cfg.min_spanning_molecules=32 \
  \"data.cfg.train_chrm=[chr2,chr4,chr5,chr7,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr21,chr22,chrX]\" \
  \"data.cfg.val_chrm=[chr8,chr20]\" \"data.cfg.test_chrm=[chr1,chr3,chr6]\" \
  data.cfg.max_regions_per_split=1000"
complete() { $PIXI python -c "import h5py, sys; f = h5py.File(sys.argv[1]); assert len(f['regions']) == f.attrs['num_regions']" "$1" 2>/dev/null; }
