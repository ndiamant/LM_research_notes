# SDE (stochastic bridge) sampler test of the 16 kb flow e25 model (2026-12-10): tasks 0-5 =
# {standard val windows, pair-dense val windows} x remask eta {0.25, 0.5, 1.0}. Everything else as the
# eta = 0 baseline (eval16_common.sh, run_pair_windows_local.sh): 512 reads, 32 steps, 8 x 128 per pass.
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH PIXI_CACHE_DIR=$SCRATCH/pixi-cache PYTHONFAULTHANDLER=1
export CONDA_OVERRIDE_CUDA=12.0 PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
export NUMBA_CACHE_DIR=${L_SCRATCH:-/tmp}/numba_cache_${SLURM_JOB_ID:-local}
PIXI="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
export CODE=$HOME/repos/SMFNet_flowmatching_runs3  # detached at d79a770
export PYTHONPATH=$CODE/src
ETAS=(0.25 0.5 1.0 0.25 0.5 1.0); WINS=(std std std pairs pairs pairs)
ETA=${ETAS[$SLURM_ARRAY_TASK_ID]}; WIN=${WINS[$SLURM_ARRAY_TASK_ID]}
TAG=flow_e25_eta$ETA
CKPT=/scratch/users/diamant/smf_models/GM12878_fiberseq_figwig_16kb_flank1024_alphagenome_unet_attn_muon_ema_k9_dilated_recipe85_25ep_b2095_flow/periodic/epoch24.ckpt
R=$SCRATCH/smfnet_figwig; OUT=$R/eval16_sde; F=$SCRATCH/fiberseq/GM12878
case $WIN in std) BED=$F/kept_windows.bed;; pairs) BED=$R/eval16_pairs/pair_windows.bed;; esac
S=$OUT/samples_${WIN}_$TAG
DATA="data=figwig data.cfg.fasta_path=/scratch/groups/btrippe/ndiamant/reference/hg38.fa \
  data.cfg.figwig_dir=$F/figwig data.cfg.regions_bed=$BED \
  data.cfg.region_length=18498 data.cfg.model_input_length=18432 data.cfg.dna_flank=1024 \
  data.cfg.min_read_fraction=0.75 data.cfg.min_overlap=500 data.cfg.min_spanning_molecules=32 \
  \"data.cfg.train_chrm=[chr2,chr4,chr5,chr7,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr21,chr22,chrX]\" \
  \"data.cfg.val_chrm=[chr8,chr20]\" \"data.cfg.test_chrm=[chr1,chr3,chr6]\" \
  data.cfg.max_regions_per_split=1000"
complete() { $PIXI python -c "import h5py, sys; f = h5py.File(sys.argv[1]); assert len(f['regions']) == f.attrs['num_regions']" "$1" 2>/dev/null; }
mkdir -p $OUT
