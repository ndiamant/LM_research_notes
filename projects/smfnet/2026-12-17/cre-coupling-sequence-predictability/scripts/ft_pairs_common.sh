# Pair-dense CRE-pair evaluation of the partner-only fine-tunes (2026-12-11): tasks 0-3 =
# {partner, control} x {val pair windows (chr8, chr20), train pair windows (chr12, chr18)}, last fine-tune epoch, as the flow e25
# baselines (run_pair_windows_local.sh, run_train_pairs_local.sh): 512 reads, 32-step ODE, 8 x 128 per pass.
# Code b2bff4a (the checkpoints carry the partner-only config fields); sampling never hides calls.
export PATH=/share/software/user/open/pixi/0.53.0/bin:$PATH PIXI_CACHE_DIR=$SCRATCH/pixi-cache PYTHONFAULTHANDLER=1
export CONDA_OVERRIDE_CUDA=12.0 PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
export NUMBA_CACHE_DIR=${L_SCRATCH:-/tmp}/numba_cache_${SLURM_JOB_ID:-local}
PIXI="pixi run --frozen --manifest-path $HOME/repos/SMFNet_unet_figwig/pyproject.toml"
export CODE=$HOME/repos/SMFNet_partner_runs  # detached at b2bff4a
export PYTHONPATH=$CODE/src
MODES=(partner control partner control); SPLITS=(val val train train)
W=${MODES[$SLURM_ARRAY_TASK_ID]}; SPLIT=${SPLITS[$SLURM_ARRAY_TASK_ID]}
TAG=ft_${W}
CKPT=/scratch/users/diamant/smf_models/GM12878_fiberseq_figwig_16kb_flank1024_alphagenome_unet_attn_muon_ema_k9_dilated_recipe85_25ep_b2095_flow_ft_$W/periodic/epoch3.ckpt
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
  data.cfg.figwig_dir=$F/figwig data.cfg.regions_bed=$OUT/pair_windows.bed \
  data.cfg.region_length=18498 data.cfg.model_input_length=18432 data.cfg.dna_flank=1024 \
  data.cfg.min_read_fraction=0.75 data.cfg.min_overlap=500 data.cfg.min_spanning_molecules=32 \
  $CHRS \"data.cfg.test_chrm=[chr1,chr3,chr6]\" data.cfg.max_regions_per_split=1000"
complete() { $PIXI python -c "import h5py, sys; f = h5py.File(sys.argv[1]); assert len(f['regions']) == f.attrs['num_regions']" "$1" 2>/dev/null; }
