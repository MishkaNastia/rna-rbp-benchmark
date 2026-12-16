#!/usr/bin/env bash
# Resume the centre-readout model from its best epoch at a tenth of the learning rate.
#
# Why
# ---
# Job 25027127 (readout=centre) reached **val AUROC 0.7570 at epoch 11** against 0.6678 for
# its matched gpool control, 0.6462 for the original warmup run and 0.6858 for that run's
# fine-tune. It then died at epoch 16 with "Input y_pred contains NaN".
#
# The crash was not random. The logs show the model going unstable first: train AUC 0.8044
# at epoch 9, 0.7474 at epoch 10, still at lr ~9e-4 because cosine decays slowly early on.
# So resuming at the same rate would reproduce it. 1e-4 is the rate that worked for the
# first model's fine-tune, where it bought +0.04 in two epochs.
#
# --init-weights, not a resume: it loads the weights and starts a fresh optimiser and
# scheduler, which is the point -- the old optimiser state is what went unstable.
#
# The NaN itself is now survivable: joint/train_loop.py skips a batch whose gradient norm is
# not finite instead of clipping it. clip_grad_norm_ reduces to one total norm, so a single
# NaN made that norm NaN and multiplied every parameter by it -- verified directly: a clean
# bias gradient of 1.0 becomes NaN after clipping alongside one poisoned weight. The skip
# count is logged as a warning, because a count that keeps climbing means divergence that
# the guard is hiding rather than fixing.
#
# Writes to a NEW directory. joint63_centre/model_best.pth is the only copy of the epoch-11
# weights and job 25055463 is scoring it; training into that directory would overwrite it.
#
# Usage:  sbatch finetune_201b.sbatch [extra args for train_joint.py]
#SBATCH --job-name=rrb-ft-201b
#SBATCH --qos=job_gpu_preemptable
#SBATCH --partition=gpu-invest
#SBATCH --gres=gpu:h100:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=90G
#SBATCH --tmp=430G
# 15 epochs at ~580 s plus ~22 min of staging is ~3 h; 8 h leaves room for a requeue onto a
# fresh node, which pays the staging again.
#SBATCH --time=08:00:00
#SBATCH --requeue
#SBATCH --signal=B:TERM@300
#SBATCH --open-mode=append
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail
V="${MUSIC_WORK:-/storage/research/dbmr_luisierlab/temp/vhohenesche}"
# The code this job runs: this repository, so a clone is self-contained.
REPO="${SLURM_SUBMIT_DIR:-$(git rev-parse --show-toplevel)}"
MUSIC_CODE="${MUSIC_CODE:-$REPO/scripts/vhohenesche/music}"
SHARED="${MUSIC_DATA:-/storage/scratch/dbmr_luisierlab/vhohenesche/music_data/within_species}"
LOCAL="${TMPDIR:?TMPDIR is not set; node-local staging needs it}/music_data/within_species"
RBP_LIST="$V/music_data/rbp_lists/rbps_train63.txt"
EMB="$V/results/prott5_music/embeddings"
SEED_WEIGHTS="$V/results/music_201_b/joint63_centre/model_best.pth"
OUT="$V/results/music_201_b/joint63_centre_ft"

[ -f "$SEED_WEIGHTS" ] || { echo "ERROR: no seed weights at $SEED_WEIGHTS" >&2; exit 1; }

module purge
module load Anaconda3/2024.02-1
module load CUDA/11.8.0
module load cuDNN/8.7.0.84-CUDA-11.8.0
eval "$(conda shell.bash hook)"
conda activate "$V/envs/music_pretrain"
export TQDM_DISABLE=1

echo "host=$(hostname) job=${SLURM_JOB_ID} restarts=${SLURM_RESTART_COUNT:-0} start=$(date)"
echo "seed=$SEED_WEIGHTS"
echo "out=$OUT"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader

echo "=== staging cache to node-local disk ==="
stage_start=$(date +%s)
python "$MUSIC_CODE/stage_cache.py" \
  --src "$SHARED" \
  --dst "$LOCAL" \
  --rbp-list "$RBP_LIST" \
  --workers 12
echo "staging took $(( $(date +%s) - stage_start )) s"

echo "=== fine-tuning ==="
cd "$MUSIC_CODE/music"
python train_joint.py \
  --data-root "$LOCAL" \
  --dataset-id "$SHARED" \
  --rbp-list "$RBP_LIST" \
  --embedding-dir "$EMB" \
  --out-dir "$OUT" \
  --init-weights "$SEED_WEIGHTS" \
  --readout centre \
  --scheduler cosine \
  --learn-rate 1e-4 \
  --batch-size 64 \
  --num-epochs 15 \
  --early-stopping 15 \
  --workers "${SLURM_CPUS_PER_TASK:-4}" \
  --buffer-blocks 8 \
  --val-workers 4 \
  "$@"

echo "done=$(date)"
