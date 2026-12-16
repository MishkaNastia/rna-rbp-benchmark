#!/usr/bin/env bash
# Score a trained joint MuSIC model on the held-out test split (515,398 windows, 63 RBPs).
#
# No node-local staging here, unlike training: this is a single sequential sweep, which is
# the one access pattern GPFS is good at. 265 GB at the ~266 MB/s the filesystem sustains
# is ~17 min, about what staging alone would cost, so copying first would buy nothing.
#
# Usage:  sbatch score_heldout.sbatch <weights.pth> <out.json> [extra args]
#   e.g.  sbatch score_heldout.sbatch results/music_joint/joint63_finetune/model_best.pth \
#                                     results/music_joint/joint63_finetune/heldout_scores.json
#         sbatch score_heldout.sbatch <w> <o> --shuffle-rbp-embeddings 0   # identity control
#SBATCH --job-name=rrb-score-heldout
#SBATCH --qos=job_gpu_preemptable
#SBATCH --partition=gpu-invest
#SBATCH --gres=gpu:rtx4090:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=90G
#SBATCH --time=02:00:00
#SBATCH --requeue
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail
WEIGHTS="${1:?usage: sbatch score_heldout.sbatch <weights.pth> <out.json> [extra args]}"
OUT="${2:?usage: sbatch score_heldout.sbatch <weights.pth> <out.json> [extra args]}"
shift 2

V="${MUSIC_WORK:-/storage/research/dbmr_luisierlab/temp/vhohenesche}"
# The code this job runs: this repository, so a clone is self-contained.
REPO="${SLURM_SUBMIT_DIR:-$(git rev-parse --show-toplevel)}"
MUSIC_CODE="${MUSIC_CODE:-$REPO/scripts/vhohenesche/music}"
DATA="${MUSIC_DATA:-/storage/scratch/dbmr_luisierlab/vhohenesche/music_data/within_species}"
RBP_LIST="$V/music_data/rbp_lists/rbps_train63.txt"
EMB="$V/results/prott5_music/embeddings"

module purge
module load Anaconda3/2024.02-1
module load CUDA/11.8.0
module load cuDNN/8.7.0.84-CUDA-11.8.0
eval "$(conda shell.bash hook)"
conda activate "$V/envs/music_pretrain"
export TQDM_DISABLE=1

echo "host=$(hostname) job=${SLURM_JOB_ID} start=$(date)"
nvidia-smi --query-gpu=name --format=csv,noheader

cd "$MUSIC_CODE/music"
python score_heldout.py \
  --data-root "$DATA" \
  --rbp-list "$RBP_LIST" \
  --embedding-dir "$EMB" \
  --weights "$WEIGHTS" \
  --out "$OUT" \
  --workers "${SLURM_CPUS_PER_TASK:-4}" \
  # Explicit: these jobs predate --readout, whose default is now `centre`. The
  # checkpoints they build and read are gpool ones, and load_state_dict would
  # fail on a different graph. Overridable, since "$@" comes after.
  --readout gpool \
  "$@"

echo "done=$(date)"
