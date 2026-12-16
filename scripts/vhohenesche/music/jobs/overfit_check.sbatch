#!/usr/bin/env bash
# E1 on MuSIC 201: can the model memorise 1,000 training windows with dropout off?
#
# A cheap, falsifiable check that runs before any other diagnostic, because every other
# experiment is uninterpretable if this one fails. 1,000 windows (10 RBPs x 50 positive x
# 50 negative) are read once into GPU memory, so there is no DataLoader and no GPFS in the
# loop -- the job reads 1 GB and then does nothing but compute.
#
# 4 CPUs and 16 GB are enough for exactly that reason; a short wall clock and a small
# request also get scheduled sooner than the training jobs did.
#
# Usage:  sbatch overfit_check.sbatch [extra args for overfit_check.py]
#   e.g.  sbatch overfit_check.sbatch --keep-dropout      # the comparison run
#SBATCH --job-name=rrb-e1-overfit
#SBATCH --qos=job_gpu_preemptable
#SBATCH --partition=gpu-invest
#SBATCH --gres=gpu:h100:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail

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
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader

cd "$MUSIC_CODE/music"
python overfit_check.py \
  --data-root "$DATA" \
  --rbp-list "$RBP_LIST" \
  --embedding-dir "$EMB" \
  # Explicit: these jobs predate --readout, whose default is now `centre`. The
  # checkpoints they build and read are gpool ones, and load_state_dict would
  # fail on a different graph. Overridable, since "$@" comes after.
  --readout gpool \
  "$@"

echo "done=$(date)"
