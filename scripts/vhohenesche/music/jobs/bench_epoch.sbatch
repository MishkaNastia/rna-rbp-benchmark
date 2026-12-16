#!/usr/bin/env bash
# Measure one real training epoch on the real 384 GB h5 cache, sweeping batch size and
# worker count. Replaces the synthetic-tensor projection that gave ~57 h for 200 epochs.
#
# Usage:  sbatch bench_epoch.sbatch [extra args for bench_epoch.py]
#SBATCH --job-name=rrb-bench-epoch
#SBATCH --qos=job_gpu_preemptable
#SBATCH --partition=gpu-invest
#SBATCH --gres=gpu:h100:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=01:30:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail
V="${MUSIC_WORK:-/storage/research/dbmr_luisierlab/temp/vhohenesche}"
# The code this job runs: this repository, so a clone is self-contained.
REPO="${SLURM_SUBMIT_DIR:-$(git rev-parse --show-toplevel)}"
MUSIC_CODE="${MUSIC_CODE:-$REPO/scripts/vhohenesche/music}"
DATA="${MUSIC_DATA:-/storage/scratch/dbmr_luisierlab/vhohenesche/music_data/within_species}"

module purge
module load Anaconda3/2024.02-1
module load CUDA/11.8.0
module load cuDNN/8.7.0.84-CUDA-11.8.0
eval "$(conda shell.bash hook)"
conda activate "$V/envs/music_pretrain"
export TQDM_DISABLE=1

echo "host=$(hostname) job=${SLURM_JOB_ID} cpus=${SLURM_CPUS_PER_TASK:-?} start=$(date)"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader

python "$MUSIC_CODE/bench_epoch.py" \
  --music-dir "$MUSIC_CODE/music" \
  --data-root "$DATA" \
  --rbp-list "$V/music_data/rbp_lists/rbps_train63.txt" \
  --embedding-dir "$V/results/prott5_music/embeddings" \
  --out "$V/results/music_joint/bench_epoch.json" \
  "$@"

echo "done=$(date)"
