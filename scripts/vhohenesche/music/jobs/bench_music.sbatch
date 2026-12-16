#!/usr/bin/env bash
# Measure RNAfold, RiNALMo and joint-MuSIC training throughput on one GPU.
# Usage:  sbatch bench_music.sbatch [extra args for bench_music.py]
#   defaults: 200 RNAfold seqs, 256 RiNALMo seqs at batch 1/8/32/64, 30 training steps
#SBATCH --job-name=rrb-bench-music
#SBATCH --qos=job_gpu_preemptable
#SBATCH --partition=gpu-invest
#SBATCH --gres=gpu:rtx4090:1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=00:40:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail
V="${MUSIC_WORK:-/storage/research/dbmr_luisierlab/temp/vhohenesche}"
# The code this job runs: this repository, so a clone is self-contained.
REPO="${SLURM_SUBMIT_DIR:-$(git rev-parse --show-toplevel)}"
MUSIC_CODE="${MUSIC_CODE:-$REPO/scripts/vhohenesche/music}"

module purge
module load Anaconda3/2024.02-1
module load CUDA/11.8.0
module load cuDNN/8.7.0.84-CUDA-11.8.0
eval "$(conda shell.bash hook)"
conda activate "$V/envs/music_pretrain"

# MuSIC calls plain "RNAfold", so our build has to be on PATH.
export PATH="$V/envs/viennarna/prefix/bin:$PATH"

echo "host=$(hostname) job=${SLURM_JOB_ID} cpus=${SLURM_CPUS_PER_TASK:-?} python=$(command -v python) start=$(date)"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader

python "$MUSIC_CODE/bench_music.py" \
  --weights "$V/downloads/music_src/pretrained_model/RNA/RiNALMo/weights/rinalmo_giga_pretrained.pt" \
  "$@"

echo "done=$(date)"
