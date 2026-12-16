#!/usr/bin/env bash
#SBATCH --job-name=rrb-bench-len
#SBATCH --qos=job_gpu_preemptable
#SBATCH --partition=gpu-invest
#SBATCH --gres=gpu:h100:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=00:25:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
set -euo pipefail
V="${MUSIC_WORK:-/storage/research/dbmr_luisierlab/temp/vhohenesche}"
# The code this job runs: this repository, so a clone is self-contained.
REPO="${SLURM_SUBMIT_DIR:-$(git rev-parse --show-toplevel)}"
MUSIC_CODE="${MUSIC_CODE:-$REPO/scripts/vhohenesche/music}"
module purge; module load Anaconda3/2024.02-1 CUDA/11.8.0 cuDNN/8.7.0.84-CUDA-11.8.0
eval "$(conda shell.bash hook)"; conda activate "$V/envs/music_pretrain"
nvidia-smi --query-gpu=name --format=csv,noheader
python "$MUSIC_CODE/bench_rinalmo_len.py" \
  "$V/downloads/music_src/pretrained_model/RNA/RiNALMo/weights/rinalmo_giga_pretrained.pt"
