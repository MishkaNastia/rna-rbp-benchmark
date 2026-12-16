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
module purge; module load Anaconda3/2024.02-1 CUDA/11.8.0 cuDNN/8.7.0.84-CUDA-11.8.0
eval "$(conda shell.bash hook)"; conda activate "$V/envs/music_pretrain"
nvidia-smi --query-gpu=name --format=csv,noheader
python "$V/code/bench_rinalmo_len.py" \
  "$V/downloads/music_src/pretrained_model/RNA/RiNALMo/weights/rinalmo_giga_pretrained.pt"
