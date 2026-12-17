#!/usr/bin/env bash
#SBATCH --job-name=validate-released
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --gres=gpu:rtx4090:1   # the cluster requires a GPU type; override with sbatch --gres=
#SBATCH --time=12:00:00
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err

set -euo pipefail

workspace=${CORAL_WORKSPACE:-${SLURM_SUBMIT_DIR:?}}
state_root=${CORAL_STATE_ROOT:-"$workspace/coral-state"}
python="$workspace/.conda/envs/coral/bin/python"
repo=${CORAL_REPO:-"$workspace/coral"}
input="$repo/data/datasets/componentwise_splits_60_80/fold_2161/val.csv"
output=$state_root/results/validation_2161
[[ -f "$input" ]] || { echo "Missing public fold: $input" >&2; exit 1; }
mkdir -p "$output"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export HF_HOME="${RNA_BENCHMARK_ROOT:-$workspace}/protein_embedding/huggingface_cache"
export HUGGINGFACE_HUB_CACHE="$HF_HOME/hub"
cd "$repo"

"$python" scripts/predict.py --input-csv "$input" --output "$output/direct.csv" --device cuda --batch-size 1
