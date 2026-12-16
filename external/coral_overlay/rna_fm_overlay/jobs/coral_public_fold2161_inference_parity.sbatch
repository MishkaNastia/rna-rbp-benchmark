#!/usr/bin/env bash
# Validate standard versus cached-protein inference on a public CORAL fold.
# This uses the released final checkpoint; it does NOT reproduce Figure 3's
# fold-specific model result. Submit locally from workspace root:
#SBATCH --job-name=coral-fold2161-parity
#SBATCH --account=gratis
#SBATCH --partition=gpu
#SBATCH --qos=job_gpu_preemptable
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --gres=gpu:rtx4090:1
#SBATCH --time=12:00:00
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err

set -euo pipefail

workspace=${CORAL_WORKSPACE:-${SLURM_SUBMIT_DIR:?}}
state_root=${CORAL_STATE_ROOT:-"$workspace/coral-state"}
python="$workspace/.conda/envs/coral/bin/python"
repo=${CORAL_REPO:-"$workspace/coral"}
input="$repo/data/datasets/componentwise_splits_60_80/fold_2161/val.csv"
output=$state_root/results/public_componentwise_fold2161_final_checkpoint_parity

[[ -f "$input" ]] || { echo "Missing public fold: $input" >&2; exit 1; }
mkdir -p "$output"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export HF_HOME="$workspace/.cache/huggingface"
export HUGGINGFACE_HUB_CACHE="$HF_HOME/hub"
cd "$repo"

"$python" scripts/cache_finetuned_protein_embeddings.py \
  --input-csv "$input" --output "$output/protein_states.pt" --device cuda --batch-size 4
"$python" scripts/predict.py \
  --input-csv "$input" --output "$output/direct.csv" --device cuda --batch-size 1
"$python" scripts/predict.py \
  --input-csv "$input" --output "$output/cached.csv" --device cuda --batch-size 1 \
  --protein-embedding-cache "$output/protein_states.pt"
"$python" scripts/compare_prediction_paths.py \
  --direct "$output/direct.csv" --cached "$output/cached.csv" --output "$output/parity.json"
