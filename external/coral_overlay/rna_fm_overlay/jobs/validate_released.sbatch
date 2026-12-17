#!/usr/bin/env bash
# The released checkpoint on the public fold-2161 validation pairs, scored twice: with the
# original protein tower (direct.csv) and from cached protein token states (cached.csv), the path
# the eCLIP runs use. parity.json records their agreement. An implementation check, not CORAL's
# fold-specific benchmark result. Submit from the CORAL clone with the overlay installed.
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
output=$state_root/results/public_componentwise_fold2161_final_checkpoint_parity
[[ -f "$input" ]] || { echo "Missing public fold: $input" >&2; exit 1; }
mkdir -p "$output"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export HF_HOME="${RNA_BENCHMARK_ROOT:-$workspace}/protein_embedding/huggingface_cache"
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
