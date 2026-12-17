#!/usr/bin/env bash
# Released CORAL classification inference for prepared eCLIP test windows.
# Set WINDOW_LENGTH when submitting (for example, WINDOW_LENGTH=1001).
#
# Each task handles one RBP.  It can safely be resubmitted: atomic Parquet shards
# and complete.json make already-finished work a no-op.
#SBATCH --job-name=coral-score
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --gres=gpu:rtx4090:1   # the cluster requires a GPU type; override with sbatch --gres=
#SBATCH --array=0-97%3
#SBATCH --time=12:00:00
# Slurm creates stdout/stderr before the job body can create a directory.  Use
# the established log directory; classification results themselves go to $output.
#SBATCH --output=%x-%A_%a.out
#SBATCH --error=%x-%A_%a.err

set -euo pipefail

workspace=${CORAL_WORKSPACE:-${SLURM_SUBMIT_DIR:?}}
state_root=${CORAL_STATE_ROOT:-"$workspace/coral-state"}
repo=${CORAL_REPO:-"$workspace/coral"}
python="$workspace/.conda/envs/coral/bin/python"
window_length=${WINDOW_LENGTH:?Set WINDOW_LENGTH, for example WINDOW_LENGTH=1001.}
case "$window_length" in
  101|201|401|801|1001) ;;
  *) echo "Unsupported WINDOW_LENGTH: $window_length" >&2; exit 2 ;;
esac
windows=${SEQUENCES_DIR:?Set SEQUENCES_DIR}/L$window_length
protein_fasta=${RBP_FASTA:?Set RBP_FASTA}
protein_cache=$state_root/protein_embedding/coral_finetuned_esm2_states.pt
output=$state_root/results/eclip_l${window_length}_test_attention_profiles

[[ -x "$python" ]] || { echo "Missing CORAL environment: $python" >&2; exit 1; }
[[ -d "$windows" ]] || { echo "Missing windows: $windows" >&2; exit 1; }
[[ -f "$protein_fasta" ]] || { echo "Missing protein FASTA: $protein_fasta" >&2; exit 1; }
[[ -f "$protein_cache" ]] || { echo "Missing CORAL cache: $protein_cache" >&2; exit 1; }
mkdir -p "$output"

export HF_HOME="${RNA_BENCHMARK_ROOT:-$workspace}/protein_embedding/huggingface_cache"
export HUGGINGFACE_HUB_CACHE="$HF_HOME/hub"

mapfile -t rbps < <(find "$windows" -mindepth 1 -maxdepth 1 -type d -printf '%f\n' | sort)
[[ ${#rbps[@]} -eq 98 ]] || { echo "Expected 98 RBP window directories, found ${#rbps[@]}" >&2; exit 1; }
rbp=${rbps[$SLURM_ARRAY_TASK_ID]}

cd "$repo"
"$python" scripts/predict_released.py \
  --parquet "$windows/$rbp/test.parquet" \
  --rbp "$rbp" \
  --protein-fasta "$protein_fasta" \
  --protein-embedding-cache "$protein_cache" \
  --output-dir "$output" \
  --weights "$repo/checkpoints/coral-epoch-9" \
  --device cuda \
  --batch-size 4 \
  --rows-per-shard 512
