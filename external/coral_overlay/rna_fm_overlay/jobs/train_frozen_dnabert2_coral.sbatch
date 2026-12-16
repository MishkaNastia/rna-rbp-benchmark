#!/usr/bin/env bash
# Matched baseline for frozen RNA-FM CORAL: raw frozen DNABERT-2, the same
# frozen original-CORAL ESM-2 state cache, and identical pair-level windows.
# This intentionally does not use CORAL's LoRA/MLM training protocol.
# Defaults use component-wise fold 256, matching train_rna_fm_coral.sbatch.
#SBATCH --job-name=frozen-dnabert2-coral
#SBATCH --account=gratis
#SBATCH --partition=gpu
#SBATCH --qos=job_gpu_preemptable
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --gres=gpu:rtx4090:1
#SBATCH --time=24:00:00
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err

set -euo pipefail

CORAL_SPLIT=${CORAL_SPLIT:-componentwise_splits_60_80}
CORAL_FOLD=${CORAL_FOLD:-256}
workspace=${CORAL_WORKSPACE:-${SLURM_SUBMIT_DIR:?}}
state_root=${CORAL_STATE_ROOT:-"$workspace/coral-state"}
repo=${CORAL_REPO:-"$workspace/coral"}
# DNABERT-2's custom remote-code checkpoint is compatible with CORAL's pinned
# Transformers stack.  This job does not install or change that environment.
python="$workspace/.conda/envs/coral/bin/python"
cache=$state_root/protein_embedding/rna_fm_coral/${CORAL_SPLIT}_fold_${CORAL_FOLD}_esm2_states.pt
output=$state_root/results/frozen_dnabert2_coral

[[ -x "$python" && -f "$cache" && -d "$repo/DNABERT-2-117M" ]] || {
  echo "Missing variant environment, frozen protein cache, or DNABERT-2 weights." >&2; exit 1;
}
export HF_HOME="$workspace/.cache/huggingface"
export HUGGINGFACE_HUB_CACHE="$HF_HOME/hub"

cd "$repo"
"$python" scripts/train_rna_fm.py \
  --rna-backbone dnabert2 --rna-encoder "$repo/DNABERT-2-117M" \
  --split "$CORAL_SPLIT" --fold "$CORAL_FOLD" \
  --protein-embedding-cache "$cache" \
  --output-dir "$output" \
  --epochs 10 --parent-batch-size 1 --window-length 1001 --window-stride 500 \
  --lr 1e-5 --seed 42
