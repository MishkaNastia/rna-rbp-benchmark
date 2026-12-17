#!/usr/bin/env bash
#SBATCH --job-name=train-frozen
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --gres=gpu:rtx4090:1   # the cluster requires a GPU type; override with sbatch --gres=
#SBATCH --time=24:00:00
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err

set -euo pipefail
workspace=${CORAL_WORKSPACE:-${SLURM_SUBMIT_DIR:?}}
state_root=${CORAL_STATE_ROOT:-"$workspace/coral-state"}
repo=${CORAL_REPO:-"$workspace/coral"}
source "$repo/jobs/frozen_model.sh"
CORAL_SPLIT=${CORAL_SPLIT:-componentwise_splits_60_80}
CORAL_FOLD=${CORAL_FOLD:-256}
cache="$state_root/protein_embedding/rna_fm_coral/${CORAL_SPLIT}_fold_${CORAL_FOLD}_esm2_states.pt"
output="$state_root/results/$run"

[[ -x "$python" && -f "$cache" ]] || {
  echo "Missing environment or frozen protein cache. Run setup then cache job first." >&2; exit 1;
}

cd "$repo"
"$python" scripts/train_rna_fm.py "${encoder_args[@]}" \
  --split "$CORAL_SPLIT" --fold "$CORAL_FOLD" \
  --protein-embedding-cache "$cache" \
  --output-dir "$output" \
  --epochs 10 --parent-batch-size 1 --window-length 1001 --window-stride 500 \
  --lr 1e-5 --seed 42
