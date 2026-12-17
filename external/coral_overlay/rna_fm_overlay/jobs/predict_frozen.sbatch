#!/usr/bin/env bash
#SBATCH --job-name=predict-frozen
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --gres=gpu:rtx4090:1   # the cluster requires a GPU type; override with sbatch --gres=
#SBATCH --array=0-97%3
#SBATCH --time=12:00:00
#SBATCH --output=%x-%A_%a.out
#SBATCH --error=%x-%A_%a.err

set -euo pipefail
workspace=${CORAL_WORKSPACE:-${SLURM_SUBMIT_DIR:?}}
state_root=${CORAL_STATE_ROOT:-"$workspace/coral-state"}
repo=${CORAL_REPO:-"$workspace/coral"}
source "$repo/jobs/frozen_model.sh"
root=${SEQUENCES_DIR:?Set SEQUENCES_DIR}/L1001
protein_fasta=${RBP_FASTA:?Set RBP_FASTA}
protein_cache=$state_root/protein_embedding/coral_finetuned_esm2_states.pt
fold=componentwise_splits_60_80/fold_256
folder=$run
if [[ -n "${CHECKPOINT_ROOT:-}" && "$1" == rna_fm ]]; then folder=coral_rna_fm; fi
weights="${CHECKPOINT_ROOT:-$state_root/results}/$folder/$fold/epoch-$epoch.pt"
mapfile -t rbps < <(find "$root" -mindepth 1 -maxdepth 1 -type d -printf '%f\n' | sort)
[[ ${#rbps[@]} -eq 98 ]] || { echo "Expected 98 RBP directories, found ${#rbps[@]}" >&2; exit 1; }
rbp=${rbps[$SLURM_ARRAY_TASK_ID]}
cd "$repo"
"$python" scripts/predict_rna_fm_eclip.py "${encoder_args[@]}" --parquet "$root/$rbp/test.parquet" --rbp "$rbp" \
  --protein-fasta "$protein_fasta" --protein-embedding-cache "$protein_cache" \
  --weights "$weights" --output "$scores/$rbp/scores.parquet" --device cuda
