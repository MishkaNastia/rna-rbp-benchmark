#!/usr/bin/env bash
# Train frozen RNA-FM + frozen original-CORAL-ESM2 states on one official fold.
# Submit after cache_rna_fm_coral_proteins.sbatch completes:
# Defaults use the selected official component-wise fold 256.  Override on the
# remote sbatch command if a different fold is deliberately selected.
#SBATCH --job-name=rnafm-coral-train
#SBATCH --account=gratis
#SBATCH --partition=gpu
#SBATCH --qos=job_gpu_preemptable
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --gres=gpu:rtx4090:1
#SBATCH --time=24:00:00
#SBATCH --output=/storage/research/dbmr_luisierlab/temp/misaac/logs/%x-%j.out
#SBATCH --error=/storage/research/dbmr_luisierlab/temp/misaac/logs/%x-%j.err

set -euo pipefail

CORAL_SPLIT=${CORAL_SPLIT:-componentwise_splits_60_80}
CORAL_FOLD=${CORAL_FOLD:-256}
submit_dir=${SLURM_SUBMIT_DIR:?Slurm did not provide SLURM_SUBMIT_DIR.}
workspace=${CORAL_WORKSPACE:-"$submit_dir"}
[[ -d "$workspace/coral" ]] || workspace=$(cd "$submit_dir/.." && pwd)
repo=${CORAL_REPO:-"$workspace/coral"}
python="$workspace/.conda/envs/coral-rna-fm/bin/python"
state_root=${CORAL_STATE_ROOT:-"$workspace/coral-state"}
cache="$state_root/protein_embedding/rna_fm_coral/${CORAL_SPLIT}_fold_${CORAL_FOLD}_esm2_states.pt"
output="$state_root/results/rna_fm_coral"

[[ -x "$python" && -f "$cache" ]] || {
  echo "Missing environment or frozen protein cache. Run setup then cache job first." >&2; exit 1;
}
export HF_HOME="$workspace/.cache/huggingface"
export HUGGINGFACE_HUB_CACHE="$HF_HOME/hub"

cd "$repo"
"$python" scripts/train_rna_fm.py \
  --split "$CORAL_SPLIT" --fold "$CORAL_FOLD" \
  --protein-embedding-cache "$cache" \
  --output-dir "$output" \
  --epochs 10 --parent-batch-size 1 --window-length 1001 --window-stride 500 \
  --lr 1e-5 --seed 42
