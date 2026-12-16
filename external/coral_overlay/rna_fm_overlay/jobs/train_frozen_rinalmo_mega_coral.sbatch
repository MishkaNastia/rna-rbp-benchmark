#!/usr/bin/env bash
# Third matched encoder baseline: frozen RiNALMo Mega with the same data,
# protein-state cache, windows, pooling, and trainable CORAL layers as RNA-FM.
# The MultiMolecule RiNALMo conversion is documented as representation-equivalent
# to the published checkpoint and avoids an additional FlashAttention build.
# Defaults use component-wise fold 256.
#SBATCH --job-name=frozen-rinalmo-mega-coral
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
python="$workspace/.conda/envs/coral-rna-fm/bin/python"
cache=$state_root/protein_embedding/rna_fm_coral/${CORAL_SPLIT}_fold_${CORAL_FOLD}_esm2_states.pt
output=$state_root/results/frozen_rinalmo_mega_coral

[[ -x "$python" && -f "$cache" ]] || {
  echo "Missing RiNALMo environment or frozen protein cache. Run setup then cache job first." >&2; exit 1;
}
export HF_HOME="$workspace/.cache/huggingface"
export HUGGINGFACE_HUB_CACHE="$HF_HOME/hub"

cd "$repo"
"$python" scripts/train_rna_fm.py \
  --rna-backbone rinalmo-mega \
  --split "$CORAL_SPLIT" --fold "$CORAL_FOLD" \
  --protein-embedding-cache "$cache" \
  --output-dir "$output" \
  --epochs 10 --parent-batch-size 1 --window-length 1001 --window-stride 500 \
  --lr 1e-5 --seed 42
