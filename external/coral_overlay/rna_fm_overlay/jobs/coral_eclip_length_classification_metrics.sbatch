#!/usr/bin/env bash
# Classifier metrics for each completed CORAL eCLIP RNA-window length.
#SBATCH --job-name=coral-eclip-len-metrics
#SBATCH --account=gratis
#SBATCH --partition=epyc2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --array=0-4%3
#SBATCH --time=04:00:00
#SBATCH --output=%x-%A_%a.out
#SBATCH --error=%x-%A_%a.err

set -euo pipefail

lengths=(101 201 401 801 1001)
length=${lengths[$SLURM_ARRAY_TASK_ID]}
workspace=${CORAL_WORKSPACE:-${SLURM_SUBMIT_DIR:?}}
state_root=${CORAL_STATE_ROOT:-"$workspace/coral-state"}
python="$workspace/.conda/envs/coral/bin/python"
root=$state_root/results

export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
cd "${CORAL_REPO:-$workspace/coral}"
"$python" scripts/analyze_attention_profile_classification.py \
  --results-dir "$root/eclip_l${length}_test_attention_profiles" \
  --output-dir "$root/eclip_l${length}_test_classification_metrics" \
  --threshold 0.5 \
  --n-bootstrap 1000 \
  --seed 42
