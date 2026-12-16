#!/usr/bin/env bash
# Reusable evaluation of completed CORAL eCLIP attention-profile inference.
# Override any default via: sbatch --export=ALL,N_BOOTSTRAP=200 <this file>
#SBATCH --job-name=coral-eclip-metrics
#SBATCH --account=gratis
#SBATCH --partition=epyc2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err

set -euo pipefail

workspace=${CORAL_WORKSPACE:-${SLURM_SUBMIT_DIR:?}}
state_root=${CORAL_STATE_ROOT:-"$workspace/coral-state"}
python="$workspace/.conda/envs/coral/bin/python"
results=$state_root/results/eclip_l201_test_attention_profiles
output=$state_root/results/eclip_l201_test_classification_metrics

export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
cd "${CORAL_REPO:-$workspace/coral}"
"$python" scripts/analyze_attention_profile_classification.py \
  --results-dir "$results" \
  --output-dir "$output" \
  --threshold 0.5 \
  --n-bootstrap "${N_BOOTSTRAP:-1000}" \
  --seed 42
