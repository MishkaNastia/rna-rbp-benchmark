#!/usr/bin/env bash
#SBATCH --job-name=score-frozen
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err

set -euo pipefail
workspace=${CORAL_WORKSPACE:-${SLURM_SUBMIT_DIR:?}}
state_root=${CORAL_STATE_ROOT:-"$workspace/coral-state"}
repo=${CORAL_REPO:-"$workspace/coral"}
source "$repo/jobs/frozen_model.sh"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
cd "$repo"
"$python" scripts/analyze_rna_fm_eclip_classification.py --results-dir "$scores" --output-dir "${scores}_classification_metrics" \
  --probability-column "$probability" --threshold 0.5 --n-bootstrap 1000 --seed 42
