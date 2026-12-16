#!/usr/bin/env bash
# Evaluate completed frozen RiNALMo Mega CORAL eCLIP 1001-nt scores.
#SBATCH --job-name=rinalmo-eclip-metrics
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
repo=${CORAL_REPO:-"$workspace/coral"}
python="$workspace/.conda/envs/coral-rna-fm/bin/python"
results=$state_root/results/frozen_rinalmo_mega_coral_eclip_l1001_test
output=$state_root/results/frozen_rinalmo_mega_coral_eclip_l1001_test_classification_metrics
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
cd "$repo"
"$python" scripts/analyze_rna_fm_eclip_classification.py --results-dir "$results" --output-dir "$output" \
  --probability-column rinalmo_mega_coral_probability --threshold 0.5 --n-bootstrap 1000 --seed 42
