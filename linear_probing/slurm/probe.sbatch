#!/usr/bin/env bash
# Linear probing, step 4: one L2 logistic-regression probe per array task (RBP x feature set).
# Usage (from the repo root):  sbatch --array=0-149 linear_probing/slurm/probe.sbatch [--overwrite]
#   Task i is RBP i // 10 of linear_probing/selected_rbps.txt with feature set i % 10 of
#   linear_probing/probe.yaml (0-1 DNABERT-2, 2-3 RNA-FM, 4-5 RiNALMo-mega, 6-7 HydraRNA, each
#   target then mean; 8 one-hot, 9 4-mer). A finished task (metrics.json) is skipped.
#   Only the baselines, for example:  sbatch --array=8-149:10,9-149:10 linear_probing/slurm/probe.sbatch
#   Extension (the other 48 RBPs, extension.yaml):  sbatch --array=0-479 linear_probing/slurm/probe.sbatch --extension
#SBATCH --job-name=rrb-lp-probe
#SBATCH --account=gratis
#SBATCH --partition=epyc2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=03:00:00
#SBATCH --output=logs/%x-%A_%a.out
#SBATCH --error=logs/%x-%A_%a.err

set -euo pipefail
W="${SLURM_SUBMIT_DIR}"
cd "$W"

# The project environment is the pixi env (pixi.toml, pixi.lock), as in linear_probing/slurm/sites.sbatch.
set +u
eval "$("${PIXI:-$HOME/.pixi/bin/pixi}" shell-hook --frozen --manifest-path "$W/pixi.toml")"
set -u
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}" OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}" MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"

echo "host=$(hostname) job=${SLURM_JOB_ID} task=${SLURM_ARRAY_TASK_ID} commit=$(git rev-parse --short HEAD 2>/dev/null || echo none) start=$(date)"
python linear_probing/scripts/probe.py --task-index "${SLURM_ARRAY_TASK_ID}" "$@"
echo "done=$(date)"
