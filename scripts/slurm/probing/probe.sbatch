#!/usr/bin/env bash
# Linear probing, step 4: one L2 logistic-regression probe per array task (RBP x feature set).
# Usage (from the repo root):  sbatch --array=0-89 scripts/slurm/probing/probe.sbatch [--overwrite]
#   Task i is RBP i // 6 of conf/probing/selected_rbps.txt with feature set i % 6 of
#   conf/probing/probe.yaml (0 DNABERT-2, 1 RNA-FM, 2 RiNALMo-mega, 3 HydraRNA, each the
#   target vector; 4 one-hot, 5 4-mer). A finished task (metrics.json) is skipped.
#   Only the baselines, for example:  sbatch --array=4-89:6,5-89:6 scripts/slurm/probing/probe.sbatch
#   Extension (the other 48 RBPs, extension.yaml):  sbatch --array=0-287 scripts/slurm/probing/probe.sbatch --extension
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

# The project environment is the pixi env (pixi.toml, pixi.lock), as in scripts/slurm/probing/sites.sbatch.
set +u
eval "$("${PIXI:-$HOME/.pixi/bin/pixi}" shell-hook --frozen --manifest-path "$W/pixi.toml")"
set -u
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}" OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}" MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"

echo "host=$(hostname) job=${SLURM_JOB_ID} task=${SLURM_ARRAY_TASK_ID} commit=$(git rev-parse --short HEAD 2>/dev/null || echo none) start=$(date)"
python scripts/probing/probe.py --task-index "${SLURM_ARRAY_TASK_ID}" "$@"
echo "done=$(date)"
