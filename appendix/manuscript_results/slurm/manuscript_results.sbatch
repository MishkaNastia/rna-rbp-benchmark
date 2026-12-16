#!/usr/bin/env bash
# Consolidate the manuscript's quantitative results (appendix/manuscript_results/README.md).
# Usage (from the repo root):  sbatch appendix/manuscript_results/slurm/manuscript_results.sbatch [overrides...]
#   default: manuscript_results.stage=all;  one stage:  ... manuscript_results.stage=dataset
#SBATCH --job-name=rrb-manuscript-results
#SBATCH --account=gratis
#SBATCH --partition=epyc2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# CPU only: every stage reads saved tables, predictions and build reports, refits nothing and
# runs no inference. The whole task takes well under a minute.

set -euo pipefail
W="${SLURM_SUBMIT_DIR}"
cd "$W"

set +u
eval "$("${PIXI:-$HOME/.pixi/bin/pixi}" shell-hook --frozen --manifest-path "$W/pixi.toml")"
set -u

# One thread per library. The work is small and already vectorised, so extra threads buy
# nothing and on a shared node they are what exhausts the process limit.
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

echo "host=$(hostname) job=${SLURM_JOB_ID} commit=$(git rev-parse --short HEAD 2>/dev/null || echo none) start=$(date)"
python appendix/manuscript_results/scripts/manuscript_results.py \
  "hydra.run.dir=$W/outputs/slurm/${SLURM_JOB_NAME}-${SLURM_JOB_ID}" \
  "$@"
echo "done=$(date)"
