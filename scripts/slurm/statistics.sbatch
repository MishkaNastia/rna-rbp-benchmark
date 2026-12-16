#!/usr/bin/env bash
# Statistical analysis of the retained experiments (results/statistics/), one stage or all.
# Usage (from the repo root):  sbatch scripts/slurm/statistics.sbatch [hydra overrides...]
#   default: statistics.stage=all;  e.g. sbatch scripts/slurm/statistics.sbatch statistics.stage=music
#SBATCH --job-name=rrb-statistics
#SBATCH --account=gratis
#SBATCH --partition=epyc2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# CPU only: the stages read saved tables and predictions, refit nothing and run no inference.
# The slowest stage is probing, which resamples 315 prediction files in about three minutes;
# with its draws already cached under statistics.cache_dir the whole task takes under a minute.

set -euo pipefail
W="${SLURM_SUBMIT_DIR}"
cd "$W"

set +u
eval "$("${PIXI:-$HOME/.pixi/bin/pixi}" shell-hook --frozen --manifest-path "$W/pixi.toml")"
set -u

# One thread per library. The work is already vectorised over bootstrap resamples, so extra
# threads buy nothing, and on a shared login node they are what exhausts the process limit.
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

echo "host=$(hostname) job=${SLURM_JOB_ID} commit=$(git rev-parse --short HEAD 2>/dev/null || echo none) start=$(date)"
python scripts/statistics.py \
  "hydra.run.dir=$W/outputs/slurm/${SLURM_JOB_NAME}-${SLURM_JOB_ID}" \
  "$@"
echo "done=$(date)"
