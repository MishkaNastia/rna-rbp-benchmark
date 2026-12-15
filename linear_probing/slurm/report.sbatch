#!/usr/bin/env bash
# Linear probing, step 5: evaluate the 150 probes (bootstrap CIs, contrasts, leakage check, figures).
# Usage (from the repo root):  sbatch linear_probing/slurm/report.sbatch
#   After the probes:  sbatch --dependency=afterany:<probe job ids> linear_probing/slurm/report.sbatch
#SBATCH --job-name=rrb-lp-report
#SBATCH --account=gratis
#SBATCH --partition=epyc2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail
W="${SLURM_SUBMIT_DIR}"
cd "$W"

# The project environment is the pixi env (pixi.toml, pixi.lock), as in linear_probing/slurm/sites.sbatch.
set +u
eval "$("${PIXI:-$HOME/.pixi/bin/pixi}" shell-hook --frozen --manifest-path "$W/pixi.toml")"
set -u
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}" OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}" MPLBACKEND=Agg

echo "host=$(hostname) job=${SLURM_JOB_ID} commit=$(git rev-parse --short HEAD 2>/dev/null || echo none) start=$(date)"
python linear_probing/scripts/report.py "$@"
echo "done=$(date)"
