#!/usr/bin/env bash
# Failure-mode analysis, P5 (stages 8 and 10): combine the per-RBP pair results (stage-8 summaries, univariate and binned associations, protein level, the stage-10.2 models, figures, report).
# Usage (from the repo root):  sbatch --dependency=afterok:<array job id> appendix/failure_analysis/slurm/failure_pairs_combine.sbatch [hydra overrides...]
#   defaults: appendix/failure_analysis/conf/failure_analysis.yaml (pairs:); stops unless every RBP is finished with the
#   current settings and inputs.
#SBATCH --job-name=rrb-failure-pairs-combine
#SBATCH --account=gratis
#SBATCH --partition=epyc2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail
W="${SLURM_SUBMIT_DIR}"
cd "$W"

# The project environment is the pixi env (pixi.toml, pixi.lock), as in scripts/slurm/verify_sequences.sbatch.
set +u
eval "$("${PIXI:-$HOME/.pixi/bin/pixi}" shell-hook --frozen --manifest-path "$W/pixi.toml")"
set -u

# matplotlib caches fonts under MPLCONFIGDIR: keep it off the shared home directory
export MPLCONFIGDIR="${TMPDIR:-/tmp}/matplotlib-${SLURM_JOB_ID}"
# BLAS threads: the CPUs of the job (the models' matrix products)
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}" OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK}"

echo "host=$(hostname) job=${SLURM_JOB_ID} commit=$(git rev-parse --short HEAD 2>/dev/null || echo none) start=$(date)"
python appendix/failure_analysis/scripts/failure_analysis.py \
  stage=pairs \
  pairs.step=combine \
  "hydra.run.dir=$W/outputs/slurm/${SLURM_JOB_NAME}-${SLURM_JOB_ID}" \
  "$@"
echo "done=$(date)"
