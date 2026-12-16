#!/usr/bin/env bash
# Failure-mode analysis, P3 and P4: combine the per-RBP feature results (strata summaries, pooled strata, within-class associations, figures, report).
# Usage (from the repo root):  sbatch --dependency=afterok:<array job id> appendix/failure_analysis/slurm/failure_features_combine.sbatch [hydra overrides...]
#   defaults: appendix/failure_analysis/conf/failure_analysis.yaml (baseline:); stops unless every RBP is finished with the
#   current settings and inputs.
#SBATCH --job-name=rrb-failure-features-combine
#SBATCH --account=gratis
#SBATCH --partition=epyc2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=01:00:00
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

echo "host=$(hostname) job=${SLURM_JOB_ID} commit=$(git rev-parse --short HEAD 2>/dev/null || echo none) start=$(date)"
python appendix/failure_analysis/scripts/failure_analysis.py \
  stage=features \
  features.step=combine \
  "hydra.run.dir=$W/outputs/slurm/${SLURM_JOB_NAME}-${SLURM_JOB_ID}" \
  "$@"
echo "done=$(date)"
