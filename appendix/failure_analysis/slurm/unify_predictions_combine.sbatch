#!/usr/bin/env bash
# Failure-mode analysis, stage 1: combine the finished RBPs into the unified prediction set, its checks and report.md.
# Usage (from the repo root):  sbatch appendix/failure_analysis/slurm/unify_predictions_combine.sbatch [hydra overrides...]
#   defaults: appendix/failure_analysis/conf/failure_analysis.yaml; needs every RBP finished by unify_predictions.sbatch
#   with the same settings and unchanged inputs (it stops and names them otherwise), e.g.
#   sbatch --dependency=afterok:<array job id> appendix/failure_analysis/slurm/unify_predictions_combine.sbatch
#   output: <paths.failure_analysis_dir>/unify/ (report.md, checks.csv, ...)
#SBATCH --job-name=rrb-unify-predictions-combine
#SBATCH --account=gratis
#SBATCH --partition=epyc2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# Sizing: single-threaded. Holds the 1.17 M sites in pandas and streams the 9.4 M predictions
# through pyarrow; parses the GENCODE GTF (about 1 min) and hashes each checkpoint once.

set -euo pipefail
W="${SLURM_SUBMIT_DIR}"
cd "$W"

# The project environment is the pixi env (pixi.toml, pixi.lock), as in scripts/slurm/verify_sequences.sbatch.
set +u
eval "$("${PIXI:-$HOME/.pixi/bin/pixi}" shell-hook --frozen --manifest-path "$W/pixi.toml")"
set -u

echo "host=$(hostname) job=${SLURM_JOB_ID} commit=$(git rev-parse --short HEAD 2>/dev/null || echo none) start=$(date)"
python appendix/failure_analysis/scripts/failure_analysis.py \
  stage=unify \
  unify.step=combine \
  "hydra.run.dir=$W/outputs/slurm/${SLURM_JOB_NAME}-${SLURM_JOB_ID}" \
  "$@"
echo "done=$(date)"
