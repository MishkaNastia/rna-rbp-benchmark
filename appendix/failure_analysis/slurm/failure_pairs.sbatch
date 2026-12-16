#!/usr/bin/env bash
# Failure-mode analysis, P5 (stages 8 and 10): the encoders on matched positive-negative pairs (agreement, categories, feature associations, pair sample) of one RBP, one array task per RBP.
# Usage (from the repo root):  sbatch appendix/failure_analysis/slurm/failure_pairs.sbatch [hydra overrides...]
#   defaults: appendix/failure_analysis/conf/failure_analysis.yaml (pairs:); task i = the i-th RBP of the unified sites
#   (98 RBPs: --array=0-97); a finished RBP whose settings and inputs are unchanged is skipped.
#   then:  sbatch --dependency=afterok:<this job id> appendix/failure_analysis/slurm/failure_pairs_combine.sbatch
#SBATCH --job-name=rrb-failure-pairs
#SBATCH --account=gratis
#SBATCH --partition=epyc2
#SBATCH --array=0-97
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail
W="${SLURM_SUBMIT_DIR}"
cd "$W"

# The project environment is the pixi env (pixi.toml, pixi.lock), as in scripts/slurm/verify_sequences.sbatch.
set +u
eval "$("${PIXI:-$HOME/.pixi/bin/pixi}" shell-hook --frozen --manifest-path "$W/pixi.toml")"
set -u

echo "host=$(hostname) job=${SLURM_JOB_ID} task=${SLURM_ARRAY_TASK_ID} commit=$(git rev-parse --short HEAD 2>/dev/null || echo none) start=$(date)"
python appendix/failure_analysis/scripts/failure_analysis.py \
  stage=pairs \
  pairs.step=rbps \
  "pairs.rbp_index=${SLURM_ARRAY_TASK_ID}" \
  "hydra.run.dir=$W/outputs/slurm/${SLURM_JOB_NAME}-${SLURM_JOB_ID}" \
  "$@"
echo "done=$(date)"
