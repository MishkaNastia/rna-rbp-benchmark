#!/usr/bin/env bash
# Failure-mode analysis, stage 1: join every CORAL run's scores of one RBP to its prepared sites, one array task per RBP.
# Usage (from the repo root):  sbatch appendix/failure_analysis/slurm/unify_predictions.sbatch [hydra overrides...]
#   defaults: appendix/failure_analysis/conf/failure_analysis.yaml; task i = the i-th RBP of the prepared set at
#   unify.lengths[0] (98 RBPs: --array=0-97); a finished RBP whose settings and inputs are
#   unchanged is skipped, so a resubmission redoes only what is missing or changed.
#   then:  sbatch --dependency=afterok:<this job id> appendix/failure_analysis/slurm/unify_predictions_combine.sbatch
#SBATCH --job-name=rrb-unify-predictions
#SBATCH --account=gratis
#SBATCH --partition=epyc2
#SBATCH --array=0-97
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# Sizing: single-threaded, column-projected reads. AARS (13,120 sites, 8 runs): 8 s of work,
# 46 s with start-up, 0.7 GB peak; the largest RBP (LARP7, 24,008 sites) about 1.3 GB.

set -euo pipefail
W="${SLURM_SUBMIT_DIR}"
cd "$W"

# The project environment is the pixi env (pixi.toml, pixi.lock), as in scripts/slurm/verify_sequences.sbatch;
# there is no conda env rna-rbp-benchmark yet (see docs/HANDOFF.md, Open questions).
set +u
eval "$("${PIXI:-$HOME/.pixi/bin/pixi}" shell-hook --frozen --manifest-path "$W/pixi.toml")"
set -u

echo "host=$(hostname) job=${SLURM_JOB_ID} task=${SLURM_ARRAY_TASK_ID} commit=$(git rev-parse --short HEAD 2>/dev/null || echo none) start=$(date)"
python appendix/failure_analysis/scripts/failure_analysis.py \
  stage=unify \
  unify.step=rbps \
  "unify.rbp_index=${SLURM_ARRAY_TASK_ID}" \
  "hydra.run.dir=$W/outputs/slurm/${SLURM_JOB_NAME}-${SLURM_JOB_ID}" \
  "$@"
echo "done=$(date)"
