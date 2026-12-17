#!/usr/bin/env bash
# Failure-mode analysis, P4 (stages 4, 6, 7): length/context, sequence, motif and crosslink features of one RBP's sites, one array task per RBP.
# Usage (from the repo root):  sbatch appendix/failure_analysis/slurm/failure_site_features_rbps.sbatch [hydra overrides...]
#   defaults: appendix/failure_analysis/conf/failure_analysis.yaml (site_features:); run prepare first, then rbps (--array=0-97);
#   existing outputs are kept unless site_features.overwrite=true.
#SBATCH --job-name=rrb-failure-site-features-rbps
#SBATCH --account=gratis
#SBATCH --partition=epyc2
#SBATCH --array=0-97
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:45:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail
W="${SLURM_SUBMIT_DIR}"
cd "$W"

# The project environment is the pixi env (pixi.toml, pixi.lock), as in failure_baseline.sbatch.
set +u
eval "$("${PIXI:-$HOME/.pixi/bin/pixi}" shell-hook --frozen --manifest-path "$W/pixi.toml")"
set -u

echo "host=$(hostname) job=${SLURM_JOB_ID} task=${SLURM_ARRAY_TASK_ID:-none} commit=$(git rev-parse --short HEAD 2>/dev/null || echo none) start=$(date)"
python appendix/failure_analysis/scripts/failure_analysis.py \
  stage=site_features \
  site_features.step=rbps \
  "site_features.rbp_index=${SLURM_ARRAY_TASK_ID}" \
  "hydra.run.dir=$W/outputs/slurm/${SLURM_JOB_NAME}-${SLURM_JOB_ID}" \
  "$@"
echo "done=$(date)"
