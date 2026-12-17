#!/usr/bin/env bash
# Failure-mode analysis, P3 (stage 5): BLASTN of one chunk of evaluation genes against the training RNAs, one array task per chunk.
# Usage (from the repo root):  sbatch appendix/failure_analysis/slurm/failure_similarity_search.sbatch [hydra overrides...]
#   defaults: appendix/failure_analysis/conf/failure_analysis.yaml (similarity:); finished outputs with unchanged settings are skipped.
#   order: prepare, then search (--array=0-<similarity.rna.chunks - 1>), then sites (--array=0-97), then combine.
#SBATCH --job-name=rrb-failure-similarity-search
#SBATCH --account=gratis
#SBATCH --partition=epyc2
#SBATCH --array=0-99
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=6G
#SBATCH --time=03:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail
W="${SLURM_SUBMIT_DIR}"
cd "$W"

# The project environment is the pixi env (pixi.toml, pixi.lock), as in failure_baseline.sbatch;
# BLAST+ comes from the cluster modules.
module load BLAST+/2.14.0-gompi-2022b
set +u
eval "$("${PIXI:-$HOME/.pixi/bin/pixi}" shell-hook --frozen --manifest-path "$W/pixi.toml")"
set -u

echo "host=$(hostname) job=${SLURM_JOB_ID} task=${SLURM_ARRAY_TASK_ID:-none} commit=$(git rev-parse --short HEAD 2>/dev/null || echo none) start=$(date)"
python appendix/failure_analysis/scripts/failure_analysis.py \
  stage=similarity \
  similarity.step=search \
  "similarity.chunk_index=${SLURM_ARRAY_TASK_ID}" \
  "similarity.threads=${SLURM_CPUS_PER_TASK}" \
  "hydra.run.dir=$W/outputs/slurm/${SLURM_JOB_NAME}-${SLURM_JOB_ID}" \
  "$@"
echo "done=$(date)"
