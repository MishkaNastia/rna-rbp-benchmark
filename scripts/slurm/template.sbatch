#!/usr/bin/env bash
# <What this job does, one line.>
# Usage (from the repo root):  sbatch scripts/slurm/<name>.sbatch [EXPERIMENT] [hydra overrides...]
#   defaults: EXPERIMENT=example
#SBATCH --job-name=rrb-<name>
#SBATCH --account=gratis
#SBATCH --partition=epyc2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# GPU job: --partition=gpu and --gres=gpu:rtx4090:1 (see CLAUDE.md for limits).

set -euo pipefail
W="${SLURM_SUBMIT_DIR}"
EXPERIMENT=${1:-example}
shift || true

module load Anaconda3
eval "$(conda shell.bash hook)"
conda activate rna-rbp-benchmark

cd "$W"
echo "host=$(hostname) job=${SLURM_JOB_ID} experiment=$EXPERIMENT commit=$(git rev-parse --short HEAD 2>/dev/null || echo none) start=$(date)"
python scripts/<entry>.py \
  "+experiment=$EXPERIMENT" \
  "data.num_workers=${SLURM_CPUS_PER_TASK:-4}" \
  "hydra.run.dir=$W/outputs/slurm/${SLURM_JOB_NAME}-${SLURM_JOB_ID}" \
  "$@"
echo "done=$(date)"
