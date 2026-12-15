#!/usr/bin/env bash
# <What this job does, one line.>
# Usage (from the repo root):  sbatch scripts/slurm/<name>.sbatch [hydra overrides...]
#SBATCH --job-name=rrb-<name>
#SBATCH --account=gratis
#SBATCH --partition=epyc2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# GPU job: --partition=gpu and --gres=gpu:rtx4090:1 (see CLAUDE.md for the limits).

set -euo pipefail
W="${SLURM_SUBMIT_DIR}"
cd "$W"

# The project environment is the pixi env (pixi.toml, pixi.lock). A job that needs a model
# encoder activates its conda environment from envs/ instead; see train_coral_rna_fm.sbatch.
set +u
eval "$("${PIXI:-$HOME/.pixi/bin/pixi}" shell-hook --frozen --manifest-path "$W/pixi.toml")"
set -u

echo "host=$(hostname) job=${SLURM_JOB_ID} commit=$(git rev-parse --short HEAD 2>/dev/null || echo none) start=$(date)"
python scripts/<entry>.py \
  "hydra.run.dir=$W/outputs/slurm/${SLURM_JOB_NAME}-${SLURM_JOB_ID}" \
  "$@"
echo "done=$(date)"
