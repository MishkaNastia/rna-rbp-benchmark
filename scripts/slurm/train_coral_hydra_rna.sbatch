#!/usr/bin/env bash
# Train, evaluate or memory-probe the full-length HydraRNA CORAL variant on one CORAL fold.
# Usage (from the repo root):  sbatch scripts/slurm/train_coral_hydra_rna.sbatch [TASK] [hydra overrides...]
#   defaults: TASK=train (10 epochs, fold 256, an h100 because a full-length pair needs the memory).
#   memory probe (no cache needed):  sbatch --time=00:20:00 --qos=job_debug scripts/slurm/train_coral_hydra_rna.sbatch probe
#   validation only:                 sbatch --time=01:00:00 scripts/slurm/train_coral_hydra_rna.sbatch evaluate
#   A run that hits the wall clock is continued by submitting this script again: it picks up
#   resume.pt in cfg.paths.coral_hydra_rna_checkpoint_dir and starts after the last whole epoch.
#SBATCH --job-name=rrb-coral-hydra-rna
#SBATCH --account=gratis
#SBATCH --partition=gpu
#SBATCH --gres=gpu:h100:1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail
W="${SLURM_SUBMIT_DIR}"
TASK=${1:-train}
shift || true

module load Anaconda3
eval "$(conda shell.bash hook)"
conda activate coral-rna-fm

cd "$W"
export PYTHONPATH="$W" HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
echo "host=$(hostname) job=${SLURM_JOB_ID} task=$TASK gpu=${SLURM_JOB_GPUS:-?} commit=$(git rev-parse --short HEAD 2>/dev/null || echo none) start=$(date)"
python "scripts/${TASK}_coral_hydra_rna.py" \
  "hydra.run.dir=$W/outputs/slurm/${SLURM_JOB_NAME}-${SLURM_JOB_ID}" \
  "$@"
echo "done=$(date)"
