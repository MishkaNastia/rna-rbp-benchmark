#!/usr/bin/env bash
# Train (or evaluate) the frozen RNA-FM CORAL variant on one fold of CORAL's dataset.
# Usage (from the repo root):  sbatch scripts/slurm/train_coral_rna_fm.sbatch [TASK] [hydra overrides...]
#   defaults: TASK=train (10 epochs, fold 256, about 33 min per epoch on an rtx4090; no resume).
#   validation only:  sbatch --time=00:30:00 scripts/slurm/train_coral_rna_fm.sbatch evaluate
#SBATCH --job-name=rrb-coral-rna-fm
#SBATCH --gres=gpu:rtx4090:1   # the cluster requires a GPU type; override with sbatch --gres=
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=08:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail
W="${SLURM_SUBMIT_DIR}"
TASK=${1:-train}
shift || true

command -v conda >/dev/null || module load "${CONDA_MODULE:-Anaconda3}"
eval "$(conda shell.bash hook)"
conda activate coral-rna-fm

cd "$W"
export PYTHONPATH="$W" HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
echo "host=$(hostname) job=${SLURM_JOB_ID} task=$TASK commit=$(git rev-parse --short HEAD 2>/dev/null || echo none) start=$(date)"
python "scripts/${TASK}_coral_rna_fm.py" \
  "hydra.run.dir=$W/outputs/slurm/${SLURM_JOB_NAME}-${SLURM_JOB_ID}" \
  "$@"
echo "done=$(date)"
