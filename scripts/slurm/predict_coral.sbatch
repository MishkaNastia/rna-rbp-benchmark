#!/usr/bin/env bash
# Score the prepared windows of one RBP with CORAL and its saved protein states.
# Usage (from the repo root):  sbatch scripts/slurm/predict_coral.sbatch [RBP] [hydra overrides...]
#   defaults: RBP=QKI, L201 test windows (conf/coral.yaml). A restarted job continues.
#   quick test:  sbatch --qos=job_debug --time=00:20:00 scripts/slurm/predict_coral.sbatch QKI
#SBATCH --job-name=rrb-coral-predict
#SBATCH --gres=gpu:rtx4090:1   # the cluster requires a GPU type; override with sbatch --gres=
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail
W="${SLURM_SUBMIT_DIR}"
RBP=${1:-QKI}
shift || true

command -v conda >/dev/null || module load "${CONDA_MODULE:-Anaconda3}"
eval "$(conda shell.bash hook)"
conda activate coral

cd "$W"
export PYTHONPATH="$W" HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
echo "host=$(hostname) job=${SLURM_JOB_ID} rbp=$RBP commit=$(git rev-parse --short HEAD 2>/dev/null || echo none) start=$(date)"
python scripts/predict_coral.py \
  "predict.rbp=$RBP" \
  "hydra.run.dir=$W/outputs/slurm/${SLURM_JOB_NAME}-${SLURM_JOB_ID}" \
  "$@"
echo "done=$(date)"
