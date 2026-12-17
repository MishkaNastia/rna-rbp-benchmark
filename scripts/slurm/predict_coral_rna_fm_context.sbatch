#!/usr/bin/env bash
# Score eCLIP sites with the RNA-FM CORAL variant, with and without window context: one source file per array task.
# Usage (from the repo root):  sbatch --array=0-62 scripts/slurm/predict_coral_rna_fm_context.sbatch [hydra overrides...]
#   defaults: HepG2 test sites, 1001-nt windows, 201-nt slices (conf/coral_rna_fm_context.yaml); the array
#   index is context.file_index (63 HepG2 files, 77 K562 files).
#   K562:   sbatch --array=0-76 scripts/slurm/predict_coral_rna_fm_context.sbatch "data.cell_lines=[K562]"
#   trial:  sbatch scripts/slurm/predict_coral_rna_fm_context.sbatch "preprocessing.files=[{rbp: QKI}]"
#           (without --array, every selected file in one job)
#   Preemptable: a requeued task continues after its last finished shard; finished files are skipped.
#   Measured (2026-12-12, rtx4090, float32, batch 32): 4-7 min per file with start-up, at most 10 GiB
#   of GPU memory (longest protein) and 2.4 GB of RAM. rtx3090 waited for hours behind other jobs.
#SBATCH --job-name=rrb-coral-rna-fm-context
#SBATCH --gres=gpu:rtx4090:1   # the cluster requires a GPU type; override with sbatch --gres=
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail
W="${SLURM_SUBMIT_DIR}"

command -v conda >/dev/null || module load "${CONDA_MODULE:-Anaconda3}"
eval "$(conda shell.bash hook)"
conda activate coral-rna-fm

cd "$W"
export PYTHONPATH="$W" HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 HF_HUB_DISABLE_PROGRESS_BARS=1
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
echo "host=$(hostname) job=${SLURM_JOB_ID} task=${SLURM_ARRAY_TASK_ID:-all} gpu=${SLURM_JOB_GPUS:-?} commit=$(git rev-parse --short HEAD 2>/dev/null || echo none) start=$(date)"
python scripts/predict_coral_rna_fm_context.py \
  ${SLURM_ARRAY_TASK_ID:+"context.file_index=${SLURM_ARRAY_TASK_ID}"} \
  "hydra.run.dir=$W/outputs/slurm/${SLURM_JOB_NAME}-${SLURM_JOB_ID}" \
  "$@"
echo "done=$(date)"
