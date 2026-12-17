#!/usr/bin/env bash
# HydraRNA context experiment: encode its inputs with HydraRNA and keep only the 201-nt slices (coral-hydra-rna), then score them with HydraRNA CORAL (coral-rna-fm).
# Usage (from the repo root):  sbatch scripts/slurm/hydra_rna_context.sbatch [EXPERIMENT] [hydra overrides...]
#   defaults: EXPERIMENT=full_length (Experiment 1), every file in one job, slice stores kept on
#   scratch (<paths.coral_hydra_rna_context_work_dir>/<experiment>/states/all) and resumed.
#   Experiment 2, one source file per array task, stores in $TMPDIR and deleted after scoring:
#     sbatch --array=0-139 --qos=job_gpu_preemptable --partition=gpu-invest \
#       scripts/slurm/hydra_rna_context.sbatch increasing_context
#   A finished file (complete.json) is skipped, so a requeued or resubmitted task redoes only
#   unfinished files. Run scripts/prepare_coral_hydra_rna_context.py first.
#   Debug (encodes 64 inputs per condition, checks batching, no scoring):
#     sbatch --qos=job_debug --time=00:20:00 scripts/slurm/hydra_rna_context.sbatch full_length \
#       encode.limit_inputs=64 context.states_dir=<scratch folder>
#SBATCH --job-name=rrb-hydra-rna-context
#SBATCH --gres=gpu:h100:1   # the cluster requires a GPU type; override with sbatch --gres=
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail
W="${SLURM_SUBMIT_DIR}"
cd "$W"
EXPERIMENT="${1:-full_length}"
[ "$#" -gt 0 ] && shift
TASK="${SLURM_ARRAY_TASK_ID:-}"
OVERRIDES=("context.experiment=$EXPERIMENT" ${TASK:+"context.file_index=$TASK"} "$@")

command -v conda >/dev/null || module load "${CONDA_MODULE:-Anaconda3}"
eval "$(conda shell.bash hook)"
export PYTHONPATH="$W" HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 HF_HUB_DISABLE_PROGRESS_BARS=1
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
echo "host=$(hostname) job=${SLURM_JOB_ID} task=${TASK:-all} gpu=${SLURM_JOB_GPUS:-?} commit=$(git rev-parse --short HEAD 2>/dev/null || echo none) start=$(date)"

# The HydraRNA environment cannot read our configs: resolve its arguments here, in ours.
conda activate coral-rna-fm
read -r DONE CHECKPOINT DICT_DIR GENES SLICES STATES SLICE_LENGTH MAX_LENGTH BATCH_TOKENS CHECK LIMIT <<<"$(python scripts/hydra_rna_context_job.py "${OVERRIDES[@]}")"
conda deactivate
if [ "$DONE" = "complete" ]; then echo "already scored: $SLICES"; echo "done=$(date)"; exit 0; fi
if [ -n "$TASK" ]; then STATES="${TMPDIR:-$STATES}/hydra_rna_context_${TASK}"; fi
echo "slices=$SLICES states=$STATES"

DEBUG=()
if [ "$LIMIT" != none ]; then DEBUG=(--limit-inputs "$LIMIT"); fi
conda activate coral-hydra-rna
python scripts/encode_hydra_rna_context.py --checkpoint "$CHECKPOINT" --dict-dir "$DICT_DIR" \
  --genes "$GENES" --slices "$SLICES" --out "$STATES" --slice-length "$SLICE_LENGTH" \
  --max-length "$MAX_LENGTH" --batch-tokens "$BATCH_TOKENS" --check-batches "$CHECK" --resume \
  "${DEBUG[@]}"
conda deactivate
if [ "$LIMIT" != none ]; then echo "debug encoding only; done=$(date)"; exit 0; fi

conda activate coral-rna-fm
python scripts/score_coral_hydra_rna_context.py "${OVERRIDES[@]}" "context.states_dir=$STATES" \
  "hydra.run.dir=$W/outputs/slurm/${SLURM_JOB_NAME}-${SLURM_JOB_ID}${TASK:+-$TASK}"
if [ -n "$TASK" ]; then rm -rf "$STATES"; fi  # per-file stores are temporary
echo "done=$(date)"
