#!/usr/bin/env bash
# Stage 2 of the RNA feature cache: RiNALMo embedding, one array task per RBP.
# Run after fold_rna.sbatch has produced every *_annotation.tsv; embed_rna.py skips the
# folding when the annotation is already there, so a task here is pure GPU work.
#
# ~12,500 windows per RBP at the measured 232 seq/s = ~1 min of forward passes, plus the
# model load and the h5 write. The array is throttled so we never hold many GPUs at once,
# and --requeue plus the skip-if-present check make preemption cheap: a requeued task
# re-does at most one of the four files.
#
# Usage:  sbatch --array=0-62%8 embed_rna.sbatch
#SBATCH --job-name=rrb-embed-rna
#SBATCH --qos=job_gpu_preemptable
#SBATCH --partition=gpu-invest
#SBATCH --gres=gpu:rtx4090:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --requeue
#SBATCH --output=logs/%x-%A_%a.out
#SBATCH --error=logs/%x-%A_%a.err

set -euo pipefail
V="${MUSIC_WORK:-/storage/research/dbmr_luisierlab/temp/vhohenesche}"
# The code this job runs: this repository, so a clone is self-contained.
REPO="${SLURM_SUBMIT_DIR:-$(git rev-parse --show-toplevel)}"
MUSIC_CODE="${MUSIC_CODE:-$REPO/scripts/vhohenesche/music}"
# Overridable so a second cache can be built alongside the first without touching it:
#   sbatch --export=ALL,MUSIC_DATA=/storage/scratch/.../music_data_20k/within_species,SPLITS=train ...
DATA="${MUSIC_DATA:-/storage/scratch/dbmr_luisierlab/vhohenesche/music_data/within_species}"
RBP_LIST="$V/music_data/rbp_lists/rbps_train63.txt"
WEIGHTS="$V/downloads/music_src/pretrained_model/RNA/RiNALMo/weights/rinalmo_giga_pretrained.pt"

module purge
module load Anaconda3/2024.02-1
module load CUDA/11.8.0
module load cuDNN/8.7.0.84-CUDA-11.8.0
eval "$(conda shell.bash hook)"
conda activate "$V/envs/music_pretrain"
export PATH="$V/envs/viennarna/prefix/bin:$PATH"
export TQDM_DISABLE=1  # no progress bars in batch logs

RBP=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$RBP_LIST")
if [[ -z "$RBP" ]]; then
  echo "no RBP at line $((SLURM_ARRAY_TASK_ID + 1)) of $RBP_LIST" >&2
  exit 1
fi

echo "host=$(hostname) job=${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID} rbp=$RBP start=$(date)"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader

# Splits to process: override with the SPLITS env var, e.g.
#   sbatch --export=ALL,SPLITS=test <script>
# "test" is the held-out set (heldout.fa); "val" is MuSIC's early-stopping set.
for SPLIT in ${SPLITS:-train val}; do
  python "$MUSIC_CODE/embed_rna.py" \
    --music-dir "$MUSIC_CODE/music" \
    --data-root "$DATA" \
    --rbp "$RBP" \
    --split "$SPLIT" \
    --weights "$WEIGHTS" \
    --max-length 201 \
    --batch-size 32 \
    --dtype float16
done

echo "rbp=$RBP done=$(date)"
