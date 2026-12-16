#!/usr/bin/env bash
# Rewrite the RNA feature cache with one window per chunk, one array task per RBP.
# Pure sequential I/O at ~890 MB/s, no GPU: the embeddings are already correct, only their
# arrangement on disk made the shuffled read 6.4x slower than it needed to be.
#
# Usage:  sbatch --array=0-62 rechunk_h5.sbatch [--dry-run]
#SBATCH --job-name=rrb-rechunk-h5
#SBATCH --partition=epyc2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=logs/%x-%A_%a.out
#SBATCH --error=logs/%x-%A_%a.err

set -euo pipefail
V="${MUSIC_WORK:-/storage/research/dbmr_luisierlab/temp/vhohenesche}"
# The code this job runs: this repository, so a clone is self-contained.
REPO="${SLURM_SUBMIT_DIR:-$(git rev-parse --show-toplevel)}"
MUSIC_CODE="${MUSIC_CODE:-$REPO/scripts/vhohenesche/music}"
DATA="${MUSIC_DATA:-/storage/scratch/dbmr_luisierlab/vhohenesche/music_data/within_species}"
RBP_LIST="$V/music_data/rbp_lists/rbps_train63.txt"

module purge
module load Anaconda3/2024.02-1
eval "$(conda shell.bash hook)"
conda activate "$V/envs/music_pretrain"
export TQDM_DISABLE=1

RBP=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$RBP_LIST")
if [[ -z "$RBP" ]]; then
  echo "no RBP at line $((SLURM_ARRAY_TASK_ID + 1)) of $RBP_LIST" >&2
  exit 1
fi

echo "host=$(hostname) job=${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID} rbp=$RBP start=$(date)"
python "$MUSIC_CODE/rechunk_h5.py" --data-root "$DATA" --rbp "$RBP" "$@"
echo "rbp=$RBP done=$(date)"
