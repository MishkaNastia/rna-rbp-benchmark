#!/usr/bin/env bash
# Stage 1 of the RNA feature cache: RNAfold only, one array task per RBP.
#
# Why this is a separate job from embed_rna.sbatch: RNAfold is the slow half and needs no
# GPU. Measured 13.2 seq/s on one core, so one RBP's 12,500 windows (10,000 train +
# 2,500 val) take ~16 min, while RiNALMo embeds the same windows in ~1 min at batch 32.
# Folding on the GPU partition would leave a GPU idle for 16 min per RBP; here the 63
# tasks run on free CPU nodes and the GPU job afterwards is short.
#
# RNAfold is single-threaded: upstream calls `RNAfold -p --noPS` as one subprocess over the
# whole FASTA, so the parallelism has to come from the array, not from `-j`. We do not add
# `-j` because it may reorder output and the annotation parser reads the result positionally.
#
# Usage:  sbatch --array=0-62 fold_rna.sbatch
#SBATCH --job-name=rrb-fold-rna
#SBATCH --partition=epyc2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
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

module purge
module load Anaconda3/2024.02-1
eval "$(conda shell.bash hook)"
conda activate "$V/envs/music_pretrain"

# MuSIC calls plain "RNAfold", so our build has to be on PATH.
export PATH="$V/envs/viennarna/prefix/bin:$PATH"

# Upstream's run_rnafold wraps the fold in a tqdm bar that it refreshes per sequence even
# when stdout is a file, which would put ~12,500 redraws in each array task's log.
export TQDM_DISABLE=1

RBP=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$RBP_LIST")
if [[ -z "$RBP" ]]; then
  echo "no RBP at line $((SLURM_ARRAY_TASK_ID + 1)) of $RBP_LIST" >&2
  exit 1
fi

echo "host=$(hostname) job=${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID} rbp=$RBP start=$(date)"
command -v RNAfold
RNAfold --version

# Splits to process: override with the SPLITS env var, e.g.
#   sbatch --export=ALL,SPLITS=test <script>
# "test" is the held-out set (heldout.fa); "val" is MuSIC's early-stopping set.
for SPLIT in ${SPLITS:-train val}; do
  python "$MUSIC_CODE/embed_rna.py" \
    --music-dir "$MUSIC_CODE/music" \
    --data-root "$DATA" \
    --rbp "$RBP" \
    --split "$SPLIT" \
    --weights /dev/null \
    --max-length 201 \
    --fold-only
done

echo "rbp=$RBP done=$(date)"
