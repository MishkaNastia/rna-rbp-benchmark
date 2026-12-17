#!/usr/bin/env bash
# MuSIC step 2: RNAfold structure annotation of the 201-nt windows, one RBP per task (CPU).
# Usage: sbatch --array=0-62 scripts/slurm/music/fold_rna.sbatch     [SPLITS="train val test"]
#SBATCH --job-name=rrb-music-fold
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x-%A_%a.out
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/scripts/slurm/music/env.sh"
RBP=$(rbp_of_task)
RNAfold --version
for SPLIT in ${SPLITS:-train val test}; do
  python scripts/music/embed_rna.py --data-root "$MUSIC_DATA" --rbp "$RBP" --split "$SPLIT" \
    --weights /dev/null --max-length 201 --fold-only
done
