#!/usr/bin/env bash
# MuSIC step 4: rewrite each h5 cache in read-friendly chunks, one RBP per task (CPU).
# Usage: sbatch --array=0-62 scripts/slurm/music/rechunk_h5.sbatch
#SBATCH --job-name=rrb-music-rechunk
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=logs/%x-%A_%a.out
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/scripts/slurm/music/env.sh"
python scripts/music/rechunk_h5.py --data-root "$MUSIC_DATA" --rbp "$(rbp_of_task)" "$@"
