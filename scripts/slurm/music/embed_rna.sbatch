#!/usr/bin/env bash
# MuSIC step 3: frozen RiNALMo-giga embeddings + RNAfold channels -> h5 cache, one RBP per task (GPU).
# Usage: sbatch --array=0-62 scripts/slurm/music/embed_rna.sbatch    [SPLITS="train val test"]
#SBATCH --job-name=rrb-music-embed
#SBATCH --nodes=1
#SBATCH --ntasks=1
# A GPU type is required here: some schedulers refuse a bare gpu:1. This is the GPU the reported caches were built on;
# override it with `sbatch --gres=gpu:<type>:1`.
#SBATCH --gres=gpu:rtx4090:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=logs/%x-%A_%a.out
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/scripts/slurm/music/env.sh"
RBP=$(rbp_of_task)
for SPLIT in ${SPLITS:-train val test}; do
  python scripts/music/embed_rna.py --data-root "$MUSIC_DATA" --rbp "$RBP" --split "$SPLIT" \
    --weights "$RINALMO_WEIGHTS" --max-length 201 --batch-size 32 --dtype float16
done
