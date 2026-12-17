#!/usr/bin/env bash
# MuSIC step 5: train one joint model over the 63 RBPs. VARIANT selects one of the published runs;
# the arguments below are exactly those recorded in each run's run.json.
#   gpool_5k_pretrain  upstream readout and warm-up schedule, 5,000 windows/class (phase 1)
#   gpool_5k           phase 2: cosine fine-tune at 1e-4 from phase 1's best checkpoint
#   centre_5k          centre readout, cosine schedule, 5,000 windows/class
#   centre_20k         centre readout, cosine schedule, 20,000 windows/class (MUSIC_DATA_20K)
# Usage: sbatch --export=ALL,VARIANT=centre_5k scripts/slurm/music/train.sbatch
# Copies the cache to node-local disk first; output goes to $RNA_BENCHMARK_ROOT/retrained/music
# (OUT_ROOT), never to the published checkpoints/music. Needs the train and val RNA caches
# (embed_rna.sbatch, rechunk_h5.sbatch); centre_20k reads MUSIC_DATA_20K instead of MUSIC_DATA.
#SBATCH --job-name=rrb-music-train
#SBATCH --nodes=1
#SBATCH --ntasks=1
# A GPU type is required here: some schedulers refuse a bare gpu:1. The centre runs trained on an
# NVIDIA H100 NVL, the gpool runs on an RTX 4090;
# override it with `sbatch --gres=gpu:<type>:1`.
#SBATCH --gres=gpu:h100:1
#SBATCH --cpus-per-task=16
#SBATCH --mem=90G
#SBATCH --tmp=1450G
#SBATCH --time=23:30:00
#SBATCH --requeue
#SBATCH --signal=B:TERM@300
#SBATCH --open-mode=append
#SBATCH --output=logs/%x-%j.out
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/scripts/slurm/music/env.sh"
OUT_ROOT="${OUT_ROOT:-$ROOT/retrained/music}"   # never the published checkpoints/music
COMMON=(--batch-size 64)
case "${VARIANT:?set VARIANT}" in
  gpool_5k_pretrain) ARGS=(--readout gpool --scheduler warmup --num-epochs 200 --early-stopping 20) ;;
  gpool_5k) ARGS=(--readout gpool --scheduler cosine --num-epochs 12 --learn-rate 1e-4 --early-stopping 12
                  --init-weights "$OUT_ROOT/gpool_5k_pretrain/model_best.pth") ;;
  centre_5k) ARGS=(--readout centre --scheduler cosine --num-epochs 50) ;;
  centre_20k) ARGS=(--readout centre --scheduler cosine --num-epochs 15)
              MUSIC_DATA="${MUSIC_DATA_20K:-$ROOT/music_cache/music_data_20k/within_species}" ;;
  *) echo "unknown VARIANT=$VARIANT" >&2; exit 1 ;;
esac
LOCAL="${TMPDIR:?node-local staging needs TMPDIR}/music_data/within_species"
python scripts/music/stage_cache.py --src "$MUSIC_DATA" --dst "$LOCAL" --rbp-list "$RBP_LIST" --workers 12
python scripts/music/train.py --data-root "$LOCAL" --dataset-id "$MUSIC_DATA" --rbp-list "$RBP_LIST" \
  --embedding-dir "$PROTEINS" --out-dir "$OUT_ROOT/$VARIANT" "${COMMON[@]}" "${ARGS[@]}" \
  --workers "${SLURM_CPUS_PER_TASK:-4}" --buffer-blocks 8 --val-workers 4 "$@"
