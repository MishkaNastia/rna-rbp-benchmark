#!/usr/bin/env bash
# MuSIC step 6: score a checkpoint on the uncapped held-out split, with the protein-permutation
# control (identity_control) in the same pass. The readout is the model name's prefix
# (gpool_5k -> gpool); set READOUT only for a checkpoint named otherwise. The readout adds no
# parameters, so a wrong one still loads strictly and only shows up as a wrong AUROC.
# For the three published models the job fails unless the pooled AUROC (all windows, real
# proteins) is within 1e-3 of the reported value in figures/05_music_headline.csv.
# Usage: sbatch --export=ALL,MODEL=centre_5k scripts/slurm/music/score.sbatch
#SBATCH --job-name=rrb-music-score
#SBATCH --nodes=1
#SBATCH --ntasks=1
# A GPU type is required here: some schedulers refuse a bare gpu:1. This is the GPU the reported scoring ran on;
# override it with `sbatch --gres=gpu:<type>:1`.
#SBATCH --gres=gpu:rtx4090:1
#SBATCH --cpus-per-task=16
#SBATCH --mem=90G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x-%j.out
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/scripts/slurm/music/env.sh"
# Writes to rescored/ so the reported results/music and predictions/music stay untouched.
READOUT="${READOUT:-${MODEL%%_*}}"
WEIGHTS="${WEIGHTS:-$ROOT/checkpoints/music/${MODEL:?}/model_best.pth}"
OUT="${OUT:-$ROOT/rescored/music/$MODEL}"
case "$MODEL" in                     # pooled, not the per-RBP mean (0.6809 / 0.7631 / 0.7671)
  gpool_5k)   EXPECT=(--expect-auroc 0.680591) ;;
  centre_5k)  EXPECT=(--expect-auroc 0.750436) ;;
  centre_20k) EXPECT=(--expect-auroc 0.765150) ;;
  *)          EXPECT=() ;;
esac
mkdir -p "$OUT"
python scripts/music/score.py --data-root "$MUSIC_DATA" --rbp-list "$RBP_LIST" \
  --embedding-dir "$PROTEINS" --weights "$WEIGHTS" \
  --readout "$READOUT" --identity-control --calibrate --out "$OUT/heldout_scores.json" \
  --save-predictions "$OUT/heldout_predictions.npz" \
  --workers "${SLURM_CPUS_PER_TASK:-4}" "${EXPECT[@]}" "$@"
