#!/usr/bin/env bash
# Compare the inputs of the RNA-FM context experiment and earlier runs on the same sites (tables, figures).
# Usage (from the repo root):  sbatch scripts/slurm/compare_coral_rna_fm_context.sbatch [hydra overrides...]
#   defaults: both cell lines, 1001-nt windows, 201-nt slices (conf/coral_rna_fm_context.yaml);
#   run it after the predict_coral_rna_fm_context.sbatch arrays, e.g. --dependency=afterok:<id>.
#   Measured (2026-12-12): about 14 s per source file at 1,000 resamples, under 1 GB of RAM.
#SBATCH --job-name=rrb-coral-rna-fm-context-compare
#SBATCH --account=gratis
#SBATCH --partition=epyc2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail
W="${SLURM_SUBMIT_DIR}"
cd "$W"
# The project environment is the pixi env, as in verify_sequences.sbatch.
set +u
eval "$("${PIXI:-$HOME/.pixi/bin/pixi}" shell-hook --frozen --manifest-path "$W/pixi.toml")"
set -u
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
echo "host=$(hostname) job=${SLURM_JOB_ID} commit=$(git rev-parse --short HEAD 2>/dev/null || echo none) start=$(date)"
python scripts/compare_coral_rna_fm_context.py \
  "data.cell_lines=[HepG2,K562]" \
  "hydra.run.dir=$W/outputs/slurm/${SLURM_JOB_NAME}-${SLURM_JOB_ID}" \
  "$@"
echo "done=$(date)"
