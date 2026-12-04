#!/usr/bin/env bash
# Check a prepared sequence set without the pipeline code (rebuild, genome, values).
# Usage (from the repo root):  sbatch scripts/slurm/verify_sequences.sbatch [hydra overrides...]
#   defaults: data.length, data.split from conf/data/default.yaml, all groups of conf/verify.yaml;
#   name the set as its prepare run did, e.g. ... data.length=201 data.split=test
#   after a prepare job:  sbatch --dependency=afterok:<jobid> scripts/slurm/verify_sequences.sbatch ...
#   log: PASS/FAIL per check, then "ALL OK: <n> checks passed" or a non-zero exit
#SBATCH --job-name=rrb-verify-sequences
#SBATCH --account=gratis
#SBATCH --partition=epyc2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# Sizing: single-threaded. The genome group holds every row of the set at once (seq alone is
# about L bytes per row): rep1 test split, L=201 (1.17 M rows) estimated well under 16G and
# 30 min; a training split at a large L needs more (e.g. --mem=64G --time=02:00:00).

set -euo pipefail
W="${SLURM_SUBMIT_DIR}"
cd "$W"

# The project environment is the pixi env (pixi.toml, pixi.lock), as in prepare_sequences.sbatch;
# there is no conda env rna-rbp-benchmark yet (see docs/HANDOFF.md, Open questions).
set +u
eval "$("${PIXI:-$HOME/.pixi/bin/pixi}" shell-hook --frozen --manifest-path "$W/pixi.toml")"
set -u

echo "host=$(hostname) job=${SLURM_JOB_ID} commit=$(git rev-parse --short HEAD 2>/dev/null || echo none) python=$(command -v python) start=$(date)"
python scripts/verify_sequences.py \
  "hydra.run.dir=$W/outputs/slurm/${SLURM_JOB_NAME}-${SLURM_JOB_ID}" \
  "$@"
echo "done=$(date)"
