#!/usr/bin/env bash
# Prepare and validate the RNA sequence set of data.split for one sequence length.
# Usage (from the repo root):  sbatch scripts/slurm/prepare_sequences.sbatch [hydra overrides...]
#   defaults: data.length, data.split from conf/data/default.yaml; e.g. ... data.length=201
#   outputs:  <root>/sequences/L<length>/<RBP>/<split>.parquet (paths.rbp_sequences_dir) and
#             <root>/sequences/reports/L<length>/<split>/ (paths.sequence_report_dir), never
#             overwritten unless preprocessing.overwrite=true
#SBATCH --job-name=rrb-prepare-sequences
#SBATCH --account=gratis
#SBATCH --partition=epyc2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# Sizing (integration test, 5 files): ~20 s and <= 10.5 GB per file with every check on;
# the largest training file is ~1.4x larger, so 32G; 279 files ~ 1.5 h, so 4 h.

set -euo pipefail
W="${SLURM_SUBMIT_DIR}"
cd "$W"

# The project environment is the pixi env (pixi.toml, pixi.lock); there is no conda env
# rna-rbp-benchmark yet (see docs/HANDOFF.md, Open questions). Activation scripts read unset
# variables, so nounset is off while activating (job 24227204 failed on this).
set +u
eval "$("${PIXI:-$HOME/.pixi/bin/pixi}" shell-hook --frozen --manifest-path "$W/pixi.toml")"
set -u

echo "host=$(hostname) job=${SLURM_JOB_ID} cpus=${SLURM_CPUS_PER_TASK:-?} commit=$(git rev-parse --short HEAD 2>/dev/null || echo none) python=$(command -v python) start=$(date)"
python scripts/prepare_sequences.py \
  "hydra.run.dir=$W/outputs/slurm/${SLURM_JOB_NAME}-${SLURM_JOB_ID}" \
  "$@"
echo "done=$(date)"
