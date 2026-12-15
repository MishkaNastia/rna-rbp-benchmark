#!/usr/bin/env bash
# Linear probing, step 1: draw the 15 HepG2 RBPs and build the site table shared by every model.
# Usage (from the repo root):  sbatch linear_probing/slurm/sites.sbatch [--overwrite] [--config PATH]
#   defaults: linear_probing/config.yaml; refuses to replace an existing table without --overwrite.
#SBATCH --job-name=rrb-lp-sites
#SBATCH --account=gratis
#SBATCH --partition=epyc2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail
W="${SLURM_SUBMIT_DIR}"
cd "$W"

# The project environment is the pixi env (pixi.toml, pixi.lock), as in scripts/slurm/.
set +u
eval "$("${PIXI:-$HOME/.pixi/bin/pixi}" shell-hook --frozen --manifest-path "$W/pixi.toml")"
set -u

echo "host=$(hostname) job=${SLURM_JOB_ID} commit=$(git rev-parse --short HEAD 2>/dev/null || echo none) start=$(date)"
python linear_probing/scripts/select_sites.py "$@"
echo "done=$(date)"
