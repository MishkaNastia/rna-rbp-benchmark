#!/usr/bin/env bash
# Linear probing extension: the site table of each group of the other 48 HepG2 RBPs (one per array task).
# Usage (from the repo root):  sbatch --array=0-3 linear_probing/slurm/extension_sites.sbatch [--overwrite]
#   Task k builds group k of linear_probing/extension.yaml into <root>/linear_probing/extension/sites/group_<k>/.
#SBATCH --job-name=rrb-lp-ext-sites
#SBATCH --account=gratis
#SBATCH --partition=epyc2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=48G
#SBATCH --time=01:30:00
#SBATCH --output=logs/%x-%A_%a.out
#SBATCH --error=logs/%x-%A_%a.err

set -euo pipefail
W="${SLURM_SUBMIT_DIR}"
cd "$W"

# The project environment is the pixi env (pixi.toml, pixi.lock), as in linear_probing/slurm/sites.sbatch.
set +u
eval "$("${PIXI:-$HOME/.pixi/bin/pixi}" shell-hook --frozen --manifest-path "$W/pixi.toml")"
set -u

echo "host=$(hostname) job=${SLURM_JOB_ID} task=${SLURM_ARRAY_TASK_ID} commit=$(git rev-parse --short HEAD 2>/dev/null || echo none) start=$(date)"
python linear_probing/scripts/build_extension_sites.py --group "${SLURM_ARRAY_TASK_ID}" "$@"
echo "done=$(date)"
