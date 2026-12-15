#!/usr/bin/env bash
# Quick check that Slurm, the pixi environment, the package and the configs work.
# Produces no results. Run it after any change to the environment or the configs.
# Usage (from the repo root):  sbatch scripts/slurm/smoke_test.sbatch
#SBATCH --job-name=rrb-smoke
#SBATCH --account=gratis
#SBATCH --partition=epyc2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -uo pipefail   # not -e: every step runs, and the exit code reports whether any failed
W="${SLURM_SUBMIT_DIR}"
cd "$W"
fail=0
step() { echo; echo "=== $1"; shift; if "$@"; then echo "PASS"; else echo "FAIL"; fail=1; fi; }

echo "host=$(hostname) cpus=${SLURM_CPUS_PER_TASK:-?} commit=$(git rev-parse --short HEAD 2>/dev/null || echo none) start=$(date)"
PIXI="${PIXI:-$HOME/.pixi/bin/pixi}"
step "pixi environment" bash -c 'set +u; eval "$("'"$PIXI"'" shell-hook --frozen --manifest-path "'"$W"'/pixi.toml")"'
set +u
eval "$("$PIXI" shell-hook --frozen --manifest-path "$W/pixi.toml")"
set -u

step "imports" python -c "import src.data, src.verify, src.probing, src.failure_analysis, hydra; print('imports ok')"
for task in prepare verify proteins failure_analysis; do
  step "config $task resolves" python -c "
from src.config import load_config
load_config('$task')
print('$task ok')"
done
step "unit tests (CPU only)" python -m pytest -q

echo; echo "end=$(date)"; [ $fail -eq 0 ] && echo "SMOKE TEST: ALL PASSED" || echo "SMOKE TEST: SOMETHING FAILED"
exit $fail
