#!/usr/bin/env bash
# Quick check that Slurm + conda env + package + configs work. Produces no results.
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

set -uo pipefail
W="${SLURM_SUBMIT_DIR}"
cd "$W"
fail=0
step() { echo; echo "=== $1"; shift; if "$@"; then echo "PASS"; else echo "FAIL"; fail=1; fi; }

echo "host=$(hostname) cpus=${SLURM_CPUS_PER_TASK:-?} start=$(date)"
step "conda env" bash -c 'module load Anaconda3 && eval "$(conda shell.bash hook)" && conda activate rna-rbp-benchmark'
module load Anaconda3; eval "$(conda shell.bash hook)"; conda activate rna-rbp-benchmark
step "imports" python -c "import src, src.data, src.models, src.evaluation, hydra; print('imports ok')"
step "default config resolves" python scripts/run.py --cfg job
step "experiment config resolves" python scripts/run.py +experiment=example --cfg job
step "unit tests (CPU-only)" python -m pytest -q -x

echo; echo "end=$(date)"; [ $fail -eq 0 ] && echo "SMOKE TEST: ALL PASSED" || echo "SMOKE TEST: SOMETHING FAILED"
exit $fail
