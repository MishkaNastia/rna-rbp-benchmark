#!/usr/bin/env bash
# Build the coral-hydra-rna conda environment (HydraRNA's pinned stack; see README.md, "Installation and setup").
# Usage (from the repo root):  sbatch scripts/slurm/install_hydra_rna_env.sbatch [HydraRNA clone]
#   default clone: paths.models.hydra_rna.repo, resolved from conf/ below.
#   CPU only: nothing here needs a GPU, only nvcc to compile fused_dense_lib.
#SBATCH --job-name=rrb-hydra-rna-env
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=01:30:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail
W="${SLURM_SUBMIT_DIR}"
cd "$W"

command -v conda >/dev/null || module load "${CONDA_MODULE:-Anaconda3}"
command -v nvcc >/dev/null || module load "${CUDA_MODULE:-CUDA/11.8.0}"     # nvcc for fused_dense_lib; HydraRNA is built against cu118
eval "$(conda shell.bash hook)"

# The installer runs before its own environment exists and cannot read a Hydra config (that is
# the whole reason for a separate environment), so the one path it needs is resolved here with
# our own environment and passed in as an argument.
REPO=${1:-}
if [[ -z "$REPO" ]]; then
  conda activate coral-rna-fm
  REPO=$(python -c "from src.config import load_config; print(load_config('coral_hydra_rna').model.repo)")
  conda deactivate
fi

echo "host=$(hostname) job=${SLURM_JOB_ID} repo=$REPO commit=$(git rev-parse --short HEAD 2>/dev/null || echo none) start=$(date)"
HYDRA_RNA_REPO="$REPO" BUILD_DIR="${TMPDIR:-/tmp}/hydra-rna-build-${SLURM_JOB_ID}" \
  bash scripts/hydrarna/install_env.sh
echo "done=$(date)"
