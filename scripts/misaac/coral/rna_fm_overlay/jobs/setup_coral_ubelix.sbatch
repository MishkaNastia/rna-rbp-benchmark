#!/usr/bin/env bash
# Create CORAL's environment and download its inference assets on Ubelix.
#
# This is CPU-only setup work. GPU resources are needed later for fast scoring,
# not for environment creation or downloading model weights.
#SBATCH --job-name=coral-setup
#SBATCH --account=gratis
#SBATCH --partition=epyc2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err

set -euo pipefail

workspace=${CORAL_WORKSPACE:-${SLURM_SUBMIT_DIR:?}}
state_root=${CORAL_STATE_ROOT:-"$workspace/coral-state"}
repo=${CORAL_REPO:-"$workspace/coral"}
env_prefix="$workspace/.conda/envs/coral"
cache_dir="$workspace/.cache/huggingface"

[[ -f "$repo/environment.yml" ]] || {
  echo "CORAL source is missing at $repo; sync the workspace before submitting." >&2
  exit 1
}

# Ubelix provides Conda through its Anaconda module, which is not loaded in a
# non-interactive Slurm shell. Fall back to that supported module before giving
# up; do not install a private Conda distribution in $HOME.
if command -v micromamba >/dev/null 2>&1; then
  manager=micromamba
elif command -v mamba >/dev/null 2>&1; then
  manager=mamba
elif command -v conda >/dev/null 2>&1; then
  manager=conda
else
  module load Anaconda3/2024.02-1
  command -v conda >/dev/null 2>&1 || {
    echo "The Ubelix Anaconda module did not provide conda." >&2
    exit 1
  }
  manager=conda
fi

mkdir -p "$cache_dir"
export HF_HOME="$cache_dir"
export HUGGINGFACE_HUB_CACHE="$cache_dir/hub"

if [[ ! -x "$env_prefix/bin/python" ]]; then
  "$manager" env create --prefix "$env_prefix" --file "$repo/environment.yml"
else
  "$manager" env update --prefix "$env_prefix" --file "$repo/environment.yml" --prune
fi

"$env_prefix/bin/python" -m pip install --editable "$repo"

cd "$repo"
bash scripts/download_dnabert_weights.sh
bash scripts/download_weights.sh

# The prediction script normally fetches this lazily. Cache it now so the GPU
# evaluation job does not depend on network access.
"$env_prefix/bin/python" - <<'PY'
from huggingface_hub import snapshot_download

snapshot_download("facebook/esm2_t30_150M_UR50D", revision="a695f6045e2e32885fa60af20c13cb35398ce30c")
print("Cached facebook/esm2_t30_150M_UR50D")
PY

echo "CORAL Ubelix setup complete."
echo "Environment: $env_prefix"
echo "Hugging Face cache: $cache_dir"
