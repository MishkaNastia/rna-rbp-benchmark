#!/usr/bin/env bash
# Create CORAL's environment and download its inference assets on Ubelix.
#
# This is CPU-only setup work. GPU resources are needed later for fast scoring,
# not for environment creation or downloading model weights.
#SBATCH --job-name=coral-setup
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
cache_dir="${RNA_BENCHMARK_ROOT:-$workspace}/protein_embedding/huggingface_cache"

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
  command -v conda >/dev/null || module load "${CONDA_MODULE:-Anaconda3}"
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
for asset in DNABERT-2-117M/pytorch_model.bin checkpoints/coral-epoch-9/adapter_model.safetensors data/datasets/componentwise_splits_60_80/fold_256/train.csv; do
  [[ -f "$asset" ]] || { echo "Missing $asset. Complete the benchmark downloads and links first." >&2; exit 1; }
done

"$env_prefix/bin/python" - <<'PY'
from huggingface_hub import snapshot_download

snapshot_download("facebook/esm2_t30_150M_UR50D", revision="a695f6045e2e32885fa60af20c13cb35398ce30c")
print("Cached facebook/esm2_t30_150M_UR50D")
PY

echo "CORAL Ubelix setup complete."
echo "Environment: $env_prefix"
echo "Hugging Face cache: $cache_dir"
