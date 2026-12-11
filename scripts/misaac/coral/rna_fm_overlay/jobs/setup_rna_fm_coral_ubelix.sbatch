#!/usr/bin/env bash
# Create assets used only by the frozen RNA-FM CORAL variant.
# Submit locally: scripts/submit_to_ubelix.sh coral/jobs/setup_rna_fm_coral_ubelix.sbatch
# This leaves the original CORAL setup and checkpoints unchanged.
#SBATCH --job-name=rnafm-coral-setup
#SBATCH --account=gratis
#SBATCH --partition=epyc2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=03:00:00
#SBATCH --output=/storage/research/dbmr_luisierlab/temp/misaac/logs/%x-%j.out
#SBATCH --error=/storage/research/dbmr_luisierlab/temp/misaac/logs/%x-%j.err

set -euo pipefail

submit_dir=${SLURM_SUBMIT_DIR:?Slurm did not provide SLURM_SUBMIT_DIR.}
workspace=${CORAL_WORKSPACE:-"$submit_dir"}
[[ -d "$workspace/coral" ]] || workspace=$(cd "$submit_dir/.." && pwd)
repo=${CORAL_REPO:-"$workspace/coral"}
env_prefix="$workspace/.conda/envs/coral-rna-fm"
python="$env_prefix/bin/python"

[[ -f "$repo/environment_rna_fm.yml" ]] || {
  echo "Missing RNA-FM variant environment specification." >&2; exit 1;
}
# This environment intentionally differs from CORAL's paper-reproduction
# environment: MultiMolecule requires a newer PyTorch.  Do not install this
# package into .conda/envs/coral.
if command -v micromamba >/dev/null 2>&1; then
  manager=micromamba
elif command -v mamba >/dev/null 2>&1; then
  manager=mamba
elif command -v conda >/dev/null 2>&1; then
  manager=conda
else
  module load Anaconda3/2024.02-1
  command -v conda >/dev/null 2>&1 || { echo "No Conda manager available." >&2; exit 1; }
  manager=conda
fi
if [[ ! -x "$python" ]]; then
  "$manager" env create --prefix "$env_prefix" --file "$repo/environment_rna_fm.yml"
else
  "$manager" env update --prefix "$env_prefix" --file "$repo/environment_rna_fm.yml"
fi
"$python" -m pip install --editable "$repo" --no-deps
export HF_HOME="$workspace/.cache/huggingface"
export HUGGINGFACE_HUB_CACHE="$HF_HOME/hub"

cd "$repo"
if [[ ! -d data/datasets ]] || [[ -z "$(find data/datasets -mindepth 1 -print -quit 2>/dev/null)" ]]; then
  bash scripts/download_data.sh
fi
# Needed only by the subsequent full protein-cache job. These are original
# CORAL assets, stored separately from RNA-FM-variant training outputs.
[[ -f DNABERT-2-117M/pytorch_model.bin ]] || bash scripts/download_dnabert_weights.sh
[[ -d checkpoints/coral-epoch-9 ]] || bash scripts/download_weights.sh

"$python" - <<'PY'
from coral.rna_fm_hf import load_huggingface_rna_fm
from coral.rinalmo_hf import load_huggingface_rinalmo_mega

model = load_huggingface_rna_fm()
assert model.output_dim() == 640
assert model.backbone.config.max_position_embeddings - 2 == 1024
print("Validated RNA-FM checkpoint: 640 hidden dimensions, 1024 RNA nucleotides.")

rinalmo = load_huggingface_rinalmo_mega()
assert rinalmo.output_dim() == 640
assert rinalmo.backbone.config.max_position_embeddings - 2 == 1022
print("Validated RiNALMo Mega conversion: 640 hidden dimensions, 1022 RNA nucleotides.")
PY
