#!/usr/bin/env bash
# Build the conda environment that runs HydraRNA (default name: coral-hydra-rna).
#
# HydraRNA cannot share an environment with the rest of this repository: its vendored fairseq
# pins hydra-core<1.1 and omegaconf<2.1, while our configs need Hydra 1.3. This environment
# therefore holds only HydraRNA's own pinned stack and is used by one script,
# scripts/hydrarna/*.py, which takes plain arguments instead of a Hydra config.
#
# Follows HydraRNA's install_hydrarna_env.sh (python 3.9.12, torch 2.3.1+cu118, mamba-ssm
# 2.2.2, flash-attn 2.6.1, transformers 4.44.0), with two deliberate differences:
#   - the CUDA extensions come from the upstream prebuilt wheels instead of being compiled
#     (same versions, minutes instead of about an hour); only fused_dense_lib has no wheel
#     and is still built from the flash-attention v2.6.1 source;
#   - fairseq is installed from a copy of the clone, so the clone stays pristine.
#
# Usage (needs nvcc and a C++ compiler on PATH; see scripts/slurm/install_hydra_rna_env.sbatch):
#   HYDRA_RNA_REPO=/path/to/Models/HydraRNA scripts/hydrarna/install_env.sh
# Environment variables: ENV_NAME (coral-hydra-rna), HYDRA_RNA_REPO (required),
#   BUILD_DIR ($TMPDIR or a temporary folder), TORCH_CUDA_ARCH_LIST (8.9 and 9.0: rtx4090, h100).

set -euo pipefail

ENV_NAME=${ENV_NAME:-coral-hydra-rna}
HYDRA_RNA_REPO=${HYDRA_RNA_REPO:?set HYDRA_RNA_REPO to the HydraRNA clone (paths.models.hydra_rna.repo)}
BUILD_DIR=${BUILD_DIR:-${TMPDIR:-/tmp}/hydra-rna-build-$$}
export TORCH_CUDA_ARCH_LIST=${TORCH_CUDA_ARCH_LIST:-"8.9;9.0"}
export MAX_JOBS=${MAX_JOBS:-${SLURM_CPUS_PER_TASK:-8}}

WHEELS=(
  "https://github.com/Dao-AILab/causal-conv1d/releases/download/v1.4.0/causal_conv1d-1.4.0+cu118torch2.3cxx11abiFALSE-cp39-cp39-linux_x86_64.whl"
  "https://github.com/state-spaces/mamba/releases/download/v2.2.2/mamba_ssm-2.2.2+cu118torch2.3cxx11abiFALSE-cp39-cp39-linux_x86_64.whl"
  "https://github.com/Dao-AILab/flash-attention/releases/download/v2.6.1/flash_attn-2.6.1+cu118torch2.3cxx11abiFALSE-cp39-cp39-linux_x86_64.whl"
)

[[ -d "$HYDRA_RNA_REPO/fairseq" ]] || { echo "no fairseq in $HYDRA_RNA_REPO" >&2; exit 1; }
command -v nvcc >/dev/null || { echo "nvcc is not on PATH: load a CUDA 11.8 module first" >&2; exit 1; }

eval "$(conda shell.bash hook)"
if conda env list | awk '{print $1}' | grep -qx "$ENV_NAME"; then
  echo "conda environment $ENV_NAME already exists; remove it first (conda env remove -n $ENV_NAME)" >&2
  exit 1
fi

echo "== [1/6] creating $ENV_NAME (python 3.9.12)"
conda create -y -q -n "$ENV_NAME" python=3.9.12
conda activate "$ENV_NAME"
python -m pip install --quiet --upgrade "pip==24.0"

echo "== [2/6] torch 2.3.1 + cu118"
python -m pip install --quiet torch==2.3.1 torchvision==0.18.1 torchaudio==2.3.1 \
  --index-url https://download.pytorch.org/whl/cu118

echo "== [3/6] prebuilt CUDA extensions (causal-conv1d, mamba-ssm, flash-attn)"
python -m pip install --quiet "${WHEELS[@]}"

echo "== [4/6] fused_dense_lib from the flash-attention v2.6.1 source (no wheel exists)"
mkdir -p "$BUILD_DIR"
git clone --quiet --depth 1 --branch v2.6.1 https://github.com/Dao-AILab/flash-attention \
  "$BUILD_DIR/flash-attention"
python -m pip install --quiet --no-build-isolation "$BUILD_DIR/flash-attention/csrc/fused_dense_lib"

echo "== [5/6] HydraRNA's fairseq, from a copy so the clone stays unchanged"
# fairseq's build writes egg-info and generated C++ next to its sources; the clone is an
# external dependency we never edit, so it is built from a copy.
cp -r "$HYDRA_RNA_REPO/fairseq" "$BUILD_DIR/fairseq"
python -m pip install --quiet "cython<3.1" "numpy<2" "omegaconf<2.1" "hydra-core<1.1"
( cd "$BUILD_DIR/fairseq" \
  && cython fairseq/data/data_utils_fast.pyx -3 \
  && cython fairseq/data/token_block_utils_fast.pyx -3 \
  && python -m pip install --quiet --no-build-isolation . )

echo "== [6/6] remaining runtime dependencies"
python -m pip install --quiet "transformers==4.44.0" pandas tqdm tensorboardX

echo "== versions"
python - <<'PY'
import importlib, torch
print(f"  python           {__import__('sys').version.split()[0]}")
print(f"  torch            {torch.__version__} (cuda {torch.version.cuda})")
for name in ("fairseq", "mamba_ssm", "causal_conv1d", "flash_attn", "transformers", "numpy",
             "omegaconf", "hydra"):
    try:
        module = importlib.import_module(name)
        print(f"  {name:16s} {getattr(module, '__version__', 'installed')}")
    except Exception as error:  # noqa: BLE001
        print(f"  {name:16s} MISSING: {error}")
import flash_attn.ops.fused_dense as fused  # fails loudly if fused_dense_lib did not build
print("  fused_dense      ok")
from fairseq.models.hydraAttRNA import HydraAttRNAModel  # the model HydraRNA registers
print("  HydraAttRNA      registered")
PY

rm -rf "$BUILD_DIR"
echo "done: conda activate $ENV_NAME"
