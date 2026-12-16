#!/usr/bin/env bash
# Fetch the pretrained encoders this benchmark evaluates, from their official sources, into
# the Hugging Face cache under $RNA_BENCHMARK_ROOT. See docs/WEIGHTS.md for the full table and
# for the two models that cannot be fetched without a browser.
#
# Usage (from the repo root):
#   bash scripts/download_pretrained_weights.sh            # all Hugging Face models
#   bash scripts/download_pretrained_weights.sh rna_fm     # one of: rna_fm rinalmo_mega esm2
#
# Nothing here is ours: each model keeps its own licence and citation.

set -euo pipefail

ROOT="${RNA_BENCHMARK_ROOT:-/storage/research/dbmr_luisierlab/projects/rna_benchmark}"
CACHE="${RNA_BENCHMARK_HF_CACHE:-$ROOT/protein_embedding/huggingface_cache}"

# repo id and the exact revision each reported run used
declare -A REPOS=(
  [rna_fm]="multimolecule/rnafm@7d6e73ad3b48e042b378f9a788a56ccb4d573a27"
  [rinalmo_mega]="multimolecule/rinalmo-mega@5e3a682eb856148fe81f12a25301962c9ffaf0ed"
  [esm2]="facebook/esm2_t30_150M_UR50D@a695f6045e2e32885fa60af20c13cb35398ce30c"
)

wanted=("${@:-}")
if [ -z "${wanted[0]}" ]; then wanted=(rna_fm rinalmo_mega esm2); fi

echo "Hugging Face cache: $CACHE"
mkdir -p "$CACHE"
for name in "${wanted[@]}"; do
  spec="${REPOS[$name]:-}"
  if [ -z "$spec" ]; then
    echo "unknown model: $name (known: ${!REPOS[*]})" >&2
    exit 2
  fi
  repo="${spec%@*}"
  revision="${spec#*@}"
  echo
  echo "=== $name: $repo at $revision"
  HF_HOME="$CACHE" python - "$repo" "$revision" <<'PY'
import sys
from huggingface_hub import snapshot_download

repo, revision = sys.argv[1], sys.argv[2]
path = snapshot_download(repo_id=repo, revision=revision)
print("downloaded to", path)
PY
done

cat <<'NOTE'

Two models are not on the Hugging Face Hub and this script cannot fetch them:

  CORAL (code and the coral-epoch-9 checkpoint)
    code     https://github.com/MarioCatalano99/Coral  (the reported runs used 2ad656c8)
    weights  Zenodo, concept DOI 10.5281/zenodo.19729892 (the reported runs used version 3)
    splits   Zenodo, concept DOI 10.5281/zenodo.19730809
    Put the clone at $RNA_BENCHMARK_ROOT/Models/Coral and the checkpoint under its
    checkpoints/coral-epoch-9/. Do not pip install it: the entry points add it to sys.path.

  HydraRNA (code and weights)
    code     https://github.com/GuipengLi/HydraRNA  (the reported runs used 2a3f5a2)
    weights  the authors' Google Drive folder named in the clone's weights/download_url.txt:
             https://drive.google.com/drive/folders/14ZXi_aANEEdPa_Sc2cQZtUa4dENPDTkz
    Put them at $RNA_BENCHMARK_ROOT/Models/HydraRNA/{weights,dict}. Our copy of
    HydraRNA_model.pt has sha256
    2e04d134840df546a0eb5396b6a0ff8fd52b3d4b7daf8713f1ac641e0dbf87ff

DNABERT-2 (zhihan1996/DNABERT-2-117M) comes bundled inside the CORAL clone, at
Models/Coral/DNABERT-2-117M; the reported runs read it from there, and no revision of it
was recorded.
NOTE
