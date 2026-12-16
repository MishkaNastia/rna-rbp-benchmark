#!/usr/bin/env bash
# Publish the checkpoints trained in this project to the Hugging Face Hub.
#
# Usage (from the repo root):
#   bash scripts/upload_trained_weights.sh            # dry run: say exactly what would be sent
#   bash scripts/upload_trained_weights.sh --upload   # actually upload (asks to confirm)
#   bash scripts/upload_trained_weights.sh --upload --all   # every saved epoch, not just epoch-3
#
# It uploads ONLY the HydraRNA-CORAL head, which is ours. The frozen RNA-FM, DNABERT-2 and
# RiNALMo-mega heads and the released-CORAL eCLIP scores are a collaborator's and are not
# published from here (docs/WEIGHTS.md).
#
# Nothing leaves this machine unless --upload is given and the prompt is answered with "yes".

set -euo pipefail

HF_REPO="${HF_REPO:-luisierlab/rna-rbp-benchmark-coral-hydra-rna}"
ROOT="${RNA_BENCHMARK_ROOT:-/storage/research/dbmr_luisierlab/projects/rna_benchmark}"
SOURCE="$ROOT/checkpoints/coral_hydra_rna/componentwise_splits_60_80/fold_256"
CARD="docs/MODEL_CARD.md"

BEST="epoch-3.pt"
BEST_SHA256="d68663a392361add51a3862d0bbde4b530f64666a3a9c7149f701df3585d3ca2"

upload=false
all=false
for arg in "$@"; do
  case "$arg" in
    --upload) upload=true ;;
    --all) all=true ;;
    *) echo "unknown argument: $arg (use --upload and/or --all)" >&2; exit 2 ;;
  esac
done

echo "repository  : $HF_REPO (Hugging Face Hub, model repo)"
echo "source      : $SOURCE"
echo "model card  : $CARD"
if $all; then
  echo "files       : every epoch-*.pt and resume.pt (~2.0 GB)"
else
  echo "files       : $BEST only (161 MB, the checkpoint the reported results use)"
fi
echo

if [[ ! -d "$SOURCE" ]]; then
  echo "The checkpoint folder does not exist on this machine: $SOURCE" >&2
  echo "Set RNA_BENCHMARK_ROOT, or run this where the training wrote its checkpoints." >&2
  exit 1
fi

echo "checking $BEST against the checksum recorded in docs/WEIGHTS.md ..."
actual="$(sha256sum "$SOURCE/$BEST" | cut -d' ' -f1)"
if [[ "$actual" != "$BEST_SHA256" ]]; then
  echo "CHECKSUM MISMATCH for $BEST" >&2
  echo "  expected $BEST_SHA256" >&2
  echo "  found    $actual" >&2
  echo "Refusing to publish a file that is not the one the results were computed with." >&2
  exit 1
fi
echo "ok: $actual"
echo

if [[ ! -f "$CARD" ]]; then
  echo "The model card $CARD is missing; write it before publishing." >&2
  exit 1
fi

if ! $upload; then
  cat <<'EOF'

Dry run: nothing was uploaded.

Before running with --upload:
  1. huggingface-cli login            (a token with write access to the organisation)
  2. create the model repository, or let the upload create it
  3. re-read docs/MODEL_CARD.md: it becomes the public description of this checkpoint

Then: bash scripts/upload_trained_weights.sh --upload
EOF
  exit 0
fi

if ! command -v huggingface-cli >/dev/null 2>&1; then
  echo "huggingface-cli is not on PATH. Install huggingface_hub in this environment." >&2
  exit 1
fi

echo "This will make the files above public at https://huggingface.co/$HF_REPO"
read -r -p 'Type "yes" to upload: ' reply
if [[ "$reply" != "yes" ]]; then
  echo "Nothing uploaded."
  exit 0
fi

if $all; then
  huggingface-cli upload "$HF_REPO" "$SOURCE" . --repo-type model
else
  huggingface-cli upload "$HF_REPO" "$SOURCE/$BEST" "$BEST" --repo-type model
fi
huggingface-cli upload "$HF_REPO" "$CARD" README.md --repo-type model

echo
echo "Uploaded. Now verify the download path on a machine without the files:"
echo "  bash scripts/download_trained_weights.sh --list"
echo "  bash scripts/download_trained_weights.sh"
