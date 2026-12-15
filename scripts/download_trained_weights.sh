#!/usr/bin/env bash
# Fetch the checkpoints trained in this project from the Hugging Face Hub.
#
# Usage (from the repo root):
#   bash scripts/download_trained_weights.sh                  # the checkpoints the results use
#   bash scripts/download_trained_weights.sh --all            # every saved epoch as well
#   bash scripts/download_trained_weights.sh --list           # what would be fetched, and where
#
# The repository is not published yet: until it is, this script tells you so and stops
# (docs/WEIGHTS.md, "Publishing"). Set HF_REPO to fetch from somewhere else.

set -euo pipefail

HF_REPO="${HF_REPO:-luisierlab/rna-rbp-benchmark-coral-hydra-rna}"
ROOT="${RNA_BENCHMARK_ROOT:-/storage/research/dbmr_luisierlab/projects/rna_benchmark}"
TARGET="$ROOT/checkpoints/coral_hydra_rna/componentwise_splits_60_80/fold_256"

# The epoch the reported results use, with the checksum of our local copy.
BEST="epoch-3.pt"
BEST_SHA256="d68663a392361add51a3862d0bbde4b530f64666a3a9c7149f701df3585d3ca2"

mode="${1:-default}"
case "$mode" in
  --list)
    echo "repository : $HF_REPO (Hugging Face Hub)"
    echo "target     : $TARGET"
    echo "default    : $BEST  (sha256 $BEST_SHA256)"
    echo "--all      : epoch-1.pt .. epoch-10.pt and resume.pt"
    exit 0
    ;;
  --all|default) ;;
  *) echo "unknown argument: $mode (use --all or --list)" >&2; exit 2 ;;
esac

if ! python -c "import huggingface_hub" 2>/dev/null; then
  echo "huggingface_hub is not installed in this environment." >&2
  echo "Install it, or run this inside the conda environment of envs/coral-rna-fm.yml." >&2
  exit 1
fi

if ! python -c "
import sys
from huggingface_hub import HfApi
from huggingface_hub.utils import HfHubHTTPError
try:
    HfApi().model_info('$HF_REPO')
except Exception as error:  # not published, private, or no network
    print(error, file=sys.stderr)
    sys.exit(1)
" 2>/dev/null; then
  cat >&2 <<NOTE
The Hugging Face repository '$HF_REPO' cannot be read.

If you are looking for the checkpoints trained here, they are not published yet: see the
"Publishing" section of docs/WEIGHTS.md, which lists what has to be done to make them
downloadable. Nothing is missing from this repository; the weights simply have no public
home at the moment.

If they have been published somewhere else, pass it:  HF_REPO=<owner>/<repo> bash $0
NOTE
  exit 1
fi

mkdir -p "$TARGET"
files=("$BEST")
if [ "$mode" = "--all" ]; then
  files=(resume.pt)
  for n in $(seq 1 10); do files+=("epoch-$n.pt"); done
fi

for file in "${files[@]}"; do
  echo "=== $file"
  HF_REPO="$HF_REPO" TARGET="$TARGET" python - "$file" <<'PY'
import os
import sys
from huggingface_hub import hf_hub_download

name = sys.argv[1]
path = hf_hub_download(
    repo_id=os.environ["HF_REPO"], filename=name, local_dir=os.environ["TARGET"]
)
print("->", path)
PY
done

if [ -f "$TARGET/$BEST" ]; then
  echo
  echo "checking $BEST"
  echo "$BEST_SHA256  $TARGET/$BEST" | sha256sum --check -
fi
