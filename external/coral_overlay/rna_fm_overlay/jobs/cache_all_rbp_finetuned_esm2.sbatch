#!/usr/bin/env bash
# Cache the LoRA-adapted CORAL ESM-2 token states for all eligible RBPs.
#SBATCH --job-name=coral-rbp-cache
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --gres=gpu:rtx4090:1   # the cluster requires a GPU type; override with sbatch --gres=
#SBATCH --time=02:00:00
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err

set -euo pipefail

workspace=${CORAL_WORKSPACE:-${SLURM_SUBMIT_DIR:?}}
state_root=${CORAL_STATE_ROOT:-"$workspace/coral-state"}
repo=${CORAL_REPO:-"$workspace/coral"}
python="$workspace/.conda/envs/coral/bin/python"
fasta=${RBP_FASTA:?Set RBP_FASTA}
out=$state_root/protein_embedding

[[ -x "$python" ]] || { echo "Missing CORAL environment: $python" >&2; exit 1; }
[[ -f "$fasta" ]] || { echo "Missing protein FASTA: $fasta" >&2; exit 1; }

# Fail closed before any model loading if the input is not exactly the expected
# 111 unique protein records.  The script keeps the identifier before the first
# pipe (for example, AGGF1 from >AGGF1|gene=AGGF1|uniprot=Q8N302) as Protein_id.
record_count=$(awk '/^>/{count++} END {print count+0}' "$fasta")
unique_count=$(awk '/^>/{id=substr($0, 2); sub(/[[:space:]].*/, "", id); sub(/\|.*/, "", id); seen[id]=1} END {print length(seen)}' "$fasta")
[[ "$record_count" == 111 && "$unique_count" == 111 ]] || {
  echo "Expected 111 unique FASTA records; found records=$record_count unique_ids=$unique_count" >&2
  exit 1
}
echo "Validated $record_count unique protein records before embedding."

mkdir -p "$out"
export HF_HOME="${RNA_BENCHMARK_ROOT:-$workspace}/protein_embedding/huggingface_cache"
export HUGGINGFACE_HUB_CACHE="$HF_HOME/hub"

cd "$repo"
"$python" scripts/cache_finetuned_protein_embeddings.py \
  --input-fasta "$fasta" \
  --output "$out/coral_finetuned_esm2_states.pt" \
  --device cuda \
  --batch-size 4 \
  --max-protein-length 1250

"$python" - "$out/coral_finetuned_esm2_states.pt" "$out/coral_finetuned_esm2_states.pt.json" <<'PY'
import json
import sys
import torch

cache_path, manifest_path = sys.argv[1:]
cache = torch.load(cache_path, weights_only=True)
keys = sorted(cache["embeddings"])
assert len(keys) == 111, f"Expected 111 cached proteins, found {len(keys)}"
assert all(cache["embeddings"][key]["last_hidden_state"].ndim == 2 for key in keys)
manifest = json.loads(open(manifest_path).read())
assert manifest["protein_count"] == 111
print(f"Validated cache: {len(keys)} Protein_id-keyed token-state embeddings.")
print(f"First five Protein_id keys: {', '.join(keys[:5])}")
PY
