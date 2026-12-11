#!/usr/bin/env bash
# Cache original-CORAL-LoRA ESM-2 token states for one RNA-FM CORAL fold.
# Submit with, for example:
# Defaults use the selected official component-wise fold 256.  Override on the
# remote sbatch command if a different fold is deliberately selected.
#SBATCH --job-name=rnafm-coral-cache
#SBATCH --account=gratis
#SBATCH --partition=gpu
#SBATCH --qos=job_gpu_preemptable
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --gres=gpu:rtx4090:1
#SBATCH --time=04:00:00
#SBATCH --output=/storage/research/dbmr_luisierlab/temp/misaac/logs/%x-%j.out
#SBATCH --error=/storage/research/dbmr_luisierlab/temp/misaac/logs/%x-%j.err

set -euo pipefail

CORAL_SPLIT=${CORAL_SPLIT:-componentwise_splits_60_80}
CORAL_FOLD=${CORAL_FOLD:-256}
submit_dir=${SLURM_SUBMIT_DIR:?Slurm did not provide SLURM_SUBMIT_DIR.}
workspace=${CORAL_WORKSPACE:-"$submit_dir"}
[[ -d "$workspace/coral" ]] || workspace=$(cd "$submit_dir/.." && pwd)
repo=${CORAL_REPO:-"$workspace/coral"}
python="$workspace/.conda/envs/coral/bin/python"
fold_dir="$repo/data/datasets/$CORAL_SPLIT/fold_$CORAL_FOLD"
state_root=${CORAL_STATE_ROOT:-"$workspace/coral-state"}
output_root="$state_root/protein_embedding/rna_fm_coral"
output="$output_root/${CORAL_SPLIT}_fold_${CORAL_FOLD}_esm2_states.pt"

[[ -x "$python" && -f "$fold_dir/train.csv" && -f "$fold_dir/val.csv" ]] || {
  echo "Run setup_rna_fm_coral_ubelix.sbatch first." >&2; exit 1;
}
mkdir -p "$output_root"
export HF_HOME="$workspace/.cache/huggingface"
export HUGGINGFACE_HUB_CACHE="$HF_HOME/hub"

"$python" - "$fold_dir" "$output_root/proteins_${CORAL_SPLIT}_fold_${CORAL_FOLD}.csv" <<'PY'
import sys
from pathlib import Path
import pandas as pd

fold_dir, output = map(Path, sys.argv[1:])
pairs = pd.concat([pd.read_csv(fold_dir / "train.csv"), pd.read_csv(fold_dir / "val.csv")])
proteins = pairs[["Protein_id", "Prot_seqs"]].drop_duplicates()
if proteins.duplicated("Protein_id").any():
    raise ValueError("one Protein_id maps to multiple sequences in this fold")
proteins.to_csv(output, index=False)
print(f"Prepared {len(proteins)} unique proteins for frozen-state caching.")
PY

cd "$repo"
"$python" scripts/cache_finetuned_protein_embeddings.py \
  --input-csv "$output_root/proteins_${CORAL_SPLIT}_fold_${CORAL_FOLD}.csv" \
  --output "$output" --device cuda --batch-size 4 --max-protein-length 1250
