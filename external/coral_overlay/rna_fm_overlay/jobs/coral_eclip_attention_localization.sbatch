#!/usr/bin/env bash
# Evaluate whether final-layer CORAL protein->RNA attention localizes eCLIP sites.
#SBATCH --job-name=coral-attn-loc
#SBATCH --account=gratis
#SBATCH --partition=epyc2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err

set -euo pipefail
workspace=${CORAL_WORKSPACE:-${SLURM_SUBMIT_DIR:?}}
state_root=${CORAL_STATE_ROOT:-"$workspace/coral-state"}
repo=${CORAL_REPO:-"$workspace/coral"}
python="$workspace/.conda/envs/coral/bin/python"
results=$state_root/results/eclip_l201_test_attention_profiles
output=$state_root/results/eclip_l201_attention_localization

[[ -x "$python" ]] || { echo "Missing CORAL environment: $python" >&2; exit 1; }
[[ -d "$results" ]] || { echo "Missing attention profiles: $results" >&2; exit 1; }
export HF_HOME="$workspace/.cache/huggingface"
export HUGGINGFACE_HUB_CACHE="$HF_HOME/hub"
export MPLBACKEND=Agg
cd "$repo"
"$python" scripts/analyze_attention_site_localization.py \
  --results-dir "$results" \
  --output-dir "$output" \
  --rna-encoder "$repo/DNABERT-2-117M" \
  --batch-size 512 \
  --calibration-bins 10
