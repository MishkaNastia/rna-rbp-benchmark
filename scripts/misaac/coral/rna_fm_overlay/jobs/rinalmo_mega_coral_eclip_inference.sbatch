#!/usr/bin/env bash
# Score all prepared 1001-nt eCLIP test Parquets with frozen RiNALMo Mega CORAL.
# This is separate from the RNA-FM inference outputs and original CORAL code.
#SBATCH --job-name=rinalmo-eclip
#SBATCH --account=gratis
#SBATCH --partition=gpu
#SBATCH --qos=job_gpu_preemptable
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --gres=gpu:rtx4090:1
#SBATCH --array=0-97%3
#SBATCH --time=12:00:00
#SBATCH --output=%x-%A_%a.out
#SBATCH --error=%x-%A_%a.err

set -euo pipefail
workspace=${CORAL_WORKSPACE:-${SLURM_SUBMIT_DIR:?}}
state_root=${CORAL_STATE_ROOT:-"$workspace/coral-state"}
repo=${CORAL_REPO:-"$workspace/coral"}
python="$workspace/.conda/envs/coral-rna-fm/bin/python"
root=${SEQUENCES_DIR:?Set SEQUENCES_DIR}/L1001
protein_fasta=${RBP_FASTA:?Set RBP_FASTA}
# eCLIP RBPs are gene-symbol keyed; use CORAL's all-RBP frozen ESM-2 state cache.
# It is the same cache successfully used by the RNA-FM eCLIP inference job.
protein_cache=$state_root/protein_embedding/coral_finetuned_esm2_states.pt
weights=${CHECKPOINT_ROOT:-$state_root/results}/frozen_rinalmo_mega_coral/componentwise_splits_60_80/fold_256/epoch-4.pt
output=$state_root/results/frozen_rinalmo_mega_coral_eclip_l1001_test
export HF_HOME="$workspace/.cache/huggingface"
export HUGGINGFACE_HUB_CACHE="$HF_HOME/hub"
mapfile -t rbps < <(find "$root" -mindepth 1 -maxdepth 1 -type d -printf '%f\n' | sort)
[[ ${#rbps[@]} -eq 98 ]] || { echo "Expected 98 RBP directories, found ${#rbps[@]}" >&2; exit 1; }
rbp=${rbps[$SLURM_ARRAY_TASK_ID]}
cd "$repo"
"$python" scripts/predict_rna_fm_eclip.py --rna-backbone rinalmo-mega \
  --parquet "$root/$rbp/test.parquet" --rbp "$rbp" \
  --protein-fasta "$protein_fasta" --protein-embedding-cache "$protein_cache" \
  --weights "$weights" --output "$output/$rbp/scores.parquet" --device cuda
