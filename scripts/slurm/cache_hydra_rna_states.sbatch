#!/usr/bin/env bash
# Encode every unique RNA of one CORAL fold with the frozen HydraRNA and save the states.
# Usage (from the repo root):  sbatch scripts/slurm/cache_hydra_rna_states.sbatch [extra arguments...]
#   defaults: fold 256, full length, --resume (an already finished cache is left alone), rtx4090.
#   Run verify_hydra_rna.sbatch first; the cache is ~13 GB of float16.
#SBATCH --job-name=rrb-hydra-rna-cache
#SBATCH --gres=gpu:rtx4090:1   # the cluster requires a GPU type; override with sbatch --gres=
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail
W="${SLURM_SUBMIT_DIR}"
cd "$W"

command -v conda >/dev/null || module load "${CONDA_MODULE:-Anaconda3}"
eval "$(conda shell.bash hook)"

# The HydraRNA environment cannot read our Hydra configs (that is why it is separate), so the
# paths are resolved here, in ours, and passed as arguments.
conda activate coral-rna-fm
read -r CHECKPOINT DICT_DIR FOLD_DIR OUT MAX_LENGTH <<<"$(python -c "
from src.config import load_config
cfg = load_config('coral_hydra_rna')
print(cfg.model.checkpoint, cfg.model.dictionary, cfg.fold.dir, cfg.rna.states, cfg.rna.max_length)
")"
conda deactivate

conda activate coral-hydra-rna
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
echo "host=$(hostname) job=${SLURM_JOB_ID} gpu=${SLURM_JOB_GPUS:-?} commit=$(git rev-parse --short HEAD 2>/dev/null || echo none) start=$(date)"
echo "out=$OUT"
python scripts/hydrarna/cache_hydra_rna_states.py \
  --checkpoint "$CHECKPOINT" \
  --dict-dir "$DICT_DIR" \
  --fold-dir "$FOLD_DIR" \
  --out "$OUT" \
  --max-length "$MAX_LENGTH" \
  --resume \
  "$@"
echo "done=$(date)"
