#!/usr/bin/env bash
# Check HydraRNA before caching anything with it: dimensions, limits, numerical health, memory.
# Usage (from the repo root):  sbatch scripts/slurm/verify_hydra_rna.sbatch [extra arguments...]
#   defaults: the smallest GPU (rtx4090) and 20 minutes; run after install_hydra_rna_env.sbatch.
#SBATCH --job-name=rrb-hydra-rna-verify
#SBATCH --gres=gpu:rtx4090:1   # the cluster requires a GPU type; override with sbatch --gres=
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=00:20:00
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
read -r CHECKPOINT DICT_DIR FOLD_DIR <<<"$(python -c "
from src.config import load_config
cfg = load_config('coral_hydra_rna')
print(cfg.model.checkpoint, cfg.model.dictionary,
      f'{cfg.paths.models.coral.datasets}/componentwise_splits_60_80/fold_256')
")"
conda deactivate

conda activate coral-hydra-rna
echo "host=$(hostname) job=${SLURM_JOB_ID} gpu=${SLURM_JOB_GPUS:-?} commit=$(git rev-parse --short HEAD 2>/dev/null || echo none) start=$(date)"
python scripts/hydrarna/verify_hydra_rna.py \
  --checkpoint "$CHECKPOINT" \
  --dict-dir "$DICT_DIR" \
  --fold-dir "$FOLD_DIR" \
  "$@"
echo "done=$(date)"
