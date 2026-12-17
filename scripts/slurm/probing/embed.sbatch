#!/usr/bin/env bash
# Linear probing, step 2: frozen target-nucleotide embeddings of one RNA encoder of the site table.
# Usage (from the repo root):  sbatch scripts/slurm/probing/embed.sbatch MODEL [--limit N] [--resume] [--batch-size N]
#   MODEL: dnabert2, rna_fm, rinalmo_mega or hydra_rna. Defaults: every site, batch size of
#   conf/probing/embed.yaml, output <embedding_dir>/MODEL; a time-out is continued with --resume.
#   Check run (first 2,000 sites, written to <embedding_dir>/debug-2000/MODEL):
#     sbatch --qos=job_debug --time=00:20:00 scripts/slurm/probing/embed.sbatch rna_fm --limit 2000
#SBATCH --job-name=rrb-lp-embed
#SBATCH --gres=gpu:rtx4090:1   # the cluster requires a GPU type; override with sbatch --gres=
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail
W="${SLURM_SUBMIT_DIR}"
cd "$W"
MODEL="${1:?MODEL: dnabert2, rna_fm, rinalmo_mega or hydra_rna}"
shift
case "$MODEL" in  # each encoder needs its own conda environment (README.md, "Installation and setup")
  dnabert2) ENV=coral ;;
  rna_fm | rinalmo_mega) ENV=coral-rna-fm ;;
  hydra_rna) ENV=coral-hydra-rna ;;
  *) echo "unknown MODEL '$MODEL': dnabert2, rna_fm, rinalmo_mega or hydra_rna" >&2; exit 2 ;;
esac

command -v conda >/dev/null || module load "${CONDA_MODULE:-Anaconda3}"
eval "$(conda shell.bash hook)"
conda activate "$ENV"
export PYTHONPATH="$W" HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 HF_HUB_DISABLE_PROGRESS_BARS=1 TQDM_DISABLE=1
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"

echo "host=$(hostname) job=${SLURM_JOB_ID} model=$MODEL gpu=${SLURM_JOB_GPUS:-?} commit=$(git rev-parse --short HEAD 2>/dev/null || echo none) start=$(date)"
python scripts/probing/embed.py --model "$MODEL" "$@"
echo "done=$(date)"
