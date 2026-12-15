#!/usr/bin/env bash
# Linear probing, step 2: frozen HydraRNA embeddings (target and mean vectors) of the site table.
# Usage (from the repo root):  sbatch linear_probing/slurm/embed_hydra_rna.sbatch [--limit N] [--resume] [--batch-size N]
#   Defaults: every site, batch size of linear_probing/embed.yaml, output <embedding_dir>/hydra_rna;
#   a time-out is continued with --resume.
#   Check run (first 2,000 sites, written to <embedding_dir>/debug-2000/hydra_rna):
#     sbatch --qos=job_debug --time=00:20:00 linear_probing/slurm/embed_hydra_rna.sbatch --limit 2000
#SBATCH --job-name=rrb-lp-embed-hydra-rna
#SBATCH --account=gratis
#SBATCH --partition=gpu
#SBATCH --gres=gpu:rtx4090:1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail
W="${SLURM_SUBMIT_DIR}"
cd "$W"

module load Anaconda3
eval "$(conda shell.bash hook)"
conda activate coral-hydra-rna
export PYTHONPATH="$W" HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 HF_HUB_DISABLE_PROGRESS_BARS=1 TQDM_DISABLE=1
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"

echo "host=$(hostname) job=${SLURM_JOB_ID} model=hydra_rna gpu=${SLURM_JOB_GPUS:-?} commit=$(git rev-parse --short HEAD 2>/dev/null || echo none) start=$(date)"
python linear_probing/scripts/embed.py --model hydra_rna "$@"
echo "done=$(date)"
