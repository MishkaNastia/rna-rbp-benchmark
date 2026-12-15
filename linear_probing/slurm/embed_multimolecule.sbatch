#!/usr/bin/env bash
# Linear probing, step 2: frozen RNA-FM or RiNALMo-mega embeddings (target and mean vectors) of the site table.
# Usage (from the repo root):  sbatch linear_probing/slurm/embed_multimolecule.sbatch MODEL [--limit N] [--resume] [--batch-size N]
#   MODEL: rna_fm or rinalmo_mega (both run in coral-rna-fm). Defaults: every site, batch size of
#   linear_probing/embed.yaml, output <embedding_dir>/MODEL; a time-out is continued with --resume.
#   Check run (first 2,000 sites, written to <embedding_dir>/debug-2000/MODEL):
#     sbatch --qos=job_debug --time=00:20:00 linear_probing/slurm/embed_multimolecule.sbatch rna_fm --limit 2000
#SBATCH --job-name=rrb-lp-embed-multimolecule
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
MODEL="${1:?MODEL: rna_fm or rinalmo_mega}"
shift

module load Anaconda3
eval "$(conda shell.bash hook)"
conda activate coral-rna-fm
export PYTHONPATH="$W" HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 HF_HUB_DISABLE_PROGRESS_BARS=1 TQDM_DISABLE=1
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"

echo "host=$(hostname) job=${SLURM_JOB_ID} model=$MODEL gpu=${SLURM_JOB_GPUS:-?} commit=$(git rev-parse --short HEAD 2>/dev/null || echo none) start=$(date)"
python linear_probing/scripts/embed.py --model "$MODEL" "$@"
echo "done=$(date)"
