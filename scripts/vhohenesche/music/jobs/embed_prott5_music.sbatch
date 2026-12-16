#!/usr/bin/env bash
# Per-residue ProtT5-XL-UniRef50 embeddings (MuSIC format) for the 111 RBPs.
#
# Needs an environment with `transformers` (the training env music_pretrain has
# none): a venv at $V/envs/prott5 with transformers, torch and sentencepiece.
# Build it once by hand -- an sbatch file carries no setup logic:
#   python3.12 -m venv $V/envs/prott5
#   $V/envs/prott5/bin/pip install torch transformers sentencepiece protobuf
# That venv is no longer on disk (the embeddings it produced are kept, in
# projects/rna_benchmark/protein_embedding_prott5/); rebuild it to rerun this.
#
# Usage:  sbatch scripts/vhohenesche/music/jobs/embed_prott5_music.sbatch [extra args]
#   defaults: --model projects/rna_benchmark/protein_embedding_prott5/model/prot_t5_xl_uniref50
#SBATCH --job-name=rrb-embed-prott5
#SBATCH --account=gratis
#SBATCH --partition=gpu
#SBATCH --gres=gpu:rtx4090:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail

echo "host=$(hostname)  job=${SLURM_JOB_ID:-none}  commit=$(git rev-parse --short HEAD)"
start=$(date)
echo "start=$start"

V=/storage/research/dbmr_luisierlab/temp/vhohenesche
VENV="$V/envs/prott5"
export HF_HOME="$V/.cache/huggingface"   # never write to the shared ~/.cache

"$VENV/bin/python" scripts/vhohenesche/music/embed_prott5_music.py "$@"

echo "done=$(date)  (start=$start)"
