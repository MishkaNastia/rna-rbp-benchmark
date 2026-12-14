#!/usr/bin/env bash
# Per-residue ProtT5-XL-UniRef50 embeddings (MuSIC format) for the 111 RBPs.
# Submit with:  sbatch /storage/research/dbmr_luisierlab/temp/vhohenesche/code/embed_prott5_music.sbatch
#SBATCH --job-name=prott5-music
#SBATCH --partition=gpu
#SBATCH --gres=gpu:rtx4090:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=/storage/research/dbmr_luisierlab/temp/vhohenesche/logs/%x-%j.out
#SBATCH --error=/storage/research/dbmr_luisierlab/temp/vhohenesche/logs/%x-%j.err
# Check account/QoS for GPU jobs on UBELIX (Isaac's CPU job used
# --account=gratis --qos=job_gratis); add the right lines here if needed.

set -euo pipefail

vh=/storage/research/dbmr_luisierlab/temp/vhohenesche
venv=$vh/envs/prott5

# One-time environment, created inside temp/vhohenesche only
if [ ! -x "$venv/bin/python" ]; then
    python3.12 -m venv "$venv"
    "$venv/bin/pip" install --upgrade pip
    "$venv/bin/pip" install -r "$vh/code/requirements_prott5.txt"
fi

export HF_HOME=$vh/.cache/huggingface   # never write to the shared ~/.cache
"$venv/bin/python" "$vh/code/embed_prott5_music.py"
