#!/usr/bin/env bash
# Embed the RBP proteins with ProtT5-XL-UniRef50, per residue, in the format MuSIC expects.
# Usage (from the repo root):  sbatch scripts/slurm/embed_prott5.sbatch [hydra overrides...]
#   defaults: conf/embedding/prott5.yaml; e.g. ... embedding.output_dir=/some/other/dir
#   outputs:  embedding.output_dir (one <p_id>_protein_features.npz per protein,
#             rbp_sequences.tsv, embedding_metadata.csv, run.json); a protein already
#             embedded is skipped unless embedding.resume=false
#SBATCH --job-name=rrb-embed-prott5
#SBATCH --account=gratis
#SBATCH --partition=gpu
#SBATCH --gres=gpu:rtx4090:1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=00:30:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# Sizing: 111 proteins, at most 1022 residues each. ProtT5-XL in float32 is ~11 GB of
# weights, so the 24 GB rtx4090 is the smallest card that fits; host memory has to hold
# the checkpoint while it loads, hence 48G. Loading dominates the runtime (a protein takes
# well under a second), so 30 min covers a cold start with room to spare.

set -euo pipefail
W="${SLURM_SUBMIT_DIR}"
cd "$W"

# The project environment is the pixi env (pixi.toml, pixi.lock); there is no conda env
# rna-rbp-benchmark yet (see docs/HANDOFF.md, Open questions). The gpu environment adds
# PyTorch, transformers and sentencepiece. Activation scripts read unset variables, so
# nounset is off while activating.
set +u
eval "$("${PIXI:-$HOME/.pixi/bin/pixi}" shell-hook --frozen --manifest-path "$W/pixi.toml" --environment gpu)"
set -u

echo "host=$(hostname) job=${SLURM_JOB_ID} gpu=${CUDA_VISIBLE_DEVICES:-none} commit=$(git rev-parse --short HEAD 2>/dev/null || echo none) python=$(command -v python) start=$(date)"
python -m src.embedding.prott5 \
  "+embedding=prott5" \
  "hydra.run.dir=$W/outputs/slurm/${SLURM_JOB_NAME}-${SLURM_JOB_ID}" \
  "$@"
echo "done=$(date)"
