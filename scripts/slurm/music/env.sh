# Shared settings of the MuSIC jobs. Sourced by every scripts/slurm/music/*.sbatch.
# Override any variable with `sbatch --export=ALL,NAME=value ...`; see README.md.
# The defaults assume the layout of README.md. Typical overrides:
#   MUSIC_ENV        conda env built from envs/music.yml (RNAfold 2.7.2 included)
#   RINALMO_WEIGHTS  rinalmo_giga_pretrained.pt (scripts/download_weights.py --model rinalmo_giga);
#                    only fold/embed need it, scoring and training read the cached embeddings
#   MUSIC_DATA       per-RBP FASTA, annotations and RNA caches, 5,000 windows/class
#   MUSIC_DATA_20K   the same with up to 20,000 windows/class (centre_20k only, see train.sbatch)
REPO="${SLURM_SUBMIT_DIR:-$(git rev-parse --show-toplevel)}"
ROOT="${RNA_BENCHMARK_ROOT:-$HOME/rna_benchmark}"
SCRATCH="${RNA_BENCHMARK_SCRATCH:-$HOME/rna_scratch}"   # for regenerated caches: pass it as MUSIC_DATA
MUSIC_ENV="${MUSIC_ENV:-$ROOT/envs/music}"                  # conda env of envs/music.yml
VIENNARNA_BIN="${VIENNARNA_BIN:-$MUSIC_ENV/bin}"              # directory holding RNAfold 2.7.2
RINALMO_WEIGHTS="${RINALMO_WEIGHTS:-$ROOT/Models/RiNALMo/rinalmo_giga_pretrained.pt}"
PROTEINS="${PROTEINS:-$ROOT/protein_embedding_prott5/prot_t5_xl_uniref50/embeddings}"
RBP_LIST="${RBP_LIST:-$REPO/conf/music/rbps.txt}"
# The preserved cache: FASTA, annotations and the held-out RNA embeddings (see README.md).
# Scoring needs nothing else. Training additionally needs the train/val caches, which are not
# preserved at 5k; point MUSIC_DATA at a regenerated tree (on scratch, say) for that.
MUSIC_DATA="${MUSIC_DATA:-$ROOT/music_cache/music_data/within_species}"
mkdir -p "$REPO/logs"
if ! command -v conda >/dev/null && type module >/dev/null 2>&1; then
  module load "${CONDA_MODULE:-Anaconda3/2024.02-1}"
fi
export PYTHONPATH="$REPO${PYTHONPATH:+:$PYTHONPATH}"
eval "$(conda shell.bash hook)"
conda activate "$MUSIC_ENV"
export PATH="$VIENNARNA_BIN:$PATH" TQDM_DISABLE=1
rbp_of_task() { sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$RBP_LIST"; }
echo "host=$(hostname) job=${SLURM_JOB_ID} commit=$(git -C "$REPO" rev-parse --short HEAD 2>/dev/null) start=$(date)"
