#!/usr/bin/env bash
# Train one joint MuSIC model over the 63 HepG2 RBPs from code/music_201_b, which differs
# from code/music_joint in exactly one thing: the readout of the RNA encoder.
#
# Why this run exists
# -------------------
# code/music_joint scored 0.6809 average AUROC over the 63 RBPs on the held-out split. Its
# encoder ends in `AdaptiveAvgPool1d(1)` (model.py:42), which averages the 201 positions of
# a window into one vector. That is misaligned with how the data is labelled: the label is
# not a property of the window, it is the status of the window's **centre nucleotide** --
# `window=100, length=201` in sequences/L201, and `end-start == 1` for all 50,424 annotated
# sites. After the mean, a motif at the centre and the same motif at position 10 are the
# same number, and the negatives were drawn from the same gene and region type as the
# positives, so their motif composition is similar by construction: the one thing the mean
# preserves is the one thing the negatives were built to match.
#
# `--readout centre` keeps the 201 positions, so the cross-attention matrix becomes
# [B, 201, Lp] instead of [B, 1, Lp] -- every nucleotide queries the protein -- and the
# prediction is read from index L//2, the position the label is about. No parameters are
# added: both readouts are 13.50 M.
#
# The known risk, stated rather than hidden: measured on an untrained model, the CNN's
# receptive field around the centre is only +/-3 positions, so with this readout the CNN
# itself processes 7 nucleotides rather than 201. The 201 nt of context do not vanish --
# RiNALMo is a transformer, so each position's 1280-d vector already encodes the whole
# window -- and Michael's probes reach 0.778 on HNRNPA1 from a single position's vector,
# which is evidence that one contextual vector carries enough. But if that is wrong, this
# readout will score *below* gpool, and the fallback is a concatenated centre+mean readout.
#
# Matched pair
# ------------
# This script takes the readout as READOUT and derives the job name and out-dir from it, so
# the control can be launched as the same script:
#
#   sbatch --export=ALL,READOUT=centre train_201b_staged.sbatch
#   sbatch --export=ALL,READOUT=gpool  train_201b_staged.sbatch
#
# Both then differ only in the readout -- same code, same schedule, same epochs, same data.
# That matters because 0.6809 was not reached by a single run: it was upstream's warmup
# schedule for 49 epochs plus a cosine fine-tune, so comparing a one-shot cosine run against
# it would confound the readout with the schedule. The gpool arm above is the real control.
#
# --scheduler cosine, not upstream's warmup: the warmup multiplies the LR by 8 over the run
# and never decays, and on this data it threw the optimiser out of its own minimum -- the
# *training* loss rose from 0.6286 at epoch 26 to 0.6722 at epoch 38 while train AUC fell
# 0.70 -> 0.61. The fine-tune at LR/10 recovered +0.04 in two epochs. Starting from cosine
# skips that detour.
#
# Everything else is inherited from train_joint_staged.sbatch: node-local staging of the
# 406 GB cache (GPFS starved the first attempt -- GPU idle in 17 of 20 samples, 62 W of
# 450 W), --buffer-blocks 8 and --val-workers 4 to stay under the 90 GB ceiling that killed
# job 24808270, and --requeue with resume from last.pth.
#SBATCH --job-name=rrb-train-201b
#SBATCH --qos=job_gpu_preemptable
#SBATCH --partition=gpu-invest
# h100 rather than the rtx4090 the gpool run used: the attention matrix grows 201x with the
# centre readout, and the QoS allows h100=4, so the matched pair can run side by side.
#SBATCH --gres=gpu:h100:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=90G
#SBATCH --tmp=430G
#SBATCH --time=23:30:00
#SBATCH --requeue
#SBATCH --signal=B:TERM@300
#SBATCH --open-mode=append
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail

READOUT="${READOUT:-centre}"
case "$READOUT" in
  centre|gpool) ;;
  *) echo "ERROR: READOUT must be 'centre' or 'gpool', got '$READOUT'" >&2; exit 1 ;;
esac

V="${MUSIC_WORK:-/storage/research/dbmr_luisierlab/temp/vhohenesche}"
# The code this job runs: this repository, so a clone is self-contained.
REPO="${SLURM_SUBMIT_DIR:-$(git rev-parse --show-toplevel)}"
MUSIC_CODE="${MUSIC_CODE:-$REPO/scripts/vhohenesche/music}"
SHARED="${MUSIC_DATA:-/storage/scratch/dbmr_luisierlab/vhohenesche/music_data/within_species}"
LOCAL="${TMPDIR:?TMPDIR is not set; node-local staging needs it}/music_data/within_species"
RBP_LIST="$V/music_data/rbp_lists/rbps_train63.txt"
EMB="$V/results/prott5_music/embeddings"
OUT="$V/results/music_201_b/joint63_${READOUT}"
# The out-dir guard below keys on this, not on SLURM_JOB_NAME, so the centre arm and the
# gpool arm do not block each other while still refusing to share one out-dir.
GUARD="rrb-201b-${READOUT}"

module purge
module load Anaconda3/2024.02-1
module load CUDA/11.8.0
module load cuDNN/8.7.0.84-CUDA-11.8.0
eval "$(conda shell.bash hook)"
conda activate "$V/envs/music_pretrain"
export TQDM_DISABLE=1

# The guard below matches on the job comment, which #SBATCH cannot set from a variable, so
# it is stamped here. If scontrol refuses, the guard would silently match nothing and let
# two runs share one out-dir, so a failure here is fatal rather than ignored.
scontrol update "jobid=${SLURM_JOB_ID}" "comment=${GUARD}" \
  || { echo "ERROR: could not stamp comment=$GUARD; the out-dir guard would not work" >&2; exit 1; }

echo "host=$(hostname) job=${SLURM_JOB_ID} restarts=${SLURM_RESTART_COUNT:-0} start=$(date)"
echo "readout=$READOUT  out=$OUT"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader
echo "TMPDIR=$TMPDIR"
df -h "$TMPDIR" | tail -1

echo "=== staging cache to node-local disk ==="
stage_start=$(date +%s)
python "$MUSIC_CODE/stage_cache.py" \
  --src "$SHARED" \
  --dst "$LOCAL" \
  --rbp-list "$RBP_LIST" \
  --workers 12
echo "staging took $(( $(date +%s) - stage_start )) s"

# Two jobs training into one --out-dir would interleave writes to last.pth, train.log and
# history.json and corrupt both runs. Staging above is safe to overlap: it only reads the
# shared cache and writes to node-local disk.
echo "=== waiting for any other run with this readout to end ==="
deadline=$(( $(date +%s) + 7200 ))
while :; do
  others=$(squeue --me -h -o "%i %k %T" \
           | awk -v me="${SLURM_JOB_ID}" -v g="${GUARD}" \
                  '$3=="RUNNING" && $2==g && $1!=me {print $1}')
  [ -z "$others" ] && break
  if [ "$(date +%s)" -ge "$deadline" ]; then
    echo "ERROR: still running after 2 h: $others -- refusing to share the out-dir" >&2
    exit 1
  fi
  echo "$(date +%T) waiting on: $(echo $others | tr '\n' ' ')"
  sleep 60
done
echo "no competing run; proceeding"

echo "=== training ==="
cd "$MUSIC_CODE/music"
python train_joint.py \
  --data-root "$LOCAL" \
  --dataset-id "$SHARED" \
  --rbp-list "$RBP_LIST" \
  --embedding-dir "$EMB" \
  --out-dir "$OUT" \
  --readout "$READOUT" \
  --scheduler cosine \
  --batch-size 64 \
  --num-epochs 50 \
  --workers "${SLURM_CPUS_PER_TASK:-4}" \
  --buffer-blocks 8 \
  --val-workers 4 \
  "$@"

echo "done=$(date)"
