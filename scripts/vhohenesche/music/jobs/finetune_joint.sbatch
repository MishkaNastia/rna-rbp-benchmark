#!/usr/bin/env bash
# Train one joint MuSIC model over the 63 HepG2 RBPs, reading the feature cache from
# node-local NVMe instead of GPFS.
#
# Why this variant exists
# -----------------------
# Job 24808270 ran this model straight off shared storage and was starved, not compute
# bound. Measured on gnode39 while it trained: GPU idle in 17 of 20 samples, 62 W of a
# 450 W budget, the 16 dataloader workers at 4% CPU with two blocked in GPFS
# (`cxiWaitEventWait`). One sequential GPFS stream gives 162 MB/s, the job sustained about
# 266 MB/s, and at 515 KB per window that capped the loop near 500 windows/s: epoch 1 took
# 1523 s against the 761 s predicted by a benchmark that had been measured on a quieter
# filesystem. A faster card would not have helped, and in any case none was available --
# all 142 GPUs on the cluster were allocated, the H100/H200 nodes by other labs' investor
# QoS with up to 2d23h left, which no amount of paygo budget outranks.
#
# Every GPU node has 1.7 TB of local NVMe and the cache is 406 GB, so it is copied once at
# job start (stage_cache.py, idempotent and verified) and read locally from then on.
#
# The chunked-run machinery is unchanged from train_joint.sbatch:
#   --requeue / --open-mode=append / --signal=B:TERM@300, and train_joint.py resumes from
#   `last.pth`. Staging is re-run on every chunk: it skips files already present, so a
#   requeue onto the same node costs seconds, and onto a fresh node costs one copy.
#
# Memory: job 24808270 did not merely run slowly, it was OUT_OF_MEMORY killed at 14:56
# during epoch 2, at the 90 GB ceiling. The benchmark had not caught it because it built
# only the training loader, while the real run builds two, each with its own pool of
# persistent workers:
#
#   training buffers   16 workers x 64 blocks x 64 windows x 515 KB   33.8 GB
#   worker processes   32 of them (16 train + 16 val) x ~1.3 GB RSS   ~42 GB
#   prefetch queues    32 x 2 x 64 x 515 KB                            2.1 GB
#   parent + pinned                                                    ~5 GB
#                                                                    -------
#                                                                     ~83 GB of 90
#
# Both fixes below follow from the data now being local. The 64-block buffer existed only
# to make reads contiguous on a filesystem where random reads cost 22.6 rows/s against
# 184.3 in blocks of 64; on NVMe that gap closes, so --buffer-blocks 8 (264 MB a worker,
# 4.2 GB in all) is enough, and --val-workers 4 drops 12 resident processes that were
# sweeping 157,500 windows once an epoch. New estimate: ~37 GB of 90.
#
# --dataset-id pins the resume fingerprint to the *shared* path even though --data-root is
# local, so a requeue onto a different node, where $TMPDIR differs, resumes its own
# checkpoint instead of refusing it as a different experiment. It does NOT resume job
# 24808270: --buffer-blocks is part of the fingerprint, so this run starts at epoch 0.
#
# Usage:  sbatch train_joint_staged.sbatch [extra args for train_joint.py]
#   e.g.  sbatch train_joint_staged.sbatch --shuffle-rbp-embeddings 0   # identity control
#         sbatch --gres=gpu:h100:1 train_joint_staged.sbatch            # when one frees up
#SBATCH --job-name=rrb-finetune-music
#SBATCH --qos=job_gpu_preemptable
#SBATCH --partition=gpu-invest
# Any of these cards is fine now that the data is local; rtx4090 is the one with real
# availability, and the QoS allows h100=4, h200=4, a100=1, rtx4090=4.
#SBATCH --gres=gpu:rtx4090:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=90G
# 1.7 TB of local scratch exists on every GPU node, but it is shared between the jobs on
# that node, so the 406 GB this one needs is requested explicitly rather than assumed.
#SBATCH --tmp=430G
#SBATCH --time=06:00:00
#SBATCH --requeue
#SBATCH --signal=B:TERM@300
#SBATCH --open-mode=append
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail
V="${MUSIC_WORK:-/storage/research/dbmr_luisierlab/temp/vhohenesche}"
# The code this job runs: this repository, so a clone is self-contained.
REPO="${SLURM_SUBMIT_DIR:-$(git rev-parse --show-toplevel)}"
MUSIC_CODE="${MUSIC_CODE:-$REPO/scripts/vhohenesche/music}"
SHARED="${MUSIC_DATA:-/storage/scratch/dbmr_luisierlab/vhohenesche/music_data/within_species}"
LOCAL="${TMPDIR:?TMPDIR is not set; node-local staging needs it}/music_data/within_species"
RBP_LIST="$V/music_data/rbp_lists/rbps_train63.txt"
EMB="$V/results/prott5_music/embeddings"
OUT="$V/results/music_joint/joint63_finetune"

module purge
module load Anaconda3/2024.02-1
module load CUDA/11.8.0
module load cuDNN/8.7.0.84-CUDA-11.8.0
eval "$(conda shell.bash hook)"
conda activate "$V/envs/music_pretrain"
export TQDM_DISABLE=1

echo "host=$(hostname) job=${SLURM_JOB_ID} restarts=${SLURM_RESTART_COUNT:-0} start=$(date)"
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
# history.json and silently corrupt the run. The unstaged job 24808270 writes to the same
# directory, so this one refuses to start training until no other training job of mine is
# left. Staging above is safe to overlap: it only reads the shared cache and writes to
# node-local disk. The wait is bounded so the job cannot sit on a GPU forever.
echo "=== waiting for any other training job to end ==="
deadline=$(( $(date +%s) + 7200 ))
while :; do
  others=$(squeue --me -h -o "%i %j %T" \
           | awk -v me="${SLURM_JOB_ID}" -v nm="${SLURM_JOB_NAME}" \
                  '$3=="RUNNING" && $2==nm && $1!=me {print $1}')
  [ -z "$others" ] && break
  if [ "$(date +%s)" -ge "$deadline" ]; then
    echo "ERROR: still running after 2 h: $others -- refusing to share the out-dir" >&2
    exit 1
  fi
  echo "$(date +%T) waiting on: $(echo $others | tr '\n' ' ')"
  sleep 60
done
echo "no other training job running; proceeding"

echo "=== training ==="
cd "$MUSIC_CODE/music"
python train_joint.py \
  --data-root "$LOCAL" \
  --dataset-id "$SHARED" \
  --rbp-list "$RBP_LIST" \
  --embedding-dir "$EMB" \
  --out-dir "$OUT" \
  --batch-size 64 \
  --num-epochs 12 \
  --workers "${SLURM_CPUS_PER_TASK:-4}" \
  --buffer-blocks 8 \
  --val-workers 4 \
  --learn-rate 1e-4 \
  --scheduler cosine \
  --early-stopping 12 \
  --init-weights "$V/results/music_joint/joint63/model_best.pth" \
  # Explicit: these jobs predate --readout, whose default is now `centre`. The
  # checkpoints they build and read are gpool ones, and load_state_dict would
  # fail on a different graph. Overridable, since "$@" comes after.
  --readout gpool \
  "$@"

echo "done=$(date)"
