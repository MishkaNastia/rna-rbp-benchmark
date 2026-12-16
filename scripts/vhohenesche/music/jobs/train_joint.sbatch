#!/usr/bin/env bash
# Train one joint MuSIC model over the 63 HepG2 RBPs.
#
# Every GPU partition on UBELIX caps a job at 1 day (`sinfo` MaxTime is 1-00:00:00 on
# `gpu` and `gpu-invest` alike; only CPU `epyc2` reaches 4 days), while this run is
# estimated well past that. So the job is built to stop and continue:
#
#   --requeue          SLURM puts the job back in the queue when it is killed, whether by
#                      the wall clock or by preemption, and it restarts with the same id.
#   --open-mode=append so a requeued chunk adds to the log instead of erasing it.
#   --signal=B:TERM@300  asks for SIGTERM 5 minutes before the wall, which lets the
#                      current epoch's checkpoint finish rather than being cut mid-write.
#
# train_joint.py resumes from `last.pth` in --out-dir by default, so each chunk picks up at
# the epoch the previous one finished. This is not a way around the limit: the point of the
# cap is that no job holds a GPU indefinitely, and a chunked run releases the GPU at every
# boundary and re-enters the queue on equal terms. The project conventions require it:
# "Jobs can be killed and requeued, so scripts must resume ... and stay short."
#
# Usage:  sbatch train_joint.sbatch [extra args for train_joint.py]
#   e.g.  sbatch train_joint.sbatch --shuffle-rbp-embeddings 0   # the identity control
#SBATCH --job-name=rrb-train-music-joint
#SBATCH --qos=job_gpu_preemptable
#SBATCH --partition=gpu-invest
# rtx4090, which is what the 10.1 min/epoch figure was measured on, so the committed
# config matches the measurement. H100 would very likely be faster, but every h100 job
# submitted here sat in PENDING with "ReqNodeNotAvail, May be reserved for other job",
# and an unobtainable card is slower than an available one. The QoS allows h100=4,
# h200=4, a100=1, rtx4090=4 (31 GPUs in all), so when H100 nodes free up this can be
# overridden on the command line:  sbatch --gres=gpu:h100:1 train_joint.sbatch
# Peak VRAM at batch 256 was 16.2 GB, inside the 4090's 24 GB.
#SBATCH --gres=gpu:rtx4090:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
# 16 CPUs and 90 GB is the ceiling per H100 on this cluster: asking for more is rejected
# outright ("Requested resources exceed available resources per h100 GPU"). Worth taking
# all of it, because DataLoader workers are what feed the GPU.
#SBATCH --cpus-per-task=16
#SBATCH --mem=90G
#SBATCH --time=23:30:00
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
DATA="${MUSIC_DATA:-/storage/scratch/dbmr_luisierlab/vhohenesche/music_data/within_species}"
RBP_LIST="$V/music_data/rbp_lists/rbps_train63.txt"
EMB="$V/results/prott5_music/embeddings"
OUT="$V/results/music_joint/joint63"

module purge
module load Anaconda3/2024.02-1
module load CUDA/11.8.0
module load cuDNN/8.7.0.84-CUDA-11.8.0
eval "$(conda shell.bash hook)"
conda activate "$V/envs/music_pretrain"
export TQDM_DISABLE=1

echo "host=$(hostname) job=${SLURM_JOB_ID} restarts=${SLURM_RESTART_COUNT:-0} start=$(date)"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader

cd "$MUSIC_CODE/music"
python train_joint.py \
  --data-root "$DATA" \
  --rbp-list "$RBP_LIST" \
  --embedding-dir "$EMB" \
  --out-dir "$OUT" \
  --batch-size 64 \
  --num-epochs 200 \
  --workers "${SLURM_CPUS_PER_TASK:-4}" \
  # Explicit: these jobs predate --readout, whose default is now `centre`. The
  # checkpoints they build and read are gpool ones, and load_state_dict would
  # fail on a different graph. Overridable, since "$@" comes after.
  --readout gpool \
  "$@"

echo "done=$(date)"
