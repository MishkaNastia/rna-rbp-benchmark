"""Crash-safe checkpointing, so a run survives SLURM's wall clock.

Every GPU partition on UBELIX is capped at ``1-00:00:00`` (``sinfo`` MaxTime on ``gpu``
and ``gpu-invest`` alike; only CPU ``epyc2`` goes to 4 days). A joint run over 63 RBPs is
estimated well past that, so it *has* to be able to stop and continue. The project's own
conventions already require it: "Jobs can be killed and requeued, so scripts must resume
from cfg.paths.checkpoint_dir and stay short."

This is not a way around the limit. The limit exists so no single job holds a GPU
indefinitely, and a run split into chunks releases the GPU at every boundary and
re-enters the queue on equal terms -- which is more yielding than one long job, not less.

Two things make the difference between a checkpoint that works and one that only looks
like it does:

**The write is atomic.** ``torch.save`` straight onto ``last.pth`` can be interrupted
half-way -- which is exactly what a wall-clock kill or a preemption does -- leaving a
truncated file that fails to load, so the run resumes from nothing. We write a sibling
temporary file, flush it to disk, then ``os.replace`` it onto the real name; ``replace``
is atomic within a filesystem, so the old checkpoint stays valid until the new one is
complete.

**Resuming is refused when the experiment changed.** The checkpoint carries a fingerprint
of the settings that define the run (the RBP list, the data, the optimiser, the seed). If
any differ, continuing would silently blend two experiments, so it raises instead. Change
``--out-dir`` to start a new run, which is also what keeps the old one readable.

What is saved is everything the loop needs to be indistinguishable from one that never
stopped: the model, **the optimiser moments** (Adam without them restarts blind), the
scheduler's position in the warm-up, the best score and its epoch (so early stopping
keeps counting from the right place), the history, and the RNG states (so the shuffling
does not repeat the same epoch order).
"""

from __future__ import annotations

import hashlib
import json
import logging
import os
from pathlib import Path
from typing import Any

import torch

LOG = logging.getLogger(__name__)

#: Settings that must match for a resume to be legitimate.
FINGERPRINT_KEYS = (
    # Read from ``args.dataset_id`` (see FINGERPRINT_SOURCE), not ``args.data_root``: the
    # two differ once the cache is staged to node-local disk, where the same windows live
    # at $TMPDIR/music_data/within_species instead of on GPFS, and a run must resume
    # across that move. The payload key keeps its original name so the hash of an
    # unstaged run is unchanged and checkpoints written before this option existed stay
    # resumable.
    "data_root",
    "rbp_list",
    "embedding_dir",
    "species",
    "pretrain_rna_model",
    "batch_size",
    "learn_rate",
    "weight_decay",
    "pos_weight",
    "num_epochs",
    "seed",
    "shuffle_rbp_embeddings",
    # The readout changes what the network is, not how it is run: resuming a gpool
    # checkpoint into a centre run would load weights for a different graph.
    "readout",
    # Precision is part of the experiment, not a runtime detail: resuming a bf16 run in
    # float32 would give one set of weights two different numerical histories.
    "amp",
    # The reading strategy changes the order samples arrive in, so a run that switches
    # mid-way is two experiments sharing one set of weights.
    "row_shuffle",
    # Same argument as row_shuffle: the shuffle-buffer depth sets how far apart two
    # windows in one batch can be, so changing it changes the sequence the optimiser
    # sees. Including it means the staged run (8 blocks) will not resume job 24808270's
    # checkpoint (64 blocks) and starts from epoch 0 instead -- 25 minutes thrown away to
    # keep one run from having two different reading strategies in its history.
    "buffer_blocks",
    # The LR schedule and the weights a run starts from both define what experiment it is:
    # a cosine fine-tune seeded from epoch 26 is not the warmup run that produced it, and
    # resuming one from the other's checkpoint would silently merge two experiments.
    # Adding these keys changes the hash of every run, so the completed job 24819970's
    # checkpoint is no longer resumable -- acceptable, it finished.
    "scheduler",
    "init_weights",
)


#: Payload key -> the argument it is read from, where the two differ. Keeping the payload
#: key stable is what makes a fingerprint comparable across code versions.
FINGERPRINT_SOURCE = {"data_root": "dataset_id"}


def fingerprint(args: Any, rbps: list[str]) -> str:
    """A short hash of the settings that define this experiment.

    Includes the resolved RBP list, not just the path to it, because editing that file
    changes the experiment while leaving the path identical.
    """
    payload = {k: str(getattr(args, FINGERPRINT_SOURCE.get(k, k), None)) for k in FINGERPRINT_KEYS}
    payload["rbps"] = rbps
    blob = json.dumps(payload, sort_keys=True).encode()
    return hashlib.sha256(blob).hexdigest()[:16]


def save_checkpoint(path: Path, state: dict) -> None:
    """Write ``state`` to ``path`` atomically.

    The temporary file is a sibling of ``path`` so that ``os.replace`` stays within one
    filesystem, where it is atomic. ``flush`` + ``fsync`` before the rename make sure the
    bytes are on disk and not only in the page cache, which matters because the process
    may be killed immediately afterwards.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "wb") as fh:
        torch.save(state, fh)
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, path)


def load_checkpoint(path: Path, expected_fingerprint: str) -> dict | None:
    """Load ``path``, or return ``None`` if there is nothing usable to resume from.

    A missing file is the normal first-run case and is not an error. A corrupt file is
    also tolerated: it means the process died mid-write before the atomic rename could
    protect us, and the right move is to start the run over rather than abort the job.

    Raises
    ------
    ValueError
        If the checkpoint is readable but belongs to a different experiment. This is not
        tolerated, because resuming would mix two runs into one set of weights.
    """
    if not path.exists():
        return None
    try:
        state = torch.load(path, map_location="cpu")
    except Exception as exc:  # noqa: BLE001 -- truncated or unreadable: any failure here
        # must leave the run startable from scratch rather than propagate.
        LOG.warning("%s is unreadable (%s); starting from scratch", path.name, exc)
        return None

    found = state.get("fingerprint")
    if found != expected_fingerprint:
        raise ValueError(
            f"{path} was written by a different experiment "
            f"(fingerprint {found} != {expected_fingerprint}). "
            f"Point --out-dir somewhere new instead of resuming into this one."
        )
    LOG.info("resuming from %s at end of epoch %d", path.name, state["epoch"])
    return state


def rng_state() -> dict:
    """The RNG states that affect training order, for an exact continuation."""
    state = {"cpu": torch.get_rng_state()}
    if torch.cuda.is_available():
        state["cuda"] = torch.cuda.get_rng_state_all()
    return state


def set_rng_state(state: dict | None) -> None:
    """Restore what :func:`rng_state` saved, tolerating a checkpoint without it."""
    if not state:
        return
    torch.set_rng_state(state["cpu"].cpu() if hasattr(state["cpu"], "cpu") else state["cpu"])
    if "cuda" in state and torch.cuda.is_available():
        try:
            torch.cuda.set_rng_state_all(state["cuda"])
        except Exception as exc:  # noqa: BLE001 -- a different GPU count than the previous
            # chunk must not abort a resume; losing RNG state only costs reproducibility.
            LOG.warning("could not restore CUDA RNG state (%s); continuing", exc)
