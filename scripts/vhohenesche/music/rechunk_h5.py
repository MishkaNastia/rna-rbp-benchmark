"""Rewrite one RBP's cached h5 files with one window per chunk.

The cache was first written with ``chunks=(64, 201, 1282)`` -- 31.5 MB. That suits the
sequential write but not the shuffled read that training does: a chunk is HDF5's I/O unit,
so fetching a single 503 KB window made it handle the whole 31.5 MB chunk. The epoch was
I/O-bound as a result, and visibly so: throughput scaled with the number of DataLoader
workers and was completely indifferent to batch size (98 / 170 / 348 windows/s at 4 / 8 /
16 workers, unchanged from batch 64 to 256), while an H100 NVL sat at 7.8 of its 95 GB.

Measured on one file: 25.6 random rows/s with a cold cache, and 173 against 1106 rows/s
comparing the old and new layouts warm -- 6.4x. One thread on the new layout already beats
the 348 windows/s that sixteen workers managed on the old one.

Rechunking avoids re-running RiNALMo: the embeddings are correct, only their arrangement
on disk is wrong. It is pure sequential I/O at ~890 MB/s, needs no GPU, and the 63 RBPs are
independent, so the array does them at once.

Each file is written to a temporary name and moved into place only once complete, so an
interrupted task leaves the original intact rather than a half-written cache. A file that
already has the target chunk shape is skipped, which makes the job safe to re-run.
"""

from __future__ import annotations

import argparse
import logging
import os
import time
from pathlib import Path

import h5py
import numpy as np

LOG = logging.getLogger("rechunk")

#: Rows copied per read. Large enough that the read stays sequential and cheap.
COPY_ROWS = 64


def rechunk_file(path: Path, dry_run: bool = False) -> tuple[bool, float]:
    """Rewrite ``path`` with one window per chunk; returns (changed, seconds)."""
    with h5py.File(path, "r") as f:
        d = f["combined_features"]
        target = (1,) + tuple(d.shape[1:])
        if d.chunks == target:
            return False, 0.0
        n, dtype, chunks = d.shape[0], d.dtype, d.chunks

    LOG.info(
        "%s: %s -> %s, %d rows, %.2f GB", path.name, chunks, target, n, path.stat().st_size / 2**30
    )
    if dry_run:
        return True, 0.0

    tmp = path.with_name(path.name + ".rechunk.tmp")
    t0 = time.time()
    try:
        with h5py.File(path, "r") as fi, h5py.File(tmp, "w") as fo:
            d = fi["combined_features"]
            o = fo.create_dataset("combined_features", shape=d.shape, dtype=dtype, chunks=target)
            for s in range(0, n, COPY_ROWS):
                o[s : s + COPY_ROWS] = d[s : s + COPY_ROWS]
            for extra in fi:
                if extra != "combined_features":
                    fo.create_dataset(extra, data=fi[extra][:])
        # Verify before replacing: a silently truncated copy would be worse than no copy.
        with h5py.File(tmp, "r") as fo, h5py.File(path, "r") as fi:
            if fo["combined_features"].shape != fi["combined_features"].shape:
                raise ValueError("row count differs after rechunk")
            probe = min(8, n)
            idx = np.linspace(0, n - 1, probe).astype(int)
            a = fi["combined_features"][idx]
            b = fo["combined_features"][idx]
            if not np.array_equal(a, b):
                raise ValueError("contents differ after rechunk")
        os.replace(tmp, path)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise
    dt = time.time() - t0
    LOG.info("%s: done in %.0fs (%.0f MB/s)", path.name, dt, path.stat().st_size / dt / 2**20)
    return True, dt


def main() -> None:
    """Rewrite one HDF5 shard with row-contiguous chunks."""
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data-root", type=Path, required=True)
    ap.add_argument("--rbp", required=True)
    ap.add_argument("--model", default="RiNALMo")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")

    changed = skipped = 0
    total = 0.0
    for label in ("positive", "negative"):
        for stem in ("train", "test"):
            p = args.data_root / args.rbp / f"{label}_data" / f"{stem}_{args.model}_rnaembedding.h5"
            if not p.exists():
                raise FileNotFoundError(p)
            did, dt = rechunk_file(p, args.dry_run)
            changed += did
            skipped += not did
            total += dt
    LOG.info("%s: %d rechunked, %d already fine, %.0fs", args.rbp, changed, skipped, total)


if __name__ == "__main__":
    main()
