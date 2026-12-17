#!/usr/bin/env python3
"""Stage the RNA feature cache onto node-local disk before training.

Why this exists
---------------
Measured on job 24808270 (RTX 4090, gnode39): the GPU was idle in 17 of 20 samples and
drew 62 W of a 450 W budget, while the 16 dataloader workers sat at 4% CPU, two of them
blocked in ``cxiWaitEventWait`` -- GPFS. One sequential stream off the shared filesystem
gives 162 MB/s; the whole job sustained about 266 MB/s. At 515 KB per window that caps
the loop near 500 windows/s, and the real epoch took 1523 s instead of the 761 s the
benchmark predicted. The bottleneck is the shared filesystem, not the card: every GPU on
the cluster was allocated at the time, so a faster card was neither available nor useful.

Each GPU node carries 1.7 TB of local NVMe (``TmpDisk=1700000``), and the cache is 406 GB,
so the whole training set fits with room to spare.

What it guarantees
------------------
* **Idempotent.** A destination file that already matches the source size is skipped, so a
  preempted job requeued onto the same node re-stages nothing.
* **Atomic per file.** Each file is copied to a ``.partial`` sibling and renamed, so an
  interrupted copy can never be mistaken for a complete one by a later run.
* **Verified.** Every staged file is checked for size, and opened with h5py to confirm the
  dataset's row count and shape match the source. Full checksums are deliberately not
  computed: that would read all 406 GB a second time, roughly doubling the staging cost,
  to catch a silent mid-file corruption that a size check plus an h5 structural read
  already makes very unlikely on a local NVMe copy.

Usage
-----
    python stage_cache.py --src <gpfs>/within_species --dst $TMPDIR/music_data/within_species \\
        --rbp-list <file> [--workers 12] [--model RiNALMo]
"""

from __future__ import annotations

import argparse
import logging
import os
import shutil
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

LOG = logging.getLogger("stage_cache")

SPLIT_STEM = {"train": "train", "val": "test"}


def relative_paths(rbps: list[str], model: str) -> list[Path]:
    """The 4 cache files per RBP: {train,val} x {positive,negative}."""
    out: list[Path] = []
    for rbp in rbps:
        for split in ("train", "val"):
            for label in ("positive", "negative"):
                stem = SPLIT_STEM[split]
                out.append(Path(rbp) / f"{label}_data" / f"{stem}_{model}_rnaembedding.h5")
    return out


def copy_one(src: Path, dst: Path) -> tuple[Path, int, bool]:
    """Copy ``src`` to ``dst`` unless already staged. Returns (dst, bytes, skipped)."""
    size = src.stat().st_size
    if dst.exists() and dst.stat().st_size == size:
        return dst, size, True

    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_suffix(dst.suffix + ".partial")
    # A leftover .partial from a killed run is meaningless; copyfile truncates it anyway.
    shutil.copyfile(src, tmp)
    staged = tmp.stat().st_size
    if staged != size:
        tmp.unlink(missing_ok=True)
        raise OSError(f"{dst}: staged {staged} bytes of {size}")
    os.replace(tmp, dst)
    return dst, size, False


def verify(src: Path, dst: Path) -> None:
    """Confirm the staged copy holds the same dataset as the source (metadata only)."""
    import h5py

    if dst.stat().st_size != src.stat().st_size:
        raise OSError(f"{dst}: size {dst.stat().st_size} != source {src.stat().st_size}")
    with h5py.File(src, "r") as a, h5py.File(dst, "r") as b:
        da, db = a["combined_features"], b["combined_features"]
        if da.shape != db.shape:
            raise OSError(f"{dst}: shape {db.shape} != source {da.shape}")
        if da.dtype != db.dtype:
            raise OSError(f"{dst}: dtype {db.dtype} != source {da.dtype}")


def main() -> int:
    """Copy the dataset to node-local scratch; return a shell exit status."""
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--src", type=Path, required=True, help="shared-storage within_species dir")
    ap.add_argument("--dst", type=Path, required=True, help="node-local destination")
    ap.add_argument("--rbp-list", type=Path, required=True)
    ap.add_argument("--model", default="RiNALMo")
    ap.add_argument(
        "--workers",
        type=int,
        default=12,
        help="parallel copy streams. More than the CPU count is pointless; a single GPFS "
        "stream reaches only 162 MB/s, so concurrency is what fills the local disk.",
    )
    ap.add_argument("--no-verify", action="store_true", help="skip the post-copy h5 check")
    args = ap.parse_args()

    logging.basicConfig(
        level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s", stream=sys.stdout
    )

    rbps = [line.strip() for line in args.rbp_list.read_text().splitlines() if line.strip()]
    rels = relative_paths(rbps, args.model)
    LOG.info("%d RBPs, %d cache files", len(rbps), len(rels))

    missing = [r for r in rels if not (args.src / r).exists()]
    if missing:
        LOG.error("%d source files missing, first: %s", len(missing), args.src / missing[0])
        return 1

    total = sum((args.src / r).stat().st_size for r in rels)
    # Create the destination before asking how much room it has: on a fresh node $TMPDIR
    # exists but $TMPDIR/music_data/within_species does not, and statvfs on a missing path
    # raises instead of reporting the filesystem that would hold it.
    args.dst.mkdir(parents=True, exist_ok=True)
    free = shutil.disk_usage(args.dst).free
    LOG.info("to stage: %.1f GB; free on destination: %.1f GB", total / 1e9, free / 1e9)
    if free < total * 1.02:
        LOG.error("not enough local space: need %.1f GB, have %.1f GB", total / 1e9, free / 1e9)
        return 1

    start = time.time()
    copied = skipped = 0
    done_bytes = 0
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(copy_one, args.src / r, args.dst / r): r for r in rels}
        for i, fut in enumerate(as_completed(futures), 1):
            rel = futures[fut]
            try:
                _, size, was_skipped = fut.result()
            except Exception as exc:  # noqa: BLE001 - report which file and stop the job
                LOG.error("failed on %s: %s", rel, exc)
                return 1
            done_bytes += size
            copied += 0 if was_skipped else 1
            skipped += 1 if was_skipped else 0
            if i % 25 == 0 or i == len(rels):
                el = time.time() - start
                LOG.info(
                    "%d/%d files, %.1f GB, %.0f s, %.0f MB/s",
                    i,
                    len(rels),
                    done_bytes / 1e9,
                    el,
                    done_bytes / 1e6 / max(el, 1e-9),
                )

    el = time.time() - start
    LOG.info(
        "staged %d files (%d already present), %.1f GB in %.0f s (%.0f MB/s)",
        copied,
        skipped,
        done_bytes / 1e9,
        el,
        done_bytes / 1e6 / max(el, 1e-9),
    )

    if not args.no_verify:
        t0 = time.time()
        bad = 0
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            futures = {pool.submit(verify, args.src / r, args.dst / r): r for r in rels}
            for fut in as_completed(futures):
                try:
                    fut.result()
                except Exception as exc:  # noqa: BLE001
                    LOG.error("verify failed on %s: %s", futures[fut], exc)
                    bad += 1
        if bad:
            LOG.error("%d of %d staged files failed verification", bad, len(rels))
            return 1
        LOG.info("verified %d/%d files in %.0f s", len(rels), len(rels), time.time() - t0)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
