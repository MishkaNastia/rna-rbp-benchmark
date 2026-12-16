"""Measure the real cost of one training epoch, with the real h5 cache.

Why this exists: the earlier projection of ~57 h for 200 epochs came from
``bench_music.py``, which fed the model **synthetic tensors already in memory**. It
measured 105 ms per step at batch 64 and nothing else -- pure compute, zero disk. Real
training is not that. Each epoch draws 630,000 windows in shuffled order from 126 h5
files totalling 384 GB, so every batch is a scatter of random reads, and the step time is
whatever the slower of GPU and storage turns out to be. A projection built on the compute
half alone can be wrong in either direction, so it should not be trusted for planning.

This script times the loop as it will actually run, and sweeps the two knobs that decide
whether the reads can keep up: ``batch_size`` and ``num_workers``. It reports measured
throughput and the epoch time that follows from it, so the total becomes arithmetic
instead of a guess.

It deliberately does **not** reuse ``train_joint.py``: a benchmark flag on the real entry
point is a flag that can end up in a real run.

Note on the page cache: the first configuration measured pays for a cold cache, later ones
may read data a previous configuration already pulled in. ``--drop-first`` reports each
configuration's first steps separately so that effect stays visible rather than quietly
flattering the later numbers.
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
import time
from collections.abc import Iterable
from pathlib import Path
from typing import TYPE_CHECKING

import torch
from torch import nn

if TYPE_CHECKING:  # the lab's `joint` package is only importable with MuSIC on sys.path
    from joint.rbp_embeddings import RbpEmbeddings

LOG = logging.getLogger("bench_epoch")


def time_steps(
    model: nn.Module,
    device: str,
    loader: Iterable[tuple[torch.Tensor, torch.Tensor, torch.Tensor]],
    rbp_emb: RbpEmbeddings,
    criterion: nn.Module,
    optimizer: torch.optim.Optimizer,
    n_steps: int,
    warmup: int,
    amp_dtype: torch.dtype | None = torch.bfloat16,
) -> tuple[float, int, float | None]:
    """Run ``n_steps`` training steps, returning (seconds, windows, warmup_seconds).

    Mirrors ``joint.train_loop.train_epoch``: same precision, same absence of per-step
    device synchronisation. A benchmark that differs from the real loop measures nothing
    useful, and the two easiest ways to get that wrong are to time full float32 while the
    run trains in bfloat16, or to call ``loss.item()`` every step and time the resulting
    stalls instead of the work.
    """
    # Both conditions, not just the dtype: autocast here does not apply on CPU, and the
    # cached inputs are float16, so missing that case fails on the first Linear with
    # "expected m1 and m2 to have the same dtype".
    amp = amp_dtype is not None and device.startswith("cuda")
    model.train()
    seen = 0
    t_warm = None
    t0 = time.time()
    for done, (x0, y0, rbp_idx) in enumerate(loader, start=1):
        x = x0.to(device, non_blocking=True)
        y = y0.to(device, non_blocking=True).float()
        if not amp:
            x = x.float()
        emb, mask = rbp_emb.batch(rbp_idx)
        optimizer.zero_grad(set_to_none=True)
        with torch.autocast(device_type="cuda", dtype=amp_dtype or torch.float32, enabled=amp):
            out = model(x, emb, mask).squeeze(-1)
        loss = criterion(out.float(), y)
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 5.0)
        optimizer.step()
        seen += len(y0)
        if done == warmup:
            torch.cuda.synchronize() if device.startswith("cuda") else None
            t_warm = time.time() - t0
            t0, seen = time.time(), 0
        if done >= n_steps:
            break
    if device.startswith("cuda"):
        torch.cuda.synchronize()
    return time.time() - t0, seen, t_warm


def main() -> None:
    """Time a fixed number of training steps and print the per-epoch estimate."""
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--music-dir", type=Path, required=True)
    ap.add_argument("--data-root", type=Path, required=True)
    ap.add_argument("--rbp-list", type=Path, required=True)
    ap.add_argument("--embedding-dir", type=Path, required=True)
    ap.add_argument("--species", default="HUMAN")
    ap.add_argument("--batch-sizes", type=int, nargs="+", default=[64, 128, 256])
    ap.add_argument("--worker-counts", type=int, nargs="+", default=[4, 8, 16])
    ap.add_argument("--steps", type=int, default=120, help="timed steps per configuration")
    ap.add_argument("--warmup", type=int, default=20, help="steps excluded from the timing")
    ap.add_argument("--gpuid", type=int, default=0)
    ap.add_argument("--amp", default="bf16", choices=["bf16", "fp16", "off"])
    ap.add_argument(
        "--row-shuffle",
        action="store_true",
        help="time the one-window-per-request loader instead of block reads",
    )
    ap.add_argument("--blocks", type=int, default=64, help="windows per contiguous read")
    ap.add_argument("--buffer-blocks", type=int, default=64, help="blocks per shuffle buffer")
    ap.add_argument("--out", type=Path, default=None, help="write results as JSON here")
    args = ap.parse_args()
    amp_dtype = {"bf16": torch.bfloat16, "fp16": torch.float16, "off": None}[args.amp]

    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    sys.path.insert(0, str(args.music_dir))
    from joint.data import load_split, load_split_blocks, make_block_loader, make_loader
    from joint.rbp_embeddings import RbpEmbeddings
    from model_code.model import MuSIC

    device = f"cuda:{args.gpuid}" if torch.cuda.is_available() else "cpu"
    if device.startswith("cuda"):
        # Same switches as train_joint.py, or the benchmark measures a slower loop.
        torch.backends.cudnn.benchmark = True
        torch.backends.cuda.matmul.allow_tf32 = True
        torch.backends.cudnn.allow_tf32 = True
        LOG.info("GPU: %s, amp %s", torch.cuda.get_device_name(args.gpuid), args.amp)

    rbps = [r.strip() for r in args.rbp_list.read_text().split() if r.strip()]
    rbp_emb = RbpEmbeddings(args.embedding_dir, rbps, args.species)
    rbp_emb.to(device)

    t0 = time.time()
    if args.row_shuffle:
        train_set = load_split(args.data_root, rbps, rbp_emb.index, "train")
        val_set = load_split(args.data_root, rbps, rbp_emb.index, "val")
    else:
        train_set = load_split_blocks(
            args.data_root,
            rbps,
            rbp_emb.index,
            "train",
            block=args.blocks,
            buffer_blocks=args.buffer_blocks,
        )
        val_set = load_split_blocks(
            args.data_root, rbps, rbp_emb.index, "val", block=args.blocks, buffer_blocks=1
        )
    LOG.info("indexing both splits took %.1fs", time.time() - t0)

    n_train, n_val = len(train_set), len(val_set)
    criterion = nn.BCEWithLogitsLoss()
    results = []

    for bs in args.batch_sizes:
        for nw in args.worker_counts:
            model = MuSIC(dim=rbp_emb.dim, n_heads=8).to(device)
            optimizer = torch.optim.Adam(model.parameters(), lr=1e-3)
            if args.row_shuffle:
                loader = make_loader(train_set, bs, shuffle=True, workers=nw)
            else:
                train_set.set_epoch(1)
                loader = make_block_loader(train_set, bs, nw, drop_last=True)
            if device.startswith("cuda"):
                torch.cuda.reset_peak_memory_stats()
            try:
                secs, seen, t_warm = time_steps(
                    model,
                    device,
                    loader,
                    rbp_emb,
                    criterion,
                    optimizer,
                    args.steps,
                    args.warmup,
                    amp_dtype,
                )
            except torch.cuda.OutOfMemoryError:
                LOG.warning("batch %d: out of memory, skipped", bs)
                del model, optimizer, loader
                torch.cuda.empty_cache()
                continue

            wps = seen / secs
            steps_per_epoch = n_train // bs
            epoch_s = steps_per_epoch * (secs / (seen / bs))
            peak = torch.cuda.max_memory_allocated() / 2**30 if device.startswith("cuda") else 0.0
            LOG.info(
                "batch %4d workers %2d | %6.1f windows/s | %5.1f ms/step | epoch %5.1f min "
                "| warmup %4.1fs | peak %4.1f GB",
                bs,
                nw,
                wps,
                1000 * secs / (seen / bs),
                epoch_s / 60,
                t_warm or 0.0,
                peak,
            )
            results.append(
                {
                    "batch_size": bs,
                    "workers": nw,
                    "windows_per_s": wps,
                    "ms_per_step": 1000 * secs / (seen / bs),
                    "epoch_minutes": epoch_s / 60,
                    "warmup_s": t_warm,
                    "peak_gb": peak,
                    "steps_per_epoch": steps_per_epoch,
                }
            )
            del model, optimizer, loader
            if device.startswith("cuda"):
                torch.cuda.empty_cache()

    if results:
        best = max(results, key=lambda r: r["windows_per_s"])
        LOG.info(
            "fastest: batch %d, %d workers -> %.1f min per training epoch (%d train, %d val windows)",
            best["batch_size"],
            best["workers"],
            best["epoch_minutes"],
            n_train,
            n_val,
        )
        for n_ep in (50, 100, 200):
            LOG.info(
                "  %3d epochs = %5.1f h of training alone", n_ep, n_ep * best["epoch_minutes"] / 60
            )
    if args.out:
        args.out.write_text(
            json.dumps({"n_train": n_train, "n_val": n_val, "results": results}, indent=1)
        )
        LOG.info("wrote %s", args.out)


if __name__ == "__main__":
    main()
