#!/usr/bin/env python3
"""Measure RiNALMo throughput as a function of window length.

Why: the cost of embedding a longer window is not linear in the window, because attention
is quadratic in sequence length while the feed-forward blocks are linear. At 201 nt the
real embedding job measured 13.1 ms per window (12,500 windows in 164 s), and extrapolating
that to 1024 nt by any single rule gives answers that differ by 3x. This measures it.

Synthetic sequences are enough: RiNALMo's cost depends on length and batch size, not on the
nucleotides, so using random ACGU avoids staging real data to measure compute.

Usage:  python bench_rinalmo_len.py <weights.pt> [lengths...]
"""

from __future__ import annotations

import os
import random
import sys
import time

import torch

V = os.environ.get("MUSIC_WORK", "/storage/research/dbmr_luisierlab/temp/vhohenesche")
sys.path.insert(0, f"{V}/code/music_joint")

from train_code.rna_embedding_RiNALMo import RiNALMo_Embedder


def main() -> None:
    """Time a RiNALMo forward pass at each requested window length."""
    weights = sys.argv[1]
    lengths = [int(a) for a in sys.argv[2:]] or [201, 512, 1024]
    device = "cuda:0" if torch.cuda.is_available() else "cpu"
    print(f"device {device}, weights {weights}", flush=True)
    emb = RiNALMo_Embedder(weights, device=device)
    random.seed(0)

    print(f"{'L':>6} {'batch':>6} {'ms/seq':>9} {'seq/s':>9} {'VRAM Go':>9}", flush=True)
    for length in lengths:
        for batch in (2, 4, 8, 16, 32):
            # Stop raising the batch once the step would not fit; report what did.
            n = batch * 4
            seqs = ["".join(random.choice("ACGU") for _ in range(length)) for _ in range(n)]
            try:
                # One warm-up step: the first call pays kernel autotuning and allocation.
                emb.embed(seqs[:batch])
                if device.startswith("cuda"):
                    torch.cuda.synchronize()
                    torch.cuda.reset_peak_memory_stats()
                t0 = time.time()
                for i in range(0, n, batch):
                    emb.embed(seqs[i : i + batch])
                if device.startswith("cuda"):
                    torch.cuda.synchronize()
                dt = time.time() - t0
                vram = torch.cuda.max_memory_allocated() / 1e9 if device.startswith("cuda") else 0.0
                print(
                    f"{length:6d} {batch:6d} {dt / n * 1000:9.1f} {n / dt:9.1f} {vram:9.1f}",
                    flush=True,
                )
            except torch.cuda.OutOfMemoryError:
                print(f"{length:6d} {batch:6d}   OOM -- larger batches not attempted", flush=True)
                torch.cuda.empty_cache()
                break


if __name__ == "__main__":
    main()
