"""Measure the cost of each MuSIC stage before committing to a full run.

Three numbers decide the plan:

1. **RNAfold** throughput. MuSIC calls ``RNAfold -p --noPS`` (``-p`` adds the partition
   function, which is the slow part) once per sequence, on CPU.
2. **RiNALMo** throughput. ``utils.load_tsv_file`` embeds **one sequence per forward
   pass** (``embedder.embed([seq])``) even though ``RiNALMo_Embedder.embed`` accepts a
   list. This measures what upstream does and what batching would give instead.
3. **Joint training** step time and VRAM, on the real feature shape ``(200, 1282)``.

Run it on a GPU node with the ViennaRNA prefix on PATH.
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import torch

#: Window length and feature width MuSIC uses (1280 RiNALMo + 2 structure).
SEQ_LEN, FEAT_DIM = 200, 1282


def random_rna(n: int, length: int = SEQ_LEN, seed: int = 0) -> list[str]:
    """``n`` random RNA sequences, as a stand-in for real windows."""
    rng = np.random.default_rng(seed)
    return ["".join(rng.choice(list("ACGU"), size=length)) for _ in range(n)]


def bench_rnafold(seqs: list[str]) -> None:
    """Time ``RNAfold -p --noPS`` over ``seqs`` fed on stdin, as MuSIC does."""
    exe = "RNAfold"
    try:
        version = subprocess.run(
            [exe, "--version"], capture_output=True, text=True, check=False
        ).stdout.strip()
    except FileNotFoundError:
        print(f"  RNAfold not on PATH -- skipped (PATH={os.environ.get('PATH', '')[:120]}...)")
        return
    payload = "".join(f">s{i}\n{s}\n" for i, s in enumerate(seqs))
    t0 = time.time()
    subprocess.run([exe, "-p", "--noPS"], input=payload, capture_output=True, text=True, check=True)
    dt = time.time() - t0
    print(
        f"  {version}: {len(seqs)} seqs in {dt:.1f}s = {len(seqs) / dt:.1f} seq/s  ({dt / len(seqs) * 1000:.0f} ms/seq)"
    )
    for total, label in ((630_000, "train 63 RBPs"), (157_500, "val 63 RBPs")):
        print(f"    -> {label}: {total / (len(seqs) / dt) / 3600:.1f} h on 1 core")


def bench_rinalmo(weights: Path, seqs: list[str], batch_sizes: list[int], device: str) -> None:
    """Time RiNALMo at several batch sizes, including MuSIC's batch of one."""
    sys.path.insert(0, str(Path(__file__).resolve().parent / "music_joint"))
    from train_code.rna_embedding_RiNALMo import RiNALMo_Embedder

    t0 = time.time()
    embedder = RiNALMo_Embedder(model_path=str(weights), device=device)
    print(f"  model loaded in {time.time() - t0:.0f}s")

    for bs in batch_sizes:
        torch.cuda.reset_peak_memory_stats(device)
        embedder.embed(seqs[:bs])  # warm up kernels and autocast
        torch.cuda.synchronize(device)
        t0 = time.time()
        done = 0
        for i in range(0, len(seqs), bs):
            chunk = seqs[i : i + bs]
            embedder.embed(chunk)
            done += len(chunk)
        torch.cuda.synchronize(device)
        dt = time.time() - t0
        peak = torch.cuda.max_memory_allocated(device) / 2**30
        tag = "  <- what MuSIC does" if bs == 1 else ""
        print(f"  batch {bs:3d}: {done / dt:7.1f} seq/s   peak VRAM {peak:5.2f} GB{tag}")
        for total, label in ((630_000, "train"), (157_500, "val")):
            print(f"      -> {label} 63 RBPs: {total / (done / dt) / 3600:6.1f} h on 1 GPU")


def bench_training(device: str, batch_size: int, n_rbps: int, steps: int) -> None:
    """Time forward+backward of the joint model on synthetic batches."""
    sys.path.insert(0, str(Path(__file__).resolve().parent / "music_joint"))
    from model_code.model import MuSIC
    from torch import nn

    model = MuSIC(dim=1024, n_heads=8).to(device)
    opt = torch.optim.Adam(model.parameters(), lr=1e-3)
    crit = nn.BCEWithLogitsLoss()
    n_params = sum(p.numel() for p in model.parameters())
    print(f"  MuSIC: {n_params / 1e6:.1f} M parameters ({n_params * 4 / 2**20:.0f} MB fp32)")

    max_len = 1009  # longest of the 63 ProtT5 embeddings
    prot = torch.randn(n_rbps, max_len, 1024, device=device)
    mask = torch.zeros(n_rbps, max_len, dtype=torch.bool, device=device)
    x = torch.randn(batch_size, SEQ_LEN, FEAT_DIM, device=device)
    y = torch.randint(0, 2, (batch_size,), device=device).float()
    idx = torch.randint(0, n_rbps, (batch_size,), device=device)

    torch.cuda.reset_peak_memory_stats(device)
    for _ in range(3):  # warm up
        opt.zero_grad(set_to_none=True)
        crit(model(x, prot[idx], mask[idx]).squeeze(1), y).backward()
        opt.step()
    torch.cuda.synchronize(device)

    t0 = time.time()
    for _ in range(steps):
        opt.zero_grad(set_to_none=True)
        crit(model(x, prot[idx], mask[idx]).squeeze(1), y).backward()
        opt.step()
    torch.cuda.synchronize(device)
    dt = time.time() - t0
    peak = torch.cuda.max_memory_allocated(device) / 2**30
    per_step = dt / steps
    print(
        f"  batch {batch_size}: {per_step * 1000:.1f} ms/step = {batch_size / per_step:.0f} windows/s"
    )
    print(f"  peak VRAM {peak:.2f} GB (protein stack {prot.numel() * 4 / 2**30:.2f} GB of it)")
    print(
        f"  -> 1 epoch over 630,000 train windows: {630_000 / (batch_size / per_step) / 60:.1f} min"
    )
    print(f"  -> 200 epochs: {200 * 630_000 / (batch_size / per_step) / 3600:.1f} h")


def main() -> None:
    """Run whichever benchmarks were asked for."""
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--weights", type=Path, required=True, help="rinalmo_giga_pretrained.pt")
    ap.add_argument("--n-rnafold", type=int, default=200)
    ap.add_argument("--n-rinalmo", type=int, default=256)
    ap.add_argument("--batch-sizes", type=int, nargs="+", default=[1, 8, 32, 64])
    ap.add_argument("--train-batch", type=int, default=64)
    ap.add_argument("--train-steps", type=int, default=30)
    ap.add_argument("--n-rbps", type=int, default=63)
    ap.add_argument("--skip", nargs="*", default=[], choices=["rnafold", "rinalmo", "training"])
    args = ap.parse_args()

    device = "cuda:0" if torch.cuda.is_available() else "cpu"
    print(f"device: {device}")
    if device != "cpu":
        print(
            f"GPU: {torch.cuda.get_device_name(0)}, "
            f"{torch.cuda.get_device_properties(0).total_memory / 2**30:.0f} GB"
        )
    print(f"torch {torch.__version__}\n")

    if "rnafold" not in args.skip:
        print("=== 1. RNAfold -p --noPS (CPU) ===")
        bench_rnafold(random_rna(args.n_rnafold))
    if "rinalmo" not in args.skip and device != "cpu":
        print("\n=== 2. RiNALMo embedding (GPU) ===")
        bench_rinalmo(args.weights, random_rna(args.n_rinalmo, seed=1), args.batch_sizes, device)
    if "training" not in args.skip and device != "cpu":
        print("\n=== 3. Joint MuSIC training (GPU) ===")
        bench_training(device, args.train_batch, args.n_rbps, args.train_steps)


if __name__ == "__main__":
    main()
