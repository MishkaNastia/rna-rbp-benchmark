#!/usr/bin/env python3
"""Encode every unique RNA of a CORAL fold with frozen HydraRNA and save the token states.

Runs in the ``coral-hydra-rna`` environment, which cannot import this repository's Hydra
configs, so every path is an argument; the sbatch wrapper fills them in from
``conf/coral_hydra_rna.yaml``. It does import ``src.coral_pipeline.hydra_rna`` for the cache
format (that module needs only torch and numpy), so writer and reader stay in one place.

Each RNA goes through HydraRNA **whole, in one forward pass, alone in its batch**: no windows,
no truncation and no padding. A sequence above the model's limit stops the run. The encoder is
frozen and in eval mode and everything runs under ``torch.inference_mode``.

Resumable: with ``--resume`` an existing complete cache is left alone, so a requeued job does
not redo the work. A partial cache (no manifest) is rebuilt from scratch, because the state
file is written sequentially.

Usage::

    python scripts/hydrarna/cache_hydra_rna_states.py --checkpoint ... --dict-dir ... \
        --fold-dir ... --out ... [--max-length 10240] [--resume]
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import torch

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from scripts.hydrarna.verify_hydra_rna import (
    SPECIAL_TOKENS,
    encode,
    fold_rnas,
    load_encoder,
    report_architecture,
)
from src.coral_pipeline.hydra_rna import MANIFEST_NAME, RNAStateWriter


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checkpoint", required=True)
    parser.add_argument("--dict-dir", required=True)
    parser.add_argument("--fold-dir", required=True, help="holds train.csv and val.csv")
    parser.add_argument("--out", required=True, help="cache folder to write")
    parser.add_argument(
        "--max-length",
        type=int,
        default=10240,
        help="refuse any RNA longer than this; never truncate",
    )
    parser.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    parser.add_argument(
        "--resume",
        action="store_true",
        help="keep an existing complete cache instead of rebuilding it",
    )
    parser.add_argument("--log-every", type=int, default=250)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    out = Path(args.out)
    if args.resume and (out / MANIFEST_NAME).exists():
        print(f"{out} already holds a complete cache; nothing to do")
        return

    model, task, model_cfg = load_encoder(args.checkpoint, args.dict_dir, args.device)
    limit = report_architecture(model, model_cfg, args.checkpoint)
    allowed = min(args.max_length, limit - SPECIAL_TOKENS)
    rnas = fold_rnas(Path(args.fold_dir))
    lengths = [len(sequence) for sequence in rnas.values()]
    too_long = {key: len(value) for key, value in rnas.items() if len(value) > allowed}
    if too_long:  # never truncate: this needs a decision, not a silent cut
        raise SystemExit(f"{len(too_long)} RNAs exceed {allowed} nt, e.g. {list(too_long)[:3]}")
    print(
        f"fold {args.fold_dir}: {len(rnas)} unique RNAs, {min(lengths)}-{max(lengths)} nt, "
        f"{sum(lengths):,} nt in total, all within {allowed} nt"
    )

    trainable = [name for name, p in model.named_parameters() if p.requires_grad]
    if trainable:
        raise SystemExit(f"HydraRNA must be frozen, but {len(trainable)} parameters require grad")
    print(
        f"HydraRNA frozen, eval mode={not model.training}, "
        f"dtype={next(model.parameters()).dtype}, device={args.device}"
    )

    # Read the width from the model itself rather than trusting a constant.
    hidden = int(encode(model, task, ["ACGT"], args.device).shape[-1])
    print(f"token state width: {hidden}")
    description = {
        "checkpoint": str(args.checkpoint),
        "architecture": "HydraAttRNA12",
        "hidden_size": hidden,
        "max_positions": limit,
        "max_length": allowed,
        "keep_special_tokens": True,  # the cache always keeps <s>/</s>; reading is a setting
        "precision": "float16" if args.device != "cpu" else "float32",
        "batch_size": 1,  # one RNA per forward pass: no padding influences the states
    }
    started = time.perf_counter()
    # Longest first, so an out-of-memory failure happens in the first seconds, not in an hour.
    order = sorted(rnas, key=lambda key: len(rnas[key]), reverse=True)
    with RNAStateWriter(out, description) as writer:
        writer.extra = {
            "input": {"fold_dir": str(args.fold_dir), "rna_count": len(rnas)},
            "encoding": {"device": str(args.device), **description},
        }
        for index, rna_id in enumerate(order, start=1):
            sequence = rnas[rna_id]
            states = encode(model, task, [sequence], args.device)[0]
            if states.shape[0] != len(sequence) + SPECIAL_TOKENS:
                raise SystemExit(
                    f"{rna_id}: {states.shape[0]} states for {len(sequence)} nt; expected "
                    f"{len(sequence) + SPECIAL_TOKENS}. Refusing to write a truncated cache."
                )
            if not torch.isfinite(states.float()).all():
                raise SystemExit(f"{rna_id}: HydraRNA produced NaN or Inf states")
            writer.add(rna_id, sequence, states)
            if index % args.log_every == 0 or index == len(order):
                done = time.perf_counter() - started
                print(
                    f"  {index}/{len(order)} RNAs, {done / 60:.1f} min, "
                    f"{done / index * (len(order) - index) / 60:.1f} min left",
                    flush=True,
                )

    size = (out / "embeddings.bin").stat().st_size
    print(f"wrote {out} in {(time.perf_counter() - started) / 60:.1f} min, {size / 1e9:.2f} GB")


if __name__ == "__main__":
    main()
