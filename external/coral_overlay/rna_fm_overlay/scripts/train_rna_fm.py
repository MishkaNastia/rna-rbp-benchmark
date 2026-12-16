#!/usr/bin/env python3
"""Train a frozen RNA-encoder CORAL variant on an original CORAL fold.

Unlike ``train.py``, this command does not LoRA-adapt either backbone or modify
the original CORAL model/checkpoints. Long RNAs are tiled only inside a
parent-pair batch; their original binary label is applied after chunk pooling.
"""

from __future__ import annotations

import argparse
import csv
import random
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from sklearn.metrics import accuracy_score, f1_score, matthews_corrcoef
from torch.nn import functional as F
from torch.optim import AdamW
from torch.utils.data import DataLoader
from tqdm import tqdm
from transformers import get_scheduler

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from coral import paths
from coral.long_rna import normalized_logsumexp_pool
from coral.rna_fm import FrozenRNAFMEncoder
from coral.rna_fm_data import RNAFMChunkCollator
from coral.rna_fm_hf import load_huggingface_rna_fm
from coral.rna_fm_model import build_rna_fm_coral


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--split", required=True)
    parser.add_argument("--fold", type=int, required=True)
    parser.add_argument("--data-root", default=str(paths.DATASETS_DIR))
    parser.add_argument("--output-dir", default=str(paths.REPO_ROOT / "results" / "rna_fm"))
    parser.add_argument("--protein-encoder", default=paths.PROTEIN_ENCODER,
                        help="Recorded for cache provenance; cached states bypass the ESM-2 trunk.")
    parser.add_argument("--protein-embedding-cache", required=True,
                        help="Torch cache with Protein_id-keyed last_hidden_state entries.")
    parser.add_argument("--rna-backbone", choices=("rna-fm", "dnabert2", "rinalmo-mega"), default="rna-fm",
                        help="Frozen RNA representation; defaults to the RNA-FM variant.")
    parser.add_argument("--rna-encoder", default=str(paths.DNABERT_DIR),
                        help="Local DNABERT-2 checkpoint, used only with --rna-backbone dnabert2.")
    parser.add_argument("--epochs", type=int, default=10)
    parser.add_argument("--parent-batch-size", type=int, default=1,
                        help="Original RNA--protein pairs per optimizer step, before chunk expansion.")
    parser.add_argument("--window-length", type=int, default=1001)
    parser.add_argument("--window-stride", type=int, default=500)
    parser.add_argument("--lr", type=float, default=1e-5)
    parser.add_argument("--warmup-pct", type=float, default=0.05)
    parser.add_argument("--num-workers", type=int, default=0)
    parser.add_argument("--seed", type=int, default=42)
    return parser.parse_args()


def move_batch(batch: dict, device: torch.device) -> tuple[dict[str, torch.Tensor], dict[str, torch.Tensor], torch.Tensor, torch.Tensor, torch.Tensor]:
    rna_batch = {key: value.to(device) for key, value in batch["rna_batch"].items()}
    protein_batch = {key: value.to(device) for key, value in batch["protein_batch"].items()}
    protein_states = batch["protein_hidden_states"]
    if not isinstance(protein_states, torch.Tensor):
        raise ValueError("frozen-protein training requires cached protein hidden states")
    return (rna_batch, protein_batch, protein_states.to(device), batch["chunk_to_pair"].to(device),
            batch["pair_labels"].to(device))


def pool_loss(model, batch: dict, device: torch.device) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
    rna_batch, protein_batch, protein_states, chunk_to_pair, labels = move_batch(batch, device)
    logits = model(rna_batch, protein_batch, protein_hidden_states=protein_states)
    chunk_margins = logits[:, 1] - logits[:, 0]
    pair_margins = normalized_logsumexp_pool(
        chunk_margins, chunk_to_pair, pair_count=labels.numel(),
    )
    return F.binary_cross_entropy_with_logits(pair_margins, labels.float()), pair_margins, labels


def metrics(labels: list[int], margins: list[float]) -> dict[str, float]:
    predictions = [int(margin >= 0.0) for margin in margins]
    return {
        "accuracy": accuracy_score(labels, predictions),
        "f1": f1_score(labels, predictions, zero_division=0),
        "mcc": matthews_corrcoef(labels, predictions),
    }


def main() -> None:
    args = parse_args()
    if args.parent_batch_size < 1 or args.epochs < 1 or args.num_workers < 0:
        raise ValueError("batch size and epochs must be positive; num_workers must be non-negative")
    torch.manual_seed(args.seed)
    np.random.seed(args.seed)
    random.seed(args.seed)
    torch.cuda.manual_seed_all(args.seed)

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    fold_dir = Path(args.data_root) / args.split / f"fold_{args.fold}"
    train_pairs = pd.read_csv(fold_dir / "train.csv").to_dict("records")
    val_pairs = pd.read_csv(fold_dir / "val.csv").to_dict("records")
    if not train_pairs or not val_pairs:
        raise ValueError(f"{fold_dir} must contain nonempty train.csv and val.csv")

    if args.rna_backbone == "rna-fm":
        raw_rna_fm = load_huggingface_rna_fm()
        rna_encoder = FrozenRNAFMEncoder(raw_rna_fm)
    elif args.rna_backbone == "dnabert2":
        from coral.dnabert2_frozen import FrozenDNABERT2Encoder, load_huggingface_dnabert2

        rna_encoder = FrozenDNABERT2Encoder(
            load_huggingface_dnabert2(args.rna_encoder), max_rna_length=args.window_length,
        )
    else:
        from coral.rinalmo_hf import load_huggingface_rinalmo_mega

        rna_encoder = FrozenRNAFMEncoder(load_huggingface_rinalmo_mega())
    if args.window_length > rna_encoder.max_rna_length:
        raise ValueError(
            f"window length {args.window_length} exceeds RNA-FM limit {rna_encoder.max_rna_length}"
        )
    protein_cache = torch.load(args.protein_embedding_cache, map_location="cpu", weights_only=True)
    cache_entries = protein_cache.get("embeddings", protein_cache)
    if not isinstance(cache_entries, dict):
        raise ValueError("protein embedding cache must contain an 'embeddings' mapping")
    required_proteins = {pair["Protein_id"] for pair in [*train_pairs, *val_pairs]}
    missing_proteins = sorted(required_proteins - set(cache_entries))
    if missing_proteins:
        raise ValueError(
            f"protein embedding cache is missing {len(missing_proteins)} proteins; "
            "build a cache for this fold before training"
        )
    collator = RNAFMChunkCollator(
        rna_encoder, protein_state_cache=protein_cache,
        window_length=args.window_length, stride=args.window_stride,
    )
    train_loader = DataLoader(train_pairs, batch_size=args.parent_batch_size, shuffle=True,
                              collate_fn=collator, num_workers=args.num_workers)
    val_loader = DataLoader(val_pairs, batch_size=args.parent_batch_size, shuffle=False,
                            collate_fn=collator, num_workers=args.num_workers)

    model = build_rna_fm_coral(
        rna_encoder, protein_encoder_checkpoint=args.protein_encoder, load_protein_encoder=False,
    ).to(device)
    trainable = [parameter for parameter in model.parameters() if parameter.requires_grad]
    if not trainable:
        raise RuntimeError("RNA-FM CORAL model has no trainable parameters")
    print(f"trainable parameters: {sum(parameter.numel() for parameter in trainable):,}")
    optimizer = AdamW(trainable, lr=args.lr)
    scheduler = get_scheduler(
        "linear", optimizer=optimizer,
        num_warmup_steps=int(args.warmup_pct * args.epochs * len(train_loader)),
        num_training_steps=args.epochs * len(train_loader),
    )

    result_dir = Path(args.output_dir) / args.split / f"fold_{args.fold}"
    result_dir.mkdir(parents=True, exist_ok=True)
    with (result_dir / "arguments.txt").open("w", encoding="utf-8") as handle:
        for key, value in sorted(vars(args).items()):
            handle.write(f"{key}={value}\n")

    metrics_path = result_dir / "metrics.csv"
    with metrics_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["epoch", "phase", "loss", "accuracy", "f1", "mcc"])
        writer.writeheader()
        for epoch in range(args.epochs):
            for phase, loader in (("train", train_loader), ("validation", val_loader)):
                model.train(phase == "train")
                losses: list[float] = []
                labels: list[int] = []
                margins: list[float] = []
                iterator = tqdm(loader, desc=f"epoch {epoch + 1} {phase}") if phase == "train" else loader
                for batch in iterator:
                    with torch.set_grad_enabled(phase == "train"), torch.autocast("cuda", dtype=torch.bfloat16, enabled=device.type == "cuda"):
                        loss, pair_margins, pair_labels = pool_loss(model, batch, device)
                    if phase == "train":
                        optimizer.zero_grad()
                        loss.backward()
                        optimizer.step()
                        scheduler.step()
                    losses.append(loss.item())
                    labels.extend(pair_labels.cpu().tolist())
                    margins.extend(pair_margins.detach().cpu().tolist())
                row = {"epoch": epoch + 1, "phase": phase, "loss": float(np.mean(losses)), **metrics(labels, margins)}
                writer.writerow(row)
                handle.flush()
                print(row)
            trainable_state = {
                name: parameter.detach().cpu()
                for name, parameter in model.named_parameters() if parameter.requires_grad
            }
            torch.save({"trainable_state_dict": trainable_state, "arguments": vars(args)},
                       result_dir / f"epoch-{epoch + 1}.pt")


if __name__ == "__main__":
    main()
