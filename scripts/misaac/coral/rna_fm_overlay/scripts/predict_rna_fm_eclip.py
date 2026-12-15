#!/usr/bin/env python3
"""Score a labelled or unlabelled eCLIP Parquet with a frozen RNA-LM CORAL.

The input's existing columns are retained.  The three output columns are
``<backbone>_coral_margin``, ``<backbone>_coral_probability``, and
``<backbone>_coral_prediction``. Scores use the same 1001-nt tiling and
normalized pair-level log-sum-exp pooling as the fold-256 training run.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import torch
from torch.utils.data import DataLoader

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from coral.long_rna import normalized_logsumexp_pool
from coral.rna_fm_data import RNAFMChunkCollator
from coral.rna_fm_model import build_rna_fm_coral


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, str] = {}
    identifier: str | None = None
    sequence_parts: list[str] = []
    for raw_line in path.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if identifier is not None:
                records[identifier] = "".join(sequence_parts)
            identifier = line[1:].partition("|")[0]
            sequence_parts = []
        else:
            sequence_parts.append(line)
    if identifier is not None:
        records[identifier] = "".join(sequence_parts)
    return records


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parquet", type=Path, required=True)
    parser.add_argument("--rbp", required=True)
    parser.add_argument("--protein-fasta", type=Path, required=True)
    parser.add_argument("--protein-embedding-cache", type=Path, required=True)
    parser.add_argument("--weights", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--rna-backbone", choices=("rna-fm", "dnabert2", "rinalmo-mega"), default="rna-fm",
        help="Frozen RNA encoder used to create the supplied checkpoint.",
    )
    parser.add_argument(
        "--rna-encoder",
        help="Local DNABERT-2 checkpoint; required with --rna-backbone dnabert2.",
    )
    parser.add_argument("--window-length", type=int, default=1001)
    parser.add_argument("--window-stride", type=int, default=500)
    parser.add_argument("--parent-batch-size", type=int, default=1)
    parser.add_argument("--max-rows", type=int, help="Optional smoke-test limit.")
    parser.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    return parser.parse_args()


def build_pairs(frame: pd.DataFrame, *, rbp: str, protein_sequence: str) -> list[dict]:
    if "seq" not in frame:
        raise ValueError("eCLIP input must contain a seq column")
    site_column = "site_id" if "site_id" in frame else None
    pairs = []
    for index, row in frame.iterrows():
        sequence = row["seq"]
        if not isinstance(sequence, str) or not sequence:
            raise ValueError(f"seq at row {index} must be a nonempty string")
        pairs.append(
            {
                "RNA_id": str(row[site_column]) if site_column else f"{rbp}:{index}",
                "Protein_id": rbp,
                "RNA_seqs": sequence,
                "Prot_seqs": protein_sequence,
                # The collator carries parent labels for training; inference
                # deliberately supplies a harmless placeholder and never reads it.
                "labels": 0,
            }
        )
    return pairs


def load_model(args: argparse.Namespace, device: torch.device):
    if args.rna_backbone == "rna-fm":
        from coral.rna_fm import FrozenRNAFMEncoder
        from coral.rna_fm_hf import load_huggingface_rna_fm
        raw_rna_encoder = load_huggingface_rna_fm()
        rna_encoder = FrozenRNAFMEncoder(raw_rna_encoder)
        frozen_source_prefix = "rna_encoder.rna_fm."
    elif args.rna_backbone == "dnabert2":
        if not args.rna_encoder:
            raise ValueError("--rna-encoder is required with --rna-backbone dnabert2")
        from coral.dnabert2_frozen import FrozenDNABERT2Encoder, load_huggingface_dnabert2

        rna_encoder = FrozenDNABERT2Encoder(
            load_huggingface_dnabert2(args.rna_encoder), max_rna_length=args.window_length,
        )
        frozen_source_prefix = "rna_encoder.dnabert2."
    else:
        from coral.rna_fm import FrozenRNAFMEncoder
        from coral.rinalmo_hf import load_huggingface_rinalmo_mega
        raw_rna_encoder = load_huggingface_rinalmo_mega()
        rna_encoder = FrozenRNAFMEncoder(raw_rna_encoder)
        frozen_source_prefix = "rna_encoder.rna_fm."
    if args.window_length > rna_encoder.max_rna_length:
        raise ValueError(
            f"window length {args.window_length} exceeds RNA-FM limit {rna_encoder.max_rna_length}"
        )
    model = build_rna_fm_coral(
        rna_encoder, protein_encoder_checkpoint="facebook/esm2_t30_150M_UR50D", load_protein_encoder=False,
    ).to(device)
    checkpoint = torch.load(args.weights, map_location="cpu", weights_only=True)
    state = checkpoint.get("trainable_state_dict")
    if not isinstance(state, dict):
        raise ValueError("checkpoint must contain a trainable_state_dict")
    missing, unexpected = model.load_state_dict(state, strict=False)
    unexpected = list(unexpected)
    non_source_missing = [name for name in missing if not name.startswith(frozen_source_prefix)]
    if unexpected or non_source_missing:
        raise ValueError(f"incompatible checkpoint; unexpected={unexpected}, missing={non_source_missing}")
    return model.eval(), rna_encoder


def main() -> None:
    args = parse_args()
    if args.parent_batch_size < 1:
        raise ValueError("parent batch size must be positive")
    if args.output.exists():
        print(f"{args.output}: already exists; skipping")
        return
    table = pq.read_table(args.parquet)
    frame = table.to_pandas()
    if args.max_rows is not None:
        frame = frame.head(args.max_rows).copy()
    if frame.empty:
        raise ValueError("input Parquet has no rows")
    proteins = read_fasta(args.protein_fasta)
    if args.rbp not in proteins:
        raise ValueError(f"{args.rbp} is absent from {args.protein_fasta}")
    protein_cache = torch.load(args.protein_embedding_cache, map_location="cpu", weights_only=True)
    cache_entries = protein_cache.get("embeddings", protein_cache)
    if args.rbp not in cache_entries:
        raise ValueError(f"{args.rbp} is absent from the frozen protein-state cache")
    device = torch.device(args.device)
    model, rna_encoder = load_model(args, device)
    pairs = build_pairs(frame, rbp=args.rbp, protein_sequence=proteins[args.rbp])
    collator = RNAFMChunkCollator(
        rna_encoder, protein_state_cache=protein_cache,
        window_length=args.window_length, stride=args.window_stride,
    )
    loader = DataLoader(pairs, batch_size=args.parent_batch_size, shuffle=False, collate_fn=collator)
    margins: list[float] = []
    with torch.inference_mode():
        for batch in loader:
            rna_batch = {key: value.to(device) for key, value in batch["rna_batch"].items()}
            protein_batch = {key: value.to(device) for key, value in batch["protein_batch"].items()}
            protein_states = batch["protein_hidden_states"].to(device)
            with torch.autocast("cuda", dtype=torch.bfloat16, enabled=device.type == "cuda"):
                logits = model(rna_batch, protein_batch, protein_hidden_states=protein_states)
                chunk_margins = logits[:, 1] - logits[:, 0]
                pair_margins = normalized_logsumexp_pool(
                    chunk_margins, batch["chunk_to_pair"].to(device), pair_count=len(batch["pair_ids"]),
                )
            margins.extend(pair_margins.float().cpu().tolist())
    if len(margins) != len(frame):
        raise RuntimeError("inference emitted a different number of pair scores than input rows")
    margin_array = np.asarray(margins, dtype=np.float32)
    output = pa.Table.from_pandas(frame, preserve_index=False)
    output_prefix = args.rna_backbone.replace("-", "_") + "_coral"
    output = output.append_column(f"{output_prefix}_margin", pa.array(margin_array, type=pa.float32()))
    output = output.append_column(f"{output_prefix}_probability", pa.array(1.0 / (1.0 + np.exp(-margin_array)), type=pa.float32()))
    output = output.append_column(f"{output_prefix}_prediction", pa.array((margin_array >= 0).astype(np.int8), type=pa.int8()))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.output.with_suffix(args.output.suffix + ".tmp")
    pq.write_table(output, temporary, compression="zstd")
    temporary.replace(args.output)
    metadata = {
        "source_parquet": str(args.parquet), "rbp": args.rbp,
        "weights": str(args.weights), "protein_embedding_cache": str(args.protein_embedding_cache),
        "window_length": args.window_length, "window_stride": args.window_stride,
        "parent_batch_size": args.parent_batch_size, "rows": len(frame),
        "rna_backbone": args.rna_backbone,
        "rna_encoder": args.rna_encoder,
    }
    args.output.with_suffix(".metadata.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {len(frame)} {args.rna_backbone} CORAL eCLIP scores to {args.output}")


if __name__ == "__main__":
    main()
