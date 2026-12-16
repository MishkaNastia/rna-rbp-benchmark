#!/usr/bin/env python3
"""Score released CORAL on one RBP and retain classification outputs only."""
from __future__ import annotations

import argparse
import json
import random
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import torch
from peft import PeftModel
from transformers import AutoConfig, AutoTokenizer

# Install the checked-out CORAL repository into this environment (``pip install
# -e /path/to/Coral``) before running this benchmark companion script.
from coral import paths
from coral.model import CoralConfig, CoralPretraining


OUTPUT_COLUMNS = (
    "seq_id",
    "site_id",
    "gene_id",
    "chrom_col",
    "start_col",
    "end_col",
    "strand_col",
    "region_col",
    "RBP",
    "label",
    "seq",
    "clip_index",
    "window",
    "length",
    "cell_line",
    "replicate",
    "split",
)


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, str] = {}
    name: str | None = None
    sequence: list[str] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                records[name] = "".join(sequence)
            name = line[1:].partition("|")[0]
            sequence = []
        else:
            sequence.append(line)
    if name is not None:
        records[name] = "".join(sequence)
    return records


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parquet", type=Path, required=True)
    parser.add_argument("--rbp", required=True)
    parser.add_argument("--protein-fasta", type=Path, required=True)
    parser.add_argument("--protein-embedding-cache", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--weights", default=str(paths.checkpoint(9)))
    parser.add_argument("--rna-encoder", default=str(paths.DNABERT_DIR))
    parser.add_argument("--protein-encoder", default=paths.PROTEIN_ENCODER)
    parser.add_argument("--batch-size", type=int, default=4)
    parser.add_argument("--rows-per-shard", type=int, default=512)
    parser.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    parser.add_argument("--seed", type=int, default=42)
    return parser.parse_args()


def load_model(args: argparse.Namespace) -> CoralPretraining:
    config = CoralConfig(
        rna_encoder_checkpoint=args.rna_encoder,
        protein_encoder_checkpoint=args.protein_encoder,
    )
    model = CoralPretraining(config=config)
    model = PeftModel.from_pretrained(model, args.weights).merge_and_unload()
    return model.to(args.device).eval()


def write_shard(
    output_dir: Path,
    shard_index: int,
    rows: dict[str, list],
    probabilities: list[float],
    predictions: list[int],
) -> None:
    path = output_dir / f"part-{shard_index:06d}.parquet"
    if path.exists():
        return
    payload = dict(rows)
    payload.update(
        {
            "interaction_probability": pa.array(probabilities, type=pa.float32()),
            "prediction": pa.array(predictions, type=pa.int8()),
        }
    )
    table = pa.table(payload)
    temporary = path.with_suffix(".parquet.tmp")
    pq.write_table(table, temporary, compression="zstd")
    temporary.replace(path)


def write_skipped_shard(
    output_dir: Path,
    shard_index: int,
    rows: dict[str, list],
    token_counts: list[int],
    max_positions: int,
) -> None:
    """Record source rows skipped because they exceed the RNA encoder limit."""
    skip_dir = output_dir / "skipped_overlength"
    skip_dir.mkdir(exist_ok=True)
    path = skip_dir / f"part-{shard_index:06d}.parquet"
    if path.exists():
        return
    payload = dict(rows)
    count = len(token_counts)
    payload.update(
        {
            "rna_token_count": pa.array(token_counts, type=pa.int16()),
            "max_position_embeddings": pa.array([max_positions] * count, type=pa.int16()),
            "skip_reason": pa.array(["rna_token_count_exceeds_max_position_embeddings"] * count),
        }
    )
    temporary = path.with_suffix(".parquet.tmp")
    pq.write_table(pa.table(payload), temporary, compression="zstd")
    temporary.replace(path)


def main() -> None:
    args = parse_args()
    if args.batch_size < 1 or args.rows_per_shard < 1:
        raise ValueError("batch and shard sizes must be positive")
    torch.manual_seed(args.seed)
    np.random.seed(args.seed)
    random.seed(args.seed)

    output_dir = args.output_dir / args.rbp
    output_dir.mkdir(parents=True, exist_ok=True)
    complete = output_dir / "complete.json"
    if complete.exists():
        print(f"{args.rbp}: already complete; skipping")
        return

    proteins = read_fasta(args.protein_fasta)
    if args.rbp not in proteins:
        raise ValueError(f"{args.rbp} is absent from {args.protein_fasta}")
    cache = torch.load(args.protein_embedding_cache, map_location="cpu", weights_only=True)
    entries = cache.get("embeddings", cache)
    if args.rbp not in entries:
        raise ValueError(f"{args.rbp} is absent from the protein-state cache")
    cached = entries[args.rbp]
    protein_state = cached["last_hidden_state"]
    if protein_state.ndim != 2:
        raise ValueError("cached protein state must have shape [tokens, hidden]")

    rna_tokenizer = AutoTokenizer.from_pretrained(args.rna_encoder, trust_remote_code=True)
    rna_config = AutoConfig.from_pretrained(args.rna_encoder, trust_remote_code=True)
    max_positions = getattr(rna_config, "max_position_embeddings", None)
    if not isinstance(max_positions, int) or max_positions < 1:
        raise ValueError("RNA encoder does not declare a positive max_position_embeddings")
    protein_tokenizer = AutoTokenizer.from_pretrained(args.protein_encoder, trust_remote_code=True)
    protein_encoded = protein_tokenizer(
        proteins[args.rbp], return_tensors="pt", return_special_tokens_mask=True
    )
    cached_ids = cached.get("input_ids")
    if not isinstance(cached_ids, torch.Tensor) or not torch.equal(
        cached_ids.cpu(), protein_encoded["input_ids"][0].cpu()
    ):
        raise ValueError("cached protein token IDs do not match the supplied FASTA")

    protein_valid = (
        protein_encoded["attention_mask"][0].bool()
        & ~protein_encoded["special_tokens_mask"][0].bool()
    )
    protein_positions = torch.nonzero(protein_valid, as_tuple=False).flatten().to(args.device)
    if not len(protein_positions):
        raise ValueError("protein has no non-special tokens")

    metadata_path = output_dir / "metadata.json"
    if not metadata_path.exists():
        metadata_path.write_text(
            json.dumps(
                {
                    "rbp": args.rbp,
                    "source_parquet": str(args.parquet),
                    "weights": str(args.weights),
                    "rna_encoder": str(args.rna_encoder),
                    "protein_encoder": str(args.protein_encoder),
                    "protein_embedding_cache": str(args.protein_embedding_cache),
                    "rna_max_position_embeddings": max_positions,
                    "protein_token_ids": protein_encoded["input_ids"][0].tolist(),
                    "protein_residue_token_positions": protein_positions.cpu().tolist(),
                    "dtype": "float32",
                },
                indent=2,
            )
            + "\n",
            encoding="utf-8",
        )

    model = load_model(args)
    device = torch.device(args.device)
    protein_mask = protein_encoded["attention_mask"].to(device)
    protein_state = protein_state.to(device)
    parquet = pq.ParquetFile(args.parquet)
    available = set(parquet.schema_arrow.names)
    columns = [column for column in OUTPUT_COLUMNS if column in available]
    required = {"seq", "RBP"}
    if not required.issubset(columns):
        raise ValueError(
            f"{args.parquet} lacks required columns: {sorted(required - set(columns))}"
        )

    for shard_index, batch in enumerate(
        parquet.iter_batches(batch_size=args.rows_per_shard, columns=columns)
    ):
        path = output_dir / f"part-{shard_index:06d}.parquet"
        processed_marker = output_dir / "processed_shards" / f"part-{shard_index:06d}.done"
        if processed_marker.exists():
            continue
        rows = batch.to_pydict()
        if any(value != args.rbp for value in rows["RBP"]):
            raise ValueError(f"{args.parquet} contains an RBP other than {args.rbp}")
        probabilities: list[float] = []
        predictions: list[int] = []
        kept_indices: list[int] = []
        skipped_indices: list[int] = []
        skipped_token_counts: list[int] = []
        sequences = rows["seq"]

        with torch.inference_mode():
            for start in range(0, len(sequences), args.batch_size):
                end = min(start + args.batch_size, len(sequences))
                encoded = rna_tokenizer(
                    sequences[start:end],
                    padding=True,
                    truncation=False,
                    return_tensors="pt",
                    return_special_tokens_mask=True,
                )
                token_counts = encoded["attention_mask"].sum(dim=1)
                valid_rows = torch.nonzero(token_counts <= max_positions, as_tuple=False).flatten()
                invalid_rows = torch.nonzero(token_counts > max_positions, as_tuple=False).flatten()
                skipped_indices.extend(start + int(index) for index in invalid_rows.tolist())
                skipped_token_counts.extend(
                    int(token_counts[index]) for index in invalid_rows.tolist()
                )
                if not len(valid_rows):
                    continue

                rna_mask = encoded["attention_mask"].index_select(0, valid_rows).to(device)
                rna_batch = {
                    "input_ids": encoded["input_ids"].index_select(0, valid_rows).to(device),
                    "attention_mask": rna_mask,
                }
                batch_size = len(valid_rows)
                repeated_mask = protein_mask.expand(batch_size, -1)
                repeated_states = protein_state.unsqueeze(0).expand(batch_size, -1, -1)
                prediction, probabilities_batch = model(
                    rna_batch,
                    {"attention_mask": repeated_mask},
                    output_attentions=False,
                    protein_hidden_states=repeated_states,
                )
                for row in range(batch_size):
                    probabilities.append(float(probabilities_batch[row, 1].cpu()))
                    predictions.append(int(prediction[row].cpu()))
                    kept_indices.append(start + int(valid_rows[row]))

        if kept_indices:
            kept_rows = {
                column: [values[index] for index in kept_indices] for column, values in rows.items()
            }
            write_shard(
                output_dir,
                shard_index,
                kept_rows,
                probabilities,
                predictions,
            )
        if skipped_indices:
            skipped_rows = {
                column: [values[index] for index in skipped_indices]
                for column, values in rows.items()
            }
            write_skipped_shard(
                output_dir, shard_index, skipped_rows, skipped_token_counts, max_positions
            )
        processed_marker.parent.mkdir(exist_ok=True)
        processed_marker.write_text("processed\n", encoding="utf-8")
        print(
            f"{args.rbp}: wrote {path.name} ({len(kept_indices)} scored; {len(skipped_indices)} over-length skipped)",
            flush=True,
        )
