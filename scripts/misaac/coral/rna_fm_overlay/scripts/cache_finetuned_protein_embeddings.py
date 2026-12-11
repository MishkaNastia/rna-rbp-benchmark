"""Cache CORAL's LoRA-adapted ESM-2 last hidden state for unique proteins.

This runs only the protein encoder after merging CORAL's released LoRA adapter.
The output deliberately contains the *unprojected* ESM-2 token states, so it
can later be supplied to ``CoralPretraining(..., protein_hidden_states=...)``.
It is not a mean-pooled protein embedding: CORAL needs every token state for
cross-attention with each RNA sequence.
"""

import argparse
import hashlib
import json
import random
import sys
from pathlib import Path

import pandas as pd
import torch
from peft import PeftModel
from transformers import AutoTokenizer

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from coral import paths
from coral.model import CoralConfig, CoralPretraining


# ESM-2's tokenizer explicitly supports these non-canonical amino-acid tokens.
# In particular, X is an unknown residue—not malformed input—and is present in
# the official CORAL folds.
PROTEIN_ALPHABET = frozenset("ACDEFGHIKLMNPQRSTVWYXBZUO")
SCHEMA_VERSION = 1


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    input_group = parser.add_mutually_exclusive_group(required=True)
    input_group.add_argument("--input-csv",
                             help="CSV containing Protein_id and Prot_seqs columns; repeated identical proteins are deduplicated")
    input_group.add_argument("--input-fasta",
                             help="FASTA whose record IDs become Protein_id values; text after the first '|' is retained as source metadata")
    parser.add_argument("--output", required=True,
                        help="Output .pt cache path")
    parser.add_argument("--weights", default=str(paths.checkpoint(9)),
                        help="CORAL LoRA checkpoint directory")
    parser.add_argument("--rna-encoder", default=str(paths.DNABERT_DIR),
                        help="DNABERT-2 local path; loaded only to reconstruct the CORAL checkpoint")
    parser.add_argument("--protein-encoder", default=paths.PROTEIN_ENCODER,
                        help="ESM-2 checkpoint (HF hub ID or local path)")
    parser.add_argument("--batch-size", type=int, default=4)
    parser.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    parser.add_argument("--max-protein-length", type=int, default=1250,
                        help="Maximum amino-acid residues before ESM special tokens")
    parser.add_argument("--seed", type=int, default=42)
    return parser.parse_args()


def validate_proteins(proteins: pd.DataFrame, max_protein_length: int) -> pd.DataFrame:
    required = {"Protein_id", "Prot_seqs"}
    missing = required - set(proteins.columns)
    if missing:
        raise ValueError(f"Missing required columns: {sorted(missing)}")
    columns = ["Protein_id", "Prot_seqs"]
    if "source_fasta_header" in proteins:
        columns.append("source_fasta_header")
    proteins = proteins.loc[:, columns].copy()
    if proteins.empty:
        raise ValueError("input contains no proteins")
    conflicting = proteins.groupby("Protein_id", dropna=False)["Prot_seqs"].nunique(dropna=False)
    conflicting = conflicting[conflicting > 1]
    if not conflicting.empty:
        raise ValueError(
            "each Protein_id must map to exactly one sequence; conflicting ID: "
            f"{conflicting.index[0]}"
        )
    proteins = proteins.drop_duplicates("Protein_id", keep="first").reset_index(drop=True)
    for index, row in proteins.iterrows():
        protein_id, sequence = row["Protein_id"], row["Prot_seqs"]
        if not isinstance(protein_id, str) or not protein_id.strip():
            raise ValueError(f"Protein_id at row {index} must be a nonempty string")
        if not isinstance(sequence, str) or not sequence:
            raise ValueError(f"Prot_seqs at row {index} must be a nonempty string")
        if len(sequence) > max_protein_length:
            raise ValueError(
                f"Prot_seqs at row {index} has length {len(sequence)}, above "
                f"the limit {max_protein_length}"
            )
        invalid = set(sequence) - PROTEIN_ALPHABET
        if invalid:
            raise ValueError(f"Prot_seqs at row {index} contains invalid symbols: {''.join(sorted(invalid))}")
    return proteins


def read_proteins_csv(path: Path, max_protein_length: int) -> pd.DataFrame:
    return validate_proteins(pd.read_csv(path), max_protein_length)


def read_proteins_fasta(path: Path, max_protein_length: int) -> pd.DataFrame:
    records = []
    header = None
    sequence_parts = []
    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(sequence_parts)))
                header = line[1:]
                sequence_parts = []
            else:
                if header is None:
                    raise ValueError("FASTA sequence appeared before its first header")
                sequence_parts.append(line)
    if header is not None:
        records.append((header, "".join(sequence_parts)))
    if not records:
        raise ValueError("input FASTA contains no records")

    proteins = pd.DataFrame(
        {
            "Protein_id": [header.split()[0].split("|")[0] for header, _ in records],
            "Prot_seqs": [sequence for _, sequence in records],
            "source_fasta_header": [header for header, _ in records],
        }
    )
    return validate_proteins(proteins, max_protein_length)


def main() -> None:
    args = parse_args()
    if args.batch_size < 1:
        raise ValueError("batch-size must be positive")
    if args.max_protein_length < 1:
        raise ValueError("max-protein-length must be positive")

    torch.manual_seed(args.seed)
    random.seed(args.seed)
    input_path = Path(args.input_fasta or args.input_csv)
    input_format = "fasta" if args.input_fasta else "csv"
    proteins = (
        read_proteins_fasta(input_path, args.max_protein_length)
        if args.input_fasta else read_proteins_csv(input_path, args.max_protein_length)
    )

    tokenizer = AutoTokenizer.from_pretrained(args.protein_encoder, trust_remote_code=True)
    config = CoralConfig(
        rna_encoder_checkpoint=args.rna_encoder,
        protein_encoder_checkpoint=args.protein_encoder,
    )
    print("Loading CORAL and merging its LoRA checkpoint...")
    base_model = CoralPretraining(config=config)
    model = PeftModel.from_pretrained(base_model, args.weights).merge_and_unload()

    # Only the ESM-2 trunk is needed for this operation.  Avoid moving CORAL's
    # RNA encoder and cross-attention stack to the GPU.
    protein_encoder = model.bert.protein_encoder.to(args.device).eval()
    embeddings: dict[str, dict[str, object]] = {}
    with torch.inference_mode():
        for start in range(0, len(proteins), args.batch_size):
            frame = proteins.iloc[start:start + args.batch_size]
            tokenized = tokenizer(
                frame["Prot_seqs"].tolist(),
                padding=True,
                truncation=False,
                return_tensors="pt",
            )
            inputs = {
                "input_ids": tokenized["input_ids"].to(args.device),
                "attention_mask": tokenized["attention_mask"].to(args.device),
            }
            states = protein_encoder(**inputs).last_hidden_state
            for row_index, (_, row) in enumerate(frame.iterrows()):
                length = int(inputs["attention_mask"][row_index].sum().item())
                sequence = row["Prot_seqs"]
                entry = {
                    "last_hidden_state": states[row_index, :length].cpu(),
                    "attention_mask": torch.ones(length, dtype=torch.long),
                    "input_ids": inputs["input_ids"][row_index, :length].cpu(),
                    "sequence_sha256": hashlib.sha256(sequence.encode()).hexdigest(),
                }
                if "source_fasta_header" in row:
                    entry["source_fasta_header"] = row["source_fasta_header"]
                embeddings[row["Protein_id"]] = entry

    payload = {
        "schema_version": SCHEMA_VERSION,
        "model": {
            "adapter_checkpoint": str(Path(args.weights).resolve()),
            "protein_encoder": str(args.protein_encoder),
            "hidden_size": int(protein_encoder.config.hidden_size),
            "max_protein_length": args.max_protein_length,
            "unprojected": True,
        },
        "input": {
            "path": str(input_path.resolve()),
            "format": input_format,
            "protein_count": len(embeddings),
        },
        "embedding_config": {
            "batch_size": args.batch_size,
            "device": str(args.device),
            "seed": args.seed,
            "truncation": False,
        },
        "embeddings": embeddings,
    }
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    torch.save(payload, output)
    manifest = output.with_suffix(output.suffix + ".json")
    manifest.write_text(json.dumps({
        "schema_version": SCHEMA_VERSION,
        "cache": str(output),
        "protein_count": len(embeddings),
        "protein_ids": sorted(embeddings),
        "input": payload["input"],
        "embedding_config": payload["embedding_config"],
        "model": payload["model"],
    }, indent=2) + "\n")
    print(f"Saved {len(embeddings)} unprojected protein embeddings to {output}")
    print(f"Saved cache manifest to {manifest}")


if __name__ == "__main__":
    main()
