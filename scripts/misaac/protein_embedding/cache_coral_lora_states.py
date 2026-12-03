#!/usr/bin/env python3
"""Run CORAL's LoRA-adapted ESM-2 token-state cache on the selected proteins.

This is deliberately a thin wrapper around CORAL's canonical cache script. It
does not recreate CORAL's model-loading or LoRA-merging logic in this benchmark
repository. CORAL writes unprojected token states for cross-attention, not
mean-pooled protein vectors.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path


def build_command(args: argparse.Namespace) -> list[str]:
    """Build the canonical CORAL cache invocation from explicit user inputs."""
    cache_script = args.coral_repo / "scripts" / "cache_finetuned_protein_embeddings.py"
    if not cache_script.is_file():
        raise ValueError(f"CORAL cache script not found: {cache_script}")

    command = [
        sys.executable,
        str(cache_script),
        "--input-fasta",
        str(args.input_fasta),
        "--output",
        str(args.output),
    ]
    for flag, value in (
        ("--weights", args.weights),
        ("--rna-encoder", args.rna_encoder),
        ("--protein-encoder", args.protein_encoder),
        ("--batch-size", args.batch_size),
        ("--device", args.device),
    ):
        if value is not None:
            command.extend([flag, str(value)])
    return command


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--coral-repo", type=Path, required=True)
    parser.add_argument("--input-fasta", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--weights")
    parser.add_argument("--rna-encoder")
    parser.add_argument("--protein-encoder")
    parser.add_argument("--batch-size", type=int)
    parser.add_argument("--device")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()

    command = build_command(args)
    print("CORAL LoRA cache command:")
    print(" ".join(command))
    if not args.dry_run:
        subprocess.run(command, check=True)


if __name__ == "__main__":
    main()
