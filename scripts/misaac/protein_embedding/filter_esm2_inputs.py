#!/usr/bin/env python3
"""Exclude proteins above an ESM-2 length limit and document every exclusion."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


UNRESOLVED_COLUMNS = [
    "rbp_label",
    "gene_symbol",
    "manifest_alias",
    "source_manifests",
    "genome_builds",
    "clip_protocols",
    "cell_lines",
    "failure_reason",
]


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    header: str | None = None
    sequence: list[str] = []
    for raw_line in path.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(sequence)))
            header, sequence = line[1:], []
        else:
            sequence.append(line.upper())
    if header is not None:
        records.append((header, "".join(sequence)))
    if not records:
        raise ValueError(f"No FASTA records found in {path}")
    return records


def label_from_header(header: str) -> str:
    return header.partition("|")[0]


def write_csv(path: Path, rows: list[dict[str, str]], columns: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", type=Path, default=Path("data/rbp_proteins.fasta"))
    parser.add_argument("--metadata", type=Path, default=Path("data/rbp_proteins_metadata.csv"))
    parser.add_argument("--unresolved", type=Path, default=Path("data/rbp_proteins_unresolved.csv"))
    parser.add_argument(
        "--output-fasta", type=Path, default=Path("data/rbp_proteins_esm2_input.fasta")
    )
    parser.add_argument(
        "--output-metadata", type=Path, default=Path("data/rbp_proteins_esm2_input_metadata.csv")
    )
    parser.add_argument("--max-residues", type=int, default=1022)
    args = parser.parse_args()

    if args.max_residues < 1:
        raise ValueError("--max-residues must be positive")
    records = read_fasta(args.fasta)
    with args.metadata.open(newline="", encoding="utf-8") as handle:
        metadata_reader = csv.DictReader(handle)
        metadata_columns = metadata_reader.fieldnames
        metadata_rows = list(metadata_reader)
    if not metadata_columns:
        raise ValueError(f"No header in {args.metadata}")
    metadata_by_label = {row["rbp_label"]: row for row in metadata_rows}

    if args.unresolved.exists():
        with args.unresolved.open(newline="", encoding="utf-8") as handle:
            unresolved_rows = list(csv.DictReader(handle))
    else:
        unresolved_rows = []
    unresolved_labels = {row["rbp_label"] for row in unresolved_rows}

    eligible: list[tuple[str, str]] = []
    excluded = []
    for header, sequence in records:
        label = label_from_header(header)
        if label not in metadata_by_label:
            raise ValueError(f"FASTA label {label!r} is absent from {args.metadata}")
        if len(sequence) <= args.max_residues:
            eligible.append((header, sequence))
            continue
        excluded.append((label, len(sequence)))
        if label not in unresolved_labels:
            unresolved_rows.append(
                {
                    **metadata_by_label[label],
                    "failure_reason": (
                        f"Sequence length {len(sequence)} exceeds the ESM-2 maximum of "
                        f"{args.max_residues} residues; excluded before embedding."
                    ),
                }
            )

    args.output_fasta.parent.mkdir(parents=True, exist_ok=True)
    with args.output_fasta.open("w", encoding="utf-8") as handle:
        for header, sequence in eligible:
            handle.write(f">{header}\n{sequence}\n")
    eligible_labels = {label_from_header(header) for header, _ in eligible}
    write_csv(
        args.output_metadata,
        [row for row in metadata_rows if row["rbp_label"] in eligible_labels],
        metadata_columns,
    )
    write_csv(args.unresolved, unresolved_rows, UNRESOLVED_COLUMNS)

    print(
        f"ESM-2 preflight: {len(records)} proteins examined; {len(eligible)} eligible; "
        f"{len(excluded)} excluded above {args.max_residues} residues."
    )
    for label, length in excluded:
        print(f"Excluded {label}: {length} residues")


if __name__ == "__main__":
    main()
