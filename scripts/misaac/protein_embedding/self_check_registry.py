#!/usr/bin/env python3
"""Validate the committed RBP registry without downloading models or data."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


EXPECTED = {
    "rbp_manifest_availability.csv": (360, 126),
    "rbp_proteins_metadata.csv": (125, 125),
    "rbp_proteins_esm2_input_metadata.csv": (111, 111),
    "rbp_proteins_unresolved.csv": (15, 15),
}


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        raise ValueError(f"Registry file is empty: {path}")
    if "rbp_label" not in rows[0]:
        raise ValueError(f"Registry file has no rbp_label column: {path}")
    return rows


def validate(registry_dir: Path) -> None:
    """Check counts, keys and eligibility relationships of the RBP registry."""
    tables: dict[str, list[dict[str, str]]] = {}
    for name, (expected_rows, expected_labels) in EXPECTED.items():
        rows = read_rows(registry_dir / name)
        labels = {row["rbp_label"] for row in rows}
        if len(rows) != expected_rows or len(labels) != expected_labels:
            raise ValueError(
                f"{name}: expected {expected_rows} rows/{expected_labels} labels, "
                f"found {len(rows)} rows/{len(labels)} labels"
            )
        tables[name] = rows

    manifest_labels = {row["rbp_label"] for row in tables["rbp_manifest_availability.csv"]}
    resolved = {row["rbp_label"] for row in tables["rbp_proteins_metadata.csv"]}
    eligible_rows = tables["rbp_proteins_esm2_input_metadata.csv"]
    eligible = {row["rbp_label"] for row in eligible_rows}
    unresolved = {row["rbp_label"] for row in tables["rbp_proteins_unresolved.csv"]}

    if not eligible <= resolved:
        raise ValueError("Eligible ESM-2 labels are not all resolved protein records")
    if eligible & unresolved:
        raise ValueError("Eligible ESM-2 labels also appear in the unresolved/excluded table")
    if not manifest_labels <= resolved | unresolved:
        raise ValueError("A manifest label is absent from both resolved and unresolved records")
    if any(int(row["sequence_length"]) > 1022 for row in eligible_rows):
        raise ValueError("An ESM-2 eligible record exceeds the 1,022-residue limit")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--registry-dir",
        type=Path,
        default=Path(__file__).resolve().parents[3] / "metadata" / "rbp_registry",
    )
    args = parser.parse_args()
    validate(args.registry_dir)
    print(f"RBP registry validation passed: {args.registry_dir}")


if __name__ == "__main__":
    main()
