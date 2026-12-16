"""Tests for the protein embedding stage (CPU, no model, no real data)."""

from __future__ import annotations

import csv
from pathlib import Path

import pytest

from src.embedding.prott5 import RARE_AMINO_ACIDS, load_protein_list, read_fasta, write_music_table

FASTA = """\
>AARS|gene=AARS1|uniprot=P49588
MDST
LTAS
>FUS|gene=FUS|uniprot=P35637
MASNDY
"""

METADATA_ROWS = [
    {"rbp_label": "AARS", "gene_symbol": "AARS1", "sequence_length": "8"},
    {"rbp_label": "FUS", "gene_symbol": "FUS", "sequence_length": "6"},
]


def write_metadata(path: Path, rows: list[dict[str, str]]) -> Path:
    """Write ``rows`` as the protein metadata CSV and return its path."""
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return path


@pytest.fixture
def protein_files(tmp_path: Path) -> tuple[Path, Path]:
    """A matching (metadata, FASTA) pair of two short proteins."""
    fasta = tmp_path / "proteins.fasta"
    fasta.write_text(FASTA, encoding="utf-8")
    return write_metadata(tmp_path / "proteins.csv", METADATA_ROWS), fasta


def test_read_fasta_joins_wrapped_lines(protein_files: tuple[Path, Path]) -> None:
    _, fasta = protein_files
    assert read_fasta(fasta) == {"AARS": "MDSTLTAS", "FUS": "MASNDY"}


def test_read_fasta_rejects_duplicate_label(tmp_path: Path) -> None:
    fasta = tmp_path / "dup.fasta"
    fasta.write_text(">AARS|gene=AARS1\nMD\n>AARS|gene=AARS1\nMD\n", encoding="utf-8")
    with pytest.raises(ValueError, match="Duplicate label"):
        read_fasta(fasta)


def test_read_fasta_rejects_empty_file(tmp_path: Path) -> None:
    empty = tmp_path / "empty.fasta"
    empty.write_text("", encoding="utf-8")
    with pytest.raises(ValueError, match="No FASTA record"):
        read_fasta(empty)


def test_load_protein_list_keeps_metadata_order(protein_files: tuple[Path, Path]) -> None:
    metadata, fasta = protein_files
    proteins = load_protein_list(metadata, fasta)
    assert [row["rbp_label"] for row in proteins] == ["AARS", "FUS"]
    assert proteins[0]["sequence"] == "MDSTLTAS"
    assert proteins[0]["gene_symbol"] == "AARS1"


def test_load_protein_list_rejects_missing_protein(tmp_path: Path, protein_files) -> None:
    _, fasta = protein_files
    metadata = write_metadata(
        tmp_path / "extra.csv",
        [*METADATA_ROWS, {"rbp_label": "QKI", "gene_symbol": "QKI", "sequence_length": "3"}],
    )
    with pytest.raises(ValueError, match="different proteins"):
        load_protein_list(metadata, fasta)


def test_load_protein_list_rejects_length_mismatch(tmp_path: Path, protein_files) -> None:
    _, fasta = protein_files
    rows = [dict(row) for row in METADATA_ROWS]
    rows[0]["sequence_length"] = "7"
    with pytest.raises(ValueError, match="metadata says 7 residues"):
        load_protein_list(write_metadata(tmp_path / "bad.csv", rows), fasta)


def test_write_music_table_uses_species_prefix(tmp_path: Path, protein_files) -> None:
    metadata, fasta = protein_files
    out = tmp_path / "rbp_sequences.tsv"
    write_music_table(load_protein_list(metadata, fasta), out, "HUMAN")
    lines = out.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "p_id\tprotein"
    assert lines[1] == "HUMAN_AARS\tMDSTLTAS"


def test_rare_amino_acids_map_to_x() -> None:
    assert RARE_AMINO_ACIDS.sub("X", "MUZOBK") == "MXXXXK"
