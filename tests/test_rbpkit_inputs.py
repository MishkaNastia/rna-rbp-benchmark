"""Helpers that read rbpkit's own input files: its GTF tracks, its coordinates, its genome.

``notebooks/01_dataset.ipynb`` is their only caller; the data they read are not public, so
everything here is synthetic: a two-gene genome, one gene per strand, and the gene rows and
GTF lines rbpkit would have written for it.
"""

from pathlib import Path

import pandas as pd
import pytest

from src.data import GTF_COLUMNS, expected_site_offset, gene_spans, read_gtf
from src.verify.common import Check
from src.verify.genome import Genome, check_gene_sequences, oriented

#: One chromosome, long enough for two genes with room on both sides.
CHROM = "ACGTTGCAAGGCTTACGATCAGGCTTACGGATCCATTGCAAGGCTTACGATCAGGTTACGGA"
#: chrom, start, end, strand of the two synthetic genes.
SPANS = {"gPlus": ("chr1", 10, 30, "+"), "gMinus": ("chr1", 40, 58, "-")}


def write_fasta(path: Path, sequences: dict[str, str], width: int) -> Path:
    """Write a FASTA file with ``width`` bases per line, and its ``.fai`` index."""
    index = []
    with path.open("wb") as handle:
        for name, seq in sequences.items():
            handle.write(f">{name}\n".encode())
            offset = handle.tell()
            for i in range(0, len(seq), width):
                handle.write(f"{seq[i : i + width]}\n".encode())
            index.append(f"{name}\t{len(seq)}\t{offset}\t{width}\t{width + 1}\n")
    Path(f"{path}.fai").write_text("".join(index))
    return path


@pytest.fixture
def fasta(tmp_path: Path) -> Path:
    """The synthetic chromosome, wrapped at 7 bases so slices cross line breaks."""
    return write_fasta(tmp_path / "genome.fa", {"chr1": CHROM}, width=7)


def gene_rows(offsets: dict[str, list[int]] | None = None) -> pd.DataFrame:
    """rbpkit gene rows for :data:`SPANS`, with sites at the given offsets into ``seq_col``."""
    offsets = offsets or {"gPlus": [0, 5, 19], "gMinus": [1, 17]}
    rows = []
    for gene, (chrom, start, end, strand) in SPANS.items():
        sequence = oriented(CHROM[start:end], strand)
        positions = offsets[gene]
        starts = [p + start if strand == "+" else end - 1 - p for p in positions]
        rows.append(
            {
                "gene_id": gene,
                "seq_col": sequence,
                "full_coordinates": f"{chrom}:{start}:{end}:{strand}",
                "pos_col": positions,
                "start_col": starts,
                "end_col": [s + 1 for s in starts],
                "chrom_col": [chrom] * len(positions),
                "strand_col": [strand] * len(positions),
                "is_crosslinked": [True] * len(positions),
            }
        )
    return pd.DataFrame(rows)


def failed(checks: list[Check]) -> list[str]:
    """Names of the checks that did not pass."""
    return [check.name for check in checks if not check.passed]


# Genome access and orientation


@pytest.mark.parametrize("width", [4, 7, 60])
def test_genome_sequence_reads_a_slice_across_line_breaks(tmp_path: Path, width: int) -> None:
    genome = Genome(write_fasta(tmp_path / "g.fa", {"chr1": CHROM}, width))
    assert genome.sequence("chr1", 0, len(CHROM)) == CHROM
    assert genome.sequence("chr1", 10, 30) == CHROM[10:30]
    assert genome.sequence("chr1", 7, 8) == CHROM[7:8]


def test_genome_sequence_clips_at_the_ends(fasta: Path) -> None:
    genome = Genome(fasta)
    assert genome.sequence("chr1", -5, 3) == CHROM[:3]
    assert genome.sequence("chr1", len(CHROM) - 2, len(CHROM) + 10) == CHROM[-2:]
    assert genome.sequence("chr1", 5, 5) == ""
    with pytest.raises(KeyError):
        genome.sequence("chrZ", 0, 1)


def test_oriented_reverse_complements_only_the_minus_strand() -> None:
    assert oriented("ACGTn", "+") == "ACGTn"
    assert oriented("ACGTn", "-") == "nACGT"
    assert oriented(oriented(CHROM, "-"), "-") == CHROM


# The site offset, from the coordinates


def test_gene_spans_splits_the_four_fields() -> None:
    spans = gene_spans(pd.Series(["chr1:10:30:+", "chrX:40:58:-"]))
    assert list(spans.columns) == ["chrom", "start", "end", "strand"]
    assert spans["start"].tolist() == [10, 40]
    assert spans["end"].tolist() == [30, 58]
    assert spans["strand"].tolist() == ["+", "-"]


def test_gene_spans_refuses_a_malformed_value() -> None:
    with pytest.raises(ValueError, match="chrom:start:end:strand"):
        gene_spans(pd.Series(["chr1:10:30"]))


def test_expected_site_offset_matches_pos_col_on_both_strands() -> None:
    sites = gene_rows().explode(["pos_col", "start_col", "end_col"], ignore_index=True)
    sites = sites.astype({"pos_col": "int64", "start_col": "int64", "end_col": "int64"})
    assert expected_site_offset(sites).tolist() == sites["pos_col"].tolist()


def test_expected_site_offset_notices_a_shifted_coordinate() -> None:
    sites = gene_rows().explode(["pos_col", "start_col", "end_col"], ignore_index=True)
    sites = sites.astype({"pos_col": "int64", "start_col": "int64", "end_col": "int64"})
    sites.loc[0, ["start_col", "end_col"]] = [sites.at[0, "start_col"] + 3, sites.at[0, "end_col"]]
    assert (expected_site_offset(sites) != sites["pos_col"]).sum() == 1


# The gene rows against the genome


def test_check_gene_sequences_passes_on_correct_rows(fasta: Path) -> None:
    checks = check_gene_sequences(gene_rows(), fasta, n_sites=2, n_genes=2)
    assert failed(checks) == []
    names = [check.name for check in checks]
    assert "gene sequences: pos_col = rbpkit's formula (5 of 5)" in names
    assert "gene sequences: + strand: seq_col = genome span read on the strand (1 of 1)" in names
    assert "gene sequences: - strand: seq_col = genome span read on the strand (1 of 1)" in names


@pytest.mark.parametrize(
    ("change", "rule"),
    [
        ("offset", "gene sequences: pos_col = rbpkit's formula (3 of 5)"),
        ("outside", "gene sequences: 0 <= pos_col < len(seq_col) (4 of 5)"),
        (
            "unoriented",
            "gene sequences: - strand: seq_col = genome span read on the strand (0 of 1)",
        ),
    ],
)
def test_check_gene_sequences_finds_a_broken_claim(fasta: Path, change: str, rule: str) -> None:
    rows = gene_rows()
    positions = list(rows["pos_col"])
    if change == "offset":  # a minus-strand gene whose pos_col was not reversed
        positions[1] = [len(rows.at[1, "seq_col"]) - 1 - p for p in positions[1]]
    elif change == "outside":
        positions[0] = [*positions[0][:-1], 999]
    else:  # seq_col stored on the + strand instead of the gene's
        rows.loc[1, "seq_col"] = oriented(rows.at[1, "seq_col"], "-")
    rows["pos_col"] = positions
    assert rule in failed(check_gene_sequences(rows, fasta, n_sites=2, n_genes=2))


def test_check_gene_sequences_needs_its_columns(fasta: Path) -> None:
    with pytest.raises(KeyError, match="seq_col"):
        check_gene_sequences(gene_rows().drop(columns="seq_col"), fasta)


# The GTF tracks


def test_read_gtf_expands_the_attributes(tmp_path: Path) -> None:
    path = tmp_path / "rep1_val.gtf"
    path.write_text(
        "#columns: seqname\tsource\tfeature\n"
        'chr1\trbpkit\tsite\t825728\t825728\t0\t-\t.\tgene_id "ENSG1.10"; rbp "AUH"; '
        'replicate "1"; region "intron"; is_crosslink "true";\n'
        'chr2\trbpkit\tsite\t12\t12\t0\t+\t.\tgene_id "ENSG2.3"; rbp "AUH"; '
        'replicate "2"; region "CDS"; is_crosslink "false";\n'
    )
    table = read_gtf(path)
    assert list(table.columns)[:8] == list(GTF_COLUMNS[:8])
    assert table["start"].tolist() == [825728, 12]
    assert table["gene_id"].tolist() == ["ENSG1.10", "ENSG2.3"]
    assert table["replicate"].tolist() == ["1", "2"]
    assert table["is_crosslink"].tolist() == ["true", "false"]


def test_read_gtf_returns_an_empty_table_for_a_header_only_file(tmp_path: Path) -> None:
    path = tmp_path / "empty.gtf"
    path.write_text("#columns: seqname\tsource\n#attributes: gene_id\n")
    table = read_gtf(path)
    assert table.empty
    assert "attribute" not in table.columns
