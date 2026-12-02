from pathlib import Path

import pandas as pd
import pytest

from src.data import (
    SITE_LIST_COLS,
    check_sites_aligned,
    clean_gene_rows,
    drop_rows_without_sites,
    explode_sites,
    load_split,
    split_path,
)

DROP_COLUMNS = [
    "utr3_coordinates",
    "utr5_coordinates",
    "exon_coordinates",
    "intron_coordinates",
    "full_coordinates",
]


def make_genes() -> pd.DataFrame:
    """Three genes: two sites, no sites, one site."""
    sites = {
        "pos_col": [[5, 9], [], [2]],
        "chrom_col": [["chr1", "chr1"], [], ["chr2"]],
        "start_col": [[105, 109], [], [300]],
        "end_col": [[106, 110], [], [301]],
        "strand_col": [["+", "+"], [], ["-"]],
        "region_col": [["intron", "CDS"], [], ["intron"]],
        "RBP": [["AUH", "AUH"], [], ["AUH"]],
        "is_crosslinked": [[True, False], [], [True]],
    }
    gene = {
        "full_coordinates": ["chr1:100:110:+", "chr1:100:110:+", "chr2:295:305:-"],
        "utr3_coordinates": [[], [], ["chr2:295:297:-"]],
        "utr5_coordinates": [[], [], []],
        "exon_coordinates": [[[100, 110]], [[100, 110]], [[295, 305]]],
        "intron_coordinates": [[], [], []],
    }
    return pd.DataFrame({"gene_id": ["g1", "g2", "g3"], "seq_col": ["A" * 10] * 3, **sites, **gene})


def test_check_sites_aligned_counts_sites() -> None:
    assert list(check_sites_aligned(make_genes())) == [2, 0, 1]


def test_drop_rows_without_sites() -> None:
    genes = make_genes()
    kept = drop_rows_without_sites(genes)
    assert list(kept["gene_id"]) == ["g1", "g3"]
    assert list(kept.index) == [0, 1]
    pd.testing.assert_frame_equal(kept, genes.iloc[[0, 2]].reset_index(drop=True))


def test_clean_gene_rows_drops_rows_and_columns_only() -> None:
    genes = make_genes()
    clean = clean_gene_rows(genes, DROP_COLUMNS)
    expected = genes.iloc[[0, 2]].drop(columns=DROP_COLUMNS).reset_index(drop=True)
    pd.testing.assert_frame_equal(clean, expected)
    assert list(clean.columns) == ["gene_id", "seq_col", *SITE_LIST_COLS]


def test_clean_gene_rows_rejects_missing_column() -> None:
    with pytest.raises(KeyError, match="not_a_column"):
        clean_gene_rows(make_genes(), [*DROP_COLUMNS, "not_a_column"])


def test_clean_gene_rows_rejects_unaligned_lists() -> None:
    genes = make_genes()
    genes.at[2, "strand_col"] = ["-", "-"]
    with pytest.raises(ValueError, match="1 rows have site lists of different lengths"):
        clean_gene_rows(genes, DROP_COLUMNS)


def test_explode_sites_one_row_per_site() -> None:
    sites = explode_sites(make_genes())
    assert len(sites) == 3
    assert list(sites.index) == [0, 1, 2]
    assert list(sites["gene_id"]) == ["g1", "g1", "g3"]
    assert list(sites["pos_col"]) == [5, 9, 2]
    assert list(sites["region_col"]) == ["intron", "CDS", "intron"]
    assert list(sites["is_crosslinked"]) == [True, False, True]
    assert sites["pos_col"].dtype == "int64"
    assert sites["is_crosslinked"].dtype == bool
    assert (sites["seq_col"] == "A" * 10).all()


def test_explode_sites_missing_lists_count_as_empty() -> None:
    genes = make_genes().astype(object)
    for col in SITE_LIST_COLS:
        genes.at[0, col] = None
    sites = explode_sites(genes)
    assert list(sites["gene_id"]) == ["g3"]


def test_explode_sites_rejects_unaligned_lists() -> None:
    genes = make_genes()
    genes.at[0, "RBP"] = ["AUH"]
    with pytest.raises(ValueError, match="1 rows have site lists of different lengths"):
        explode_sites(genes)


def test_load_split_roundtrip(tmp_path: Path) -> None:
    path = split_path(tmp_path, "AUH", 1, "val")
    assert path == tmp_path / "AUH" / "rep1_val.parquet"
    path.parent.mkdir()
    make_genes().to_parquet(path)

    genes = load_split(tmp_path, "AUH", 1, "val", columns=["gene_id", "pos_col"])
    assert list(genes.columns) == ["gene_id", "pos_col"]
    assert len(explode_sites(genes, list_cols=["pos_col"])) == 3


def test_load_split_missing_file(tmp_path: Path) -> None:
    with pytest.raises(FileNotFoundError, match="No test split for AUH replicate 2"):
        load_split(tmp_path, "AUH", 2, "test")
