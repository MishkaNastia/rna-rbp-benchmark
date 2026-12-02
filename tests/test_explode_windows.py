"""Exploding windowed gene rows into site rows (`explode_windows`)."""

import pandas as pd
import pytest

from src.data import (
    SITE_LIST_COLS,
    add_windows,
    explode_sites,
    explode_windows,
    extract_window,
)
from tests.helpers import SEQS, L, W, flatten, make_rows


@pytest.fixture
def rows() -> pd.DataFrame:
    return add_windows(make_rows(), W)


@pytest.fixture
def expected(rows: pd.DataFrame) -> list[dict]:
    return flatten(rows)


def test_rejects_unaligned_lists(rows: pd.DataFrame) -> None:
    rows.at[0, "clip_index"] = rows.at[0, "clip_index"][:-1]
    with pytest.raises(ValueError, match="different lengths"):
        explode_windows(rows)


def test_rejects_seq_and_clip_index_disagreeing(rows: pd.DataFrame) -> None:
    rows.at[0, "clip_index"] = [None, *rows.at[0, "clip_index"][1:]]
    with pytest.raises(ValueError, match="disagree"):
        explode_windows(rows)


def test_row_counts(rows: pd.DataFrame) -> None:
    result = explode_windows(rows)
    n_sites = rows["pos_col"].map(len).sum()
    assert len(result.sites) + len(result.invalid) == n_sites == 8
    assert len(result.invalid) == 2
    assert list(result.sites.index) == list(range(6))
    assert list(result.invalid.index) == [0, 1]


def test_scalars_and_dtypes(rows: pd.DataFrame) -> None:
    sites = explode_windows(rows).sites
    assert (sites["window"] == W).all()
    assert (sites["length"] == L).all()
    for col in ["pos_col", "start_col", "end_col", "clip_index", "window", "length"]:
        assert sites[col].dtype == "int64", col
    assert sites["is_crosslinked"].dtype == bool
    for col in ["gene_id", "chrom_col", "strand_col", "region_col", "RBP", "seq"]:
        assert sites[col].dtype == "str", col


def test_metadata_preserved_and_seq_col_dropped(rows: pd.DataFrame, expected: list[dict]) -> None:
    sites = explode_windows(rows).sites
    valid = [record for record in expected if record["seq"] is not None]
    assert "seq_col" not in sites.columns
    assert list(sites.columns) == [col for col in rows.columns if col != "seq_col"]
    assert list(sites["gene_id"]) == [record["gene_id"] for record in valid]
    assert list(sites["dataset"]) == [record["dataset"] for record in valid]
    for col in SITE_LIST_COLS:
        assert list(sites[col]) == [record[col] for record in valid], col


def test_position_sequence_correspondence(rows: pd.DataFrame) -> None:
    sites = explode_windows(rows).sites
    for gene, pos, seq, clip_index in sites[["gene_id", "pos_col", "seq", "clip_index"]].values:
        gene_seq = SEQS[gene]
        assert seq[clip_index] == gene_seq[pos]
        assert seq == gene_seq[pos - clip_index : pos - clip_index + L]


def test_labels_preserved(rows: pd.DataFrame, expected: list[dict]) -> None:
    sites = explode_windows(rows).sites
    valid = [record for record in expected if record["seq"] is not None]
    assert list(sites["is_crosslinked"]) == [record["is_crosslinked"] for record in valid]
    assert sites["is_crosslinked"].sum() == 3
    assert (~sites["is_crosslinked"]).sum() == 3


def test_invalid_window_accounting(rows: pd.DataFrame) -> None:
    invalid = explode_windows(rows).invalid
    n_none = sum(window is None for windows in rows["seq"] for window in windows)
    assert len(invalid) == n_none
    assert list(invalid["gene_id"]) == ["g2", "g2"]
    assert list(invalid["pos_col"]) == [2, 4]
    assert list(invalid["is_crosslinked"]) == [True, False]
    assert invalid["seq"].isna().all() and invalid["clip_index"].isna().all()


def test_sequence_lengths_and_clip_index_bounds(rows: pd.DataFrame) -> None:
    sites = explode_windows(rows).sites
    assert (sites["seq"].str.len() == L).all()
    assert sites["clip_index"].between(0, L - 1).all()
    assert {0, W, L - 1} <= set(sites["clip_index"])  # shifted at both ends and centred


def test_window_then_explode_equals_explode_then_window() -> None:
    """Regression: the new order (window rows, then explode) gives the old order's result."""
    raw = make_rows()
    new = explode_windows(add_windows(raw, W)).sites

    old = explode_sites(raw)
    pairs = [extract_window(s, p, W) for s, p in zip(old["seq_col"], old["pos_col"], strict=True)]
    old = old.assign(
        seq=[window for window, _ in pairs],
        clip_index=[clip for _, clip in pairs],
        window=W,
        length=L,
    )
    old = old[old["seq"].notna()].drop(columns="seq_col").reset_index(drop=True)
    old = old[new.columns].astype(new.dtypes.to_dict())

    pd.testing.assert_frame_equal(new, old)
