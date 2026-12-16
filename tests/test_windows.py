import numpy as np
import pandas as pd
import pytest

from src.data import (
    SITE_LIST_COLS,
    add_windows,
    explode_sites,
    explode_windows,
    extract_window,
    mark_site,
    shifted_window_rows,
    window_radius,
    window_summary,
)
from tests.helpers import SEQS, L, W, flatten, make_rows

SEQ = "ACGTTGCAAC"  # 10 nt


def test_centred_window() -> None:
    assert extract_window(SEQ, 5, 2) == (SEQ[3:8], 2)


@pytest.mark.parametrize(("pos", "clip_index"), [(0, 0), (1, 1), (2, 2)])
def test_shifted_right_at_gene_start(pos: int, clip_index: int) -> None:
    assert extract_window(SEQ, pos, 2) == (SEQ[0:5], clip_index)


@pytest.mark.parametrize(("pos", "clip_index"), [(9, 4), (8, 3), (7, 2)])
def test_shifted_left_at_gene_end(pos: int, clip_index: int) -> None:
    assert extract_window(SEQ, pos, 2) == (SEQ[5:10], clip_index)


def test_gene_exactly_one_window_long() -> None:
    assert extract_window("ACGTA", 4, 2) == ("ACGTA", 4)


def test_gene_shorter_than_window() -> None:
    assert extract_window("ACGT", 1, 2) == (None, None)


def test_radius_zero_is_the_site() -> None:
    assert extract_window(SEQ, 3, 0) == ("T", 0)


@pytest.mark.parametrize("radius", [0, 1, 3, 4])  # 2 * 4 + 1 <= len(SEQ)
def test_window_contains_site_at_clip_index(radius: int) -> None:
    for pos in range(len(SEQ)):
        window, clip_index = extract_window(SEQ, pos, radius)
        assert len(window) == 2 * radius + 1
        assert window[clip_index] == SEQ[pos]
        assert SEQ[pos - clip_index : pos - clip_index + len(window)] == window


@pytest.mark.parametrize(("pos", "radius"), [(-1, 2), (10, 2), (3, -1)])
def test_invalid_input(pos: int, radius: int) -> None:
    with pytest.raises(ValueError):
        extract_window(SEQ, pos, radius)


def test_add_windows_aligned_lists_and_scalars() -> None:
    rows = pd.DataFrame(
        {
            "gene_id": ["g1", "g2", "g3"],
            "seq_col": [SEQ, "ACG", "GGGCCCAAA"],
            "pos_col": [[0, 5, 9], [1], []],
            "is_crosslinked": [[True, True, True], [False], []],
        }
    )
    before = rows.copy()
    out = add_windows(rows, radius=2)

    pd.testing.assert_frame_equal(rows, before)
    pd.testing.assert_frame_equal(out[list(rows.columns)], rows)
    assert list(out.columns) == [*rows.columns, "seq", "clip_index", "window", "length"]
    assert out.at[0, "seq"] == [SEQ[0:5], SEQ[3:8], SEQ[5:10]]
    assert out.at[0, "clip_index"] == [0, 2, 4]
    assert out.at[1, "seq"] == [None] and out.at[1, "clip_index"] == [None]
    assert out.at[2, "seq"] == [] and out.at[2, "clip_index"] == []
    assert (out["window"] == 2).all() and (out["length"] == 5).all()
    for col in ("seq", "clip_index"):
        assert (out[col].map(len) == out["pos_col"].map(len)).all()


def test_mark_site() -> None:
    assert mark_site("ACGTA", 2) == "AC[G]TA"
    assert mark_site("ACGTA", 0) == "[A]CGTA"
    assert mark_site("ACGTA", 4) == "ACGT[A]"


def test_window_summary_and_shifted_rows() -> None:
    rows = pd.DataFrame(
        {
            "seq_col": [SEQ, "ACG", "NNNNNNNNNN"],
            "pos_col": [[0, 5, 9], [1], [4]],
            "is_crosslinked": [[True, True, False], [False], [True]],
        }
    )
    windowed = add_windows(rows, radius=2)
    summary = window_summary(windowed)
    assert summary.loc["centred"].tolist() == [2, 0]
    assert summary.loc["near gene start"].tolist() == [1, 0]
    assert summary.loc["near gene end"].tolist() == [0, 1]
    assert summary.loc["no window"].tolist() == [0, 1]
    assert summary.loc["contains N"].tolist() == [1, 0]
    assert list(shifted_window_rows(windowed)) == [0]


@pytest.mark.parametrize(("length", "radius"), [(1, 0), (21, 10), (101, 50), (1001, 500)])
def test_window_radius(length: int, radius: int) -> None:
    assert window_radius(length) == radius
    assert window_radius(np.int64(length)) == radius


@pytest.mark.parametrize("length", [0, -1, -101, 2, 100])
def test_window_radius_rejects_even_or_non_positive(length: int) -> None:
    with pytest.raises(ValueError, match="positive odd number"):
        window_radius(length)


@pytest.mark.parametrize("length", [101.0, "101", True, None])
def test_window_radius_rejects_non_integers(length: object) -> None:
    with pytest.raises(TypeError, match="must be an integer"):
        window_radius(length)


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
