import numpy as np
import pandas as pd
import pytest

from src.data import (
    add_windows,
    extract_window,
    mark_site,
    shifted_window_rows,
    window_radius,
    window_summary,
)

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
