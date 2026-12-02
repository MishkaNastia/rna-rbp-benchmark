"""Cut fixed-length sequence windows around sites, on the gene-level rows (before exploding).

Working on the rows keeps one copy of each gene sequence: only the short windows are
stored per site. A window has length ``2 * radius + 1`` and is centred on the site when
the gene has enough sequence on both sides. Near a gene end it is shifted inwards so the
length stays the same, and ``clip_index`` records where the site ended up. Genes shorter
than one window get ``None`` for that site, so the lists stay aligned with ``pos_col``.

After windowing, :func:`explode_windows` drops ``seq_col`` and explodes the site lists,
so only the windows are repeated per site.
"""

from __future__ import annotations

import numbers
from collections.abc import Sequence
from dataclasses import dataclass

import pandas as pd

from src.data.sites import SITE_LIST_COLS, check_sites_aligned, explode_sites

#: Site lists after :func:`add_windows`: the rbpkit site lists plus ``seq`` and ``clip_index``.
WINDOW_LIST_COLS: tuple[str, ...] = (*SITE_LIST_COLS, "seq", "clip_index")

_WINDOW_SITE_DTYPES: dict[str, str] = {
    "pos_col": "int64",
    "chrom_col": "str",
    "start_col": "int64",
    "end_col": "int64",
    "strand_col": "str",
    "region_col": "str",
    "RBP": "str",
    "is_crosslinked": "bool",
    "seq": "str",
    "clip_index": "int64",
    "window": "int64",
    "length": "int64",
}


def window_radius(length: int) -> int:
    """Window radius W of a sequence length L = 2W + 1 (``data.length``).

    Parameters
    ----------
    length : int
        Sequence length: a positive odd integer, so the site sits in the middle.

    Returns
    -------
    int
        ``(length - 1) // 2``.

    Raises
    ------
    TypeError
        If ``length`` is not an integer.
    ValueError
        If ``length`` is not positive or is even.
    """
    if isinstance(length, bool) or not isinstance(length, numbers.Integral):
        raise TypeError(
            f"Sequence length must be an integer, got {type(length).__name__} {length!r}"
        )
    if length < 1 or length % 2 == 0:
        raise ValueError(
            f"Sequence length must be a positive odd number (L = 2W + 1), got {length}"
        )
    return (int(length) - 1) // 2


def extract_window(seq: str, pos: int, radius: int) -> tuple[str | None, int | None]:
    """Window of ``2 * radius + 1`` nt around ``seq[pos]``, shifted inwards at the ends.

    Parameters
    ----------
    seq : str
        Gene sequence, already strand-oriented (``seq_col``).
    pos : int
        0-based index of the site in ``seq`` (``pos_col``).
    radius : int
        Requested nucleotides on each side of the site (W), at least 0.

    Returns
    -------
    window : str or None
        ``seq[start:start + 2 * radius + 1]``. ``None`` if ``seq`` is shorter than that.
    clip_index : int or None
        Index of the site in ``window`` (``window[clip_index] == seq[pos]``). Equal to
        ``radius`` when the window is centred. ``None`` if ``window`` is ``None``.

    Raises
    ------
    ValueError
        If ``radius`` is negative or ``pos`` is outside ``seq``.
    """
    if radius < 0:
        raise ValueError(f"Window radius must be >= 0, got {radius}")
    if not 0 <= pos < len(seq):
        raise ValueError(f"Position {pos} is outside a sequence of length {len(seq)}")
    length = 2 * radius + 1
    if len(seq) < length:
        return None, None
    start = min(max(pos - radius, 0), len(seq) - length)
    return seq[start : start + length], pos - start


def add_windows(
    rows: pd.DataFrame,
    radius: int,
    seq_col: str = "seq_col",
    pos_col: str = "pos_col",
) -> pd.DataFrame:
    """Add sequence windows for every site of every row, as lists aligned with ``pos_col``.

    Parameters
    ----------
    rows : pandas.DataFrame
        Cleaned gene-level rows (:func:`src.data.sites.clean_gene_rows`): one sequence
        and a list of site positions per row.
    radius : int
        Window radius W (``window_radius(cfg.data.length)``).
    seq_col : str, default "seq_col"
        Column with the gene sequence.
    pos_col : str, default "pos_col"
        List column with the 0-based site positions in ``seq_col``.

    Returns
    -------
    pandas.DataFrame
        ``rows`` (not modified) plus ``seq`` (list of windows) and ``clip_index`` (list of
        site indices in the windows), both aligned with ``pos_col``, and the scalars
        ``window`` (= W) and ``length`` (= 2W + 1). See :func:`extract_window`.

    Raises
    ------
    ValueError
        If ``radius`` is negative or a position is outside its sequence.
    """
    radius = int(radius)
    windows: list[list[str | None]] = []
    clip_indices: list[list[int | None]] = []
    for seq, positions in zip(rows[seq_col], rows[pos_col], strict=True):
        pairs = [extract_window(seq, int(pos), radius) for pos in positions]
        windows.append([window for window, _ in pairs])
        clip_indices.append([clip for _, clip in pairs])
    return rows.assign(
        seq=pd.Series(windows, index=rows.index, dtype=object),
        clip_index=pd.Series(clip_indices, index=rows.index, dtype=object),
        window=radius,
        length=2 * radius + 1,
    )


@dataclass(frozen=True)
class WindowSites:
    """Result of :func:`explode_windows`.

    Attributes
    ----------
    sites : pandas.DataFrame
        One row per site with a window, index ``0..n-1``.
    invalid : pandas.DataFrame
        Sites without a window (gene shorter than ``length``), same columns, ``seq`` and
        ``clip_index`` are ``None``. Kept as a record, not used further.
    """

    sites: pd.DataFrame
    invalid: pd.DataFrame


def explode_windows(
    rows: pd.DataFrame,
    list_cols: Sequence[str] = WINDOW_LIST_COLS,
    drop_columns: Sequence[str] = ("seq_col",),
) -> WindowSites:
    """One row per site with its window: check, drop the gene sequence, explode, split off invalid.

    Parameters
    ----------
    rows : pandas.DataFrame
        Gene-level rows from :func:`add_windows`.
    list_cols : sequence of str, default WINDOW_LIST_COLS
        Aligned list columns to explode together.
    drop_columns : sequence of str, default ("seq_col",)
        Columns removed before exploding, so they are not repeated per site. Missing
        ones are ignored.

    Returns
    -------
    WindowSites
        ``sites``: sites with a window; ``invalid``: sites without. Other columns
        (``gene_id``, ``window``, ``length``, ...) are kept on every site. Types:
        ``pos_col``, ``start_col``, ``end_col``, ``clip_index``, ``window``, ``length``
        int64; ``is_crosslinked`` bool; ``seq`` and the other site columns str
        (``seq`` and ``clip_index`` stay ``None`` in ``invalid``).

    Raises
    ------
    ValueError
        If the lists of a row differ in length, or ``seq`` and ``clip_index`` disagree
        on which sites have no window.
    """
    list_cols = list(list_cols)
    check_sites_aligned(rows, list_cols)
    rows = rows.drop(columns=[col for col in drop_columns if col in rows.columns])
    exploded = explode_sites(rows, list_cols)

    no_window = exploded["seq"].isna()
    if not no_window.equals(exploded["clip_index"].isna()):
        raise ValueError("seq and clip_index disagree on which sites have no window")

    dtypes = {col: dtype for col, dtype in _WINDOW_SITE_DTYPES.items() if col in exploded}
    sites = exploded[~no_window].reset_index(drop=True).astype(dtypes)
    invalid_dtypes = {
        col: dtype for col, dtype in dtypes.items() if col not in ("seq", "clip_index")
    }
    invalid = exploded[no_window].reset_index(drop=True).astype(invalid_dtypes)
    return WindowSites(sites=sites, invalid=invalid)


def mark_site(window: str, clip_index: int) -> str:
    """The window with its site in brackets, e.g. ``"AC[G]TA"``, for display.

    Parameters
    ----------
    window : str
        A window from ``seq``.
    clip_index : int
        Index of the site in ``window``.

    Returns
    -------
    str
        ``window[:clip_index] + "[" + window[clip_index] + "]" + window[clip_index + 1:]``.
    """
    return f"{window[:clip_index]}[{window[clip_index]}]{window[clip_index + 1 :]}"


def window_summary(rows: pd.DataFrame) -> pd.DataFrame:
    """Count sites per window position and label, on rows from :func:`add_windows`.

    Parameters
    ----------
    rows : pandas.DataFrame
        Gene-level rows with ``seq``, ``clip_index``, ``window`` and ``is_crosslinked``.

    Returns
    -------
    pandas.DataFrame
        Columns ``positive`` and ``negative``. Rows: ``centred`` (``clip_index == W``),
        ``near gene start`` (``< W``), ``near gene end`` (``> W``), ``no window`` (gene
        shorter than ``length``), and ``contains N`` (windows with an ``N``, overlapping
        the other rows).
    """
    kinds = ["centred", "near gene start", "near gene end", "no window", "contains N"]
    counts = pd.DataFrame(0, index=kinds, columns=["positive", "negative"])
    cols = ["seq", "clip_index", "window", "is_crosslinked"]
    for windows, clips, radius, labels in rows[cols].itertuples(index=False):
        for window, clip, positive in zip(windows, clips, labels, strict=True):
            label = "positive" if positive else "negative"
            if window is None:
                kind = "no window"
            elif clip == radius:
                kind = "centred"
            else:
                kind = "near gene start" if clip < radius else "near gene end"
            counts.loc[kind, label] += 1
            if window is not None and "N" in window:
                counts.loc["contains N", label] += 1
    return counts


def shifted_window_rows(rows: pd.DataFrame) -> pd.Index:
    """Index of the rows with at least one window not centred on its site.

    Parameters
    ----------
    rows : pandas.DataFrame
        Gene-level rows from :func:`add_windows`.

    Returns
    -------
    pandas.Index
        Rows where some ``clip_index`` differs from ``window`` (missing windows excluded).
    """
    shifted = [
        any(clip is not None and clip != radius for clip in clips)
        for clips, radius in zip(rows["clip_index"], rows["window"], strict=True)
    ]
    return rows.index[shifted]
