"""Clean rbpkit row tables and reshape them into site tables (one row per sampled position).

A split file holds rows with aligned site lists (two rows per gene: positives and
negatives). Pipeline order: :func:`check_sites_aligned` and :func:`clean_gene_rows` (drop
rows without sites and unused columns), then windows on the rows
(:func:`src.data.windows.add_windows`), then :func:`explode_sites` without ``seq_col``.
"""

from __future__ import annotations

from collections.abc import Sequence

import pandas as pd

#: List columns of the gene-level table that hold one entry per site, aligned by index.
SITE_LIST_COLS: tuple[str, ...] = (
    "pos_col",
    "chrom_col",
    "start_col",
    "end_col",
    "strand_col",
    "region_col",
    "RBP",
    "is_crosslinked",
)

_SITE_DTYPES: dict[str, str] = {
    "pos_col": "int64",
    "start_col": "int64",
    "end_col": "int64",
    "is_crosslinked": "bool",
}


def check_sites_aligned(rows: pd.DataFrame, list_cols: Sequence[str] = SITE_LIST_COLS) -> pd.Series:
    """Check that the site lists of every row have the same length.

    Parameters
    ----------
    rows : pandas.DataFrame
        Rows with list columns, as returned by :func:`src.data.clip.load_split`.
    list_cols : sequence of str, default SITE_LIST_COLS
        Aligned list columns. A missing value counts as an empty list.

    Returns
    -------
    pandas.Series
        Number of sites per row (same index as ``rows``).

    Raises
    ------
    ValueError
        If the lists of a row do not all have the same length.
    """
    list_cols = list(list_cols)
    lengths = rows[list_cols].map(lambda x: len(x) if pd.api.types.is_list_like(x) else 0)
    mismatched = lengths.nunique(axis=1) > 1
    if mismatched.any():
        raise ValueError(
            f"{int(mismatched.sum())} rows have site lists of different lengths:\n"
            f"{lengths[mismatched].head()}"
        )
    return lengths[list_cols[0]].rename("n_sites")


def drop_rows_without_sites(
    rows: pd.DataFrame, list_cols: Sequence[str] = SITE_LIST_COLS
) -> pd.DataFrame:
    """Drop rows whose site lists are empty, after checking that the lists are aligned.

    Parameters
    ----------
    rows : pandas.DataFrame
        Rows with list columns.
    list_cols : sequence of str, default SITE_LIST_COLS
        Aligned list columns; the first one decides emptiness.

    Returns
    -------
    pandas.DataFrame
        The rows with at least one site, index ``0..n-1``. Values and dtypes unchanged.

    Raises
    ------
    ValueError
        If the lists of a row do not all have the same length.
    """
    n_sites = check_sites_aligned(rows, list_cols)
    return rows[n_sites > 0].reset_index(drop=True)


def clean_gene_rows(
    rows: pd.DataFrame,
    drop_columns: Sequence[str],
    list_cols: Sequence[str] = SITE_LIST_COLS,
) -> pd.DataFrame:
    """Check alignment, drop rows without sites, then drop unused columns.

    Parameters
    ----------
    rows : pandas.DataFrame
        Rows of one split file.
    drop_columns : sequence of str
        Columns to remove (``cfg.preprocessing.drop_columns``). All must exist.
    list_cols : sequence of str, default SITE_LIST_COLS
        Aligned list columns.

    Returns
    -------
    pandas.DataFrame
        Rows with sites, index ``0..n-1``, without ``drop_columns``. Other columns and
        their values are unchanged.

    Raises
    ------
    ValueError
        If the lists of a row do not all have the same length.
    KeyError
        If a column in ``drop_columns`` is not in ``rows``.
    """
    missing = [col for col in drop_columns if col not in rows.columns]
    if missing:
        raise KeyError(f"Columns to drop not found: {missing}")
    return drop_rows_without_sites(rows, list_cols).drop(columns=list(drop_columns))


def explode_sites(genes: pd.DataFrame, list_cols: Sequence[str] = SITE_LIST_COLS) -> pd.DataFrame:
    """Turn a gene-level table into a site-level table.

    All ``list_cols`` are exploded together, so entry ``i`` of every list ends up on
    the same row. Gene-level columns (``gene_id``, ``seq_col``, ...) are repeated on
    each site of that gene. Rows without sites are dropped.

    Drop ``seq_col`` first: with Arrow-backed strings (pandas 3) the full gene sequence
    would be copied once per site (~15 GB for one train file). Cut windows on the rows
    instead (:func:`src.data.windows.add_windows`) and explode those.

    Parameters
    ----------
    genes : pandas.DataFrame
        Rows with list columns, as returned by :func:`src.data.clip.load_split`
        (two rows per gene: positives and negatives).
    list_cols : sequence of str, default SITE_LIST_COLS
        Aligned list columns to explode. A missing value counts as an empty list.

    Returns
    -------
    pandas.DataFrame
        One row per site with index ``0..n-1``. ``pos_col``, ``start_col`` and
        ``end_col`` are int64 and ``is_crosslinked`` is bool, if exploded.

    Raises
    ------
    ValueError
        If the lists of a row do not all have the same length.
    """
    list_cols = list(list_cols)
    rows = drop_rows_without_sites(genes, list_cols)
    sites = rows.explode(list_cols, ignore_index=True)
    dtypes = {col: dtype for col, dtype in _SITE_DTYPES.items() if col in list_cols}
    return sites.astype(dtypes)
