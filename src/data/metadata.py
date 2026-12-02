"""Experimental metadata (cell line, replicate, split) on site tables, from the source path."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from src.data.discover import SplitFileInfo, parse_split_path

#: Columns added by :func:`add_experiment_metadata`, with their dtypes.
METADATA_DTYPES: dict[str, str] = {"cell_line": "str", "replicate": "int64", "split": "str"}


def add_experiment_metadata(
    sites: pd.DataFrame, source: str | Path | SplitFileInfo, rbp_col: str = "RBP"
) -> pd.DataFrame:
    """Add ``cell_line``, ``replicate`` and ``split`` of the source file to every site.

    The protein folder name of the path must equal ``sites[rbp_col]`` on every row;
    ``rbp_col`` is checked, not overwritten.

    Parameters
    ----------
    sites : pandas.DataFrame
        One row per site from one split file (e.g. after
        :func:`src.data.labels.add_binary_label`).
    source : str, Path or SplitFileInfo
        Path of that split file, or its :func:`src.data.discover.parse_split_path` result.
    rbp_col : str, default "RBP"
        Column with the RBP name of each site.

    Returns
    -------
    pandas.DataFrame
        ``sites`` (not modified) plus ``cell_line`` (str), ``replicate`` (int64) and
        ``split`` (str), the same value on every row. Rows and other columns unchanged.

    Raises
    ------
    ValueError
        If the path is invalid (see :func:`parse_split_path`), ``rbp_col`` has missing
        values or differs from the protein folder name, or a metadata column already
        exists.
    """
    info = source if isinstance(source, SplitFileInfo) else parse_split_path(source)
    existing = [col for col in METADATA_DTYPES if col in sites.columns]
    if existing:
        raise ValueError(f"Columns already present, not overwritten: {existing}")
    rbps = sites[rbp_col]
    if rbps.isna().any():
        raise ValueError(f"{int(rbps.isna().sum())} sites have no {rbp_col!r} value")
    mismatched = rbps != info.rbp
    if mismatched.any():
        found = sorted(set(rbps[mismatched]))
        raise ValueError(
            f"{int(mismatched.sum())} sites have {rbp_col} {found}, "
            f"but the path says {info.rbp!r}: {info.path}"
        )
    values = {"cell_line": info.cell_line, "replicate": info.replicate, "split": info.split}
    return sites.assign(
        **{
            col: pd.Series(values[col], index=sites.index, dtype=dtype)
            for col, dtype in METADATA_DTYPES.items()
        }
    )
