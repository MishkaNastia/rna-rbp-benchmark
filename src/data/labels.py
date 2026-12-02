"""Model labels for site tables."""

from __future__ import annotations

import pandas as pd


def add_binary_label(
    sites: pd.DataFrame, source: str = "is_crosslinked", target: str = "label"
) -> pd.DataFrame:
    """Add a 0/1 label column: 1 for crosslink sites (True), 0 for controls (False).

    Parameters
    ----------
    sites : pandas.DataFrame
        One row per site, e.g. ``WindowSites.sites`` from
        :func:`src.data.windows.explode_windows`.
    source : str, default "is_crosslinked"
        Boolean column to map.
    target : str, default "label"
        Name of the new int64 column. ``source`` is kept.

    Returns
    -------
    pandas.DataFrame
        ``sites`` (not modified) plus ``target``.

    Raises
    ------
    ValueError
        If ``source`` is not a boolean column without missing values.
    """
    values = sites[source]
    if not pd.api.types.is_bool_dtype(values) or values.isna().any():
        raise ValueError(f"Column {source!r} must be boolean without missing values")
    return sites.assign(**{target: values.astype("int64")})
