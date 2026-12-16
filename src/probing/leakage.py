from __future__ import annotations

import numpy as np
import pandas as pd

KEYS = ["chrom_col", "strand_col"]


def nearest_distance(reference: pd.DataFrame, query: pd.DataFrame) -> np.ndarray:
    """Distance from each query window to the nearest reference window on its strand.

    Parameters
    ----------
    reference, query : pandas.DataFrame
        Windows with ``chrom_col``, ``strand_col`` and ``start_col`` (the site).

    Returns
    -------
    numpy.ndarray
        int64 per query row; ``iinfo(int64).max`` where no reference window shares its
        chromosome and strand.
    """
    distance = np.full(len(query), np.iinfo(np.int64).max, dtype=np.int64)
    sites = {key: np.sort(rows["start_col"].to_numpy()) for key, rows in reference.groupby(KEYS)}
    starts = query["start_col"].to_numpy()
    for key, rows in query.groupby(KEYS).indices.items():
        ref = sites.get(key)
        if ref is None:
            continue
        positions = starts[rows]
        right = np.searchsorted(ref, positions).clip(0, len(ref) - 1)
        left = (right - 1).clip(0, len(ref) - 1)
        distance[rows] = np.minimum(np.abs(ref[right] - positions), np.abs(ref[left] - positions))
    return distance
