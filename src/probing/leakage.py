"""Which test windows share sequence with a train window (leakage sensitivity analysis).

The splits are by gene, but overlapping genes on the same strand put the same genomic sequence
in two splits (``results/probing/selection/split_overlaps.csv``). A test window centred ``d`` nt
from a train window of the same RBP, chromosome and strand shares ``length - d`` nt with it;
``d == 0`` is the same site.
"""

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


def train_overlap(sites: pd.DataFrame, length: int) -> pd.DataFrame:
    """Leakage flags of one RBP's test windows against its train windows.

    Parameters
    ----------
    sites : pandas.DataFrame
        One RBP's windows: ``split``, ``chrom_col``, ``strand_col``, ``start_col``.
    length : int
        Window length.

    Returns
    -------
    pandas.DataFrame
        On the index of the test rows: ``train_distance``, ``same_site_as_train``
        (distance 0) and ``shares_train_sequence`` (distance < ``length``).
    """
    train = sites[sites["split"] == "train"]
    test = sites[sites["split"] == "test"]
    distance = nearest_distance(train, test)
    return pd.DataFrame(
        {
            "train_distance": distance,
            "same_site_as_train": distance == 0,
            "shares_train_sequence": distance < length,
        },
        index=test.index,
    )
