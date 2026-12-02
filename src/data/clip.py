"""Read the processed CLIP files: one parquet file per RBP, replicate and split."""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path

import pandas as pd

#: Columns of an rbpkit split file, in file order (see docs/DATA.md).
RBPKIT_COLUMNS: tuple[str, ...] = (
    "gene_id",
    "seq_col",
    "pos_col",
    "chrom_col",
    "start_col",
    "end_col",
    "strand_col",
    "region_col",
    "full_coordinates",
    "utr3_coordinates",
    "utr5_coordinates",
    "exon_coordinates",
    "intron_coordinates",
    "RBP",
    "is_crosslinked",
)


def split_path(data_dir: str | Path, rbp: str, replicate: int, split: str) -> Path:
    """Path of one split file, ``<data_dir>/<rbp>/rep<replicate>_<split>.parquet``.

    Parameters
    ----------
    data_dir : str or Path
        Dataset folder with one subfolder per RBP (``cfg.data.dir``).
    rbp : str
        RBP name, e.g. ``"AUH"`` (``cfg.data.rbp``).
    replicate : int
        eCLIP replicate number (``cfg.data.replicate``).
    split : str
        ``"train"``, ``"val"`` or ``"test"``.

    Returns
    -------
    Path
        Path to the parquet file. It is not checked for existence.
    """
    return Path(data_dir) / rbp / f"rep{replicate}_{split}.parquet"


def load_split(
    data_dir: str | Path,
    rbp: str,
    replicate: int,
    split: str,
    columns: Sequence[str] | None = None,
) -> pd.DataFrame:
    """Load one split as stored: sites as list columns, two rows per gene.

    Each gene has one row with its positive sites and one with its matched negatives
    (both rows empty if no site of the gene was kept). Gene-level columns such as
    ``seq_col`` are identical in the two rows.

    Parameters
    ----------
    data_dir : str or Path
        Dataset folder with one subfolder per RBP (``cfg.data.dir``).
    rbp : str
        RBP name, e.g. ``"AUH"`` (``cfg.data.rbp``).
    replicate : int
        eCLIP replicate number (``cfg.data.replicate``).
    split : str
        ``"train"``, ``"val"`` or ``"test"``.
    columns : sequence of str, optional
        Columns to read. Default: all. Leaving out ``seq_col`` makes loading much faster.

    Returns
    -------
    pandas.DataFrame
        The gene-level table. Turn it into one row per site with
        :func:`src.data.sites.explode_sites`.

    Raises
    ------
    FileNotFoundError
        If the split file does not exist.
    """
    path = split_path(data_dir, rbp, replicate, split)
    if not path.is_file():
        raise FileNotFoundError(f"No {split} split for {rbp} replicate {replicate}: {path}")
    return pd.read_parquet(path, columns=list(columns) if columns is not None else None)
