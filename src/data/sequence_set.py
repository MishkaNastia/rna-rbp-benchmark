"""Files of a prepared sequence set (one ``data.length`` and ``data.split``) and their loader.

A sequence set is the folder ``paths.sequence_set_dir`` written by
:func:`src.data.prepare_sequences.prepare_sequences`.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

SEQUENCES_FILE = "sequences.parquet"  # one row per site (src.data.schema.FINAL_DTYPES)
SUMMARY_FILE = "summary.csv"  # one row per source file: counts, checks, time, memory
EXCLUDED_FILE = "excluded.parquet"  # sites without a window (gene shorter than the length)
SOURCES_FILE = "sources.csv"  # size, modification time and SHA-256 of every source file
CONFIG_FILE = "config.yaml"  # resolved configuration of the run
LOG_FILE = "prepare_sequences.log"  # log of the run
OUTPUT_FILES = (SEQUENCES_FILE, SUMMARY_FILE, EXCLUDED_FILE, SOURCES_FILE, CONFIG_FILE, LOG_FILE)
#: Files every set has; the log only exists when the run came from the command line.
REQUIRED_FILES = (SEQUENCES_FILE, SUMMARY_FILE, EXCLUDED_FILE, SOURCES_FILE, CONFIG_FILE)


@dataclass(frozen=True)
class SequenceSet:
    """A prepared sequence set loaded with :func:`load_sequence_set`.

    Attributes
    ----------
    out_dir : Path
        The set's folder.
    sites : pandas.DataFrame or None
        ``sequences.parquet`` (only the requested columns), or None if not loaded.
    summary : pandas.DataFrame
        ``summary.csv``.
    excluded : pandas.DataFrame
        ``excluded.parquet``.
    sources : pandas.DataFrame
        ``sources.csv``.
    """

    out_dir: Path
    sites: pd.DataFrame | None
    summary: pd.DataFrame
    excluded: pd.DataFrame
    sources: pd.DataFrame


def load_sequence_set(
    out_dir: str | Path, columns: Sequence[str] | None = (), load_sites: bool = True
) -> SequenceSet:
    """Load a sequence set written by :func:`src.data.prepare_sequences.prepare_sequences`.

    Parameters
    ----------
    out_dir : str or Path
        The set's folder (``cfg.paths.sequence_set_dir``).
    columns : sequence of str or None, default ()
        Columns of ``sequences.parquet`` to load; ``()`` or None loads all. Leaving out
        ``site_id`` and ``seq_id`` saves most of the memory.
    load_sites : bool, default True
        Load ``sequences.parquet`` at all.

    Returns
    -------
    SequenceSet

    Raises
    ------
    FileNotFoundError
        If a file of the set is missing.
    """
    out_dir = Path(out_dir)
    missing = [name for name in REQUIRED_FILES if not (out_dir / name).exists()]
    if missing:
        raise FileNotFoundError(f"{out_dir} is not a complete sequence set, missing {missing}")
    sites = None
    if load_sites:
        selected = list(columns) if columns is not None else []
        sites = pd.read_parquet(out_dir / SEQUENCES_FILE, columns=selected or None)
    return SequenceSet(
        out_dir=out_dir,
        sites=sites,
        summary=pd.read_csv(out_dir / SUMMARY_FILE),
        excluded=pd.read_parquet(out_dir / EXCLUDED_FILE),
        sources=pd.read_csv(out_dir / SOURCES_FILE),
    )
