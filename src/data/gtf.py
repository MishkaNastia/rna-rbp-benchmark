from __future__ import annotations

from pathlib import Path

import pandas as pd

#: The nine fields of a GTF line, in order.
GTF_COLUMNS: tuple[str, ...] = (
    "seqname",
    "source",
    "feature",
    "start",
    "end",
    "score",
    "strand",
    "frame",
    "attribute",
)

_ATTRIBUTE_RE = r'(\w+) "([^"]*)"'


def read_gtf(path: str | Path) -> pd.DataFrame:
    """Read a GTF file, with its attributes expanded into one column per key.

    Comment lines (``#``) are skipped; ``.gz`` files are read directly. Attribute values stay
    strings, including ``start``/``end`` look-alikes such as ``replicate "1"``; the GTF's own
    ``start`` and ``end`` are its 1-based inclusive coordinates, as written.

    Parameters
    ----------
    path : str or Path
        A GTF file, optionally gzip-compressed.

    Returns
    -------
    pandas.DataFrame
        The eight fields of :data:`GTF_COLUMNS` before ``attribute``, then one string column
        per attribute key found, named after the key. A line without a given key gets a
        missing value. Index ``0..n-1``; empty if the file holds no feature line.
    """
    frame = pd.read_csv(
        path,
        sep="\t",
        comment="#",
        names=list(GTF_COLUMNS),
        dtype={"seqname": "str", "source": "str", "feature": "str", "strand": "str"},
    )
    attributes = frame.pop("attribute")
    if frame.empty:
        return frame
    pairs = attributes.str.extractall(_ATTRIBUTE_RE).reset_index()
    expanded = pairs.pivot(index="level_0", columns=0, values=1)
    expanded.columns.name = None
    return frame.join(expanded)
