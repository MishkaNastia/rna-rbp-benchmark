"""Stable identifiers for site observations, and reports of duplicate observations.

``site_id`` is the SHA-256 hex digest of a canonical text built from the observation's
identity fields (:data:`SITE_ID_FIELDS`). It depends only on those values: not on the
DataFrame index, the row order, the window size or the sequence, and not on Python's
``hash()`` (which changes between processes). ``seq_id`` is ``f"{site_id}_L{length}"``:
one ID per observation and window length.

Exact definition::

    text = json.dumps([SITE_ID_SCHEME, *values], separators=(",", ":"), ensure_ascii=True)
    site_id = hashlib.sha256(text.encode("ascii")).hexdigest()

with ``values`` the :data:`SITE_ID_FIELDS` in order, ``pos_col``, ``start_col``,
``end_col`` and ``replicate`` as JSON integers and the others as JSON strings, e.g.
``["site_id/v1","ENSG00000116731.23",55666,"chr1",13755853,13755854,"+","AUH","HepG2",1,"train"]``.
:data:`SITE_ID_SCHEME` is part of the hashed text, so a future change of the definition
changes every ID on purpose.

Duplicates are reported, never removed:

- :func:`find_duplicate_observations`: same identity fields, hence the same ``site_id``;
- :func:`find_shared_genomic_sites`: the same nucleotide and experiment in several genes
  (overlapping genes), hence different ``site_id``;
- :func:`find_identical_windows`: the same window sequence at several observations of
  the same experiment, possibly with opposite labels.
"""

from __future__ import annotations

import hashlib
import json
import operator
from collections.abc import Sequence

import pandas as pd

#: Identity fields of one experimental observation, in hashing order.
SITE_ID_FIELDS: tuple[str, ...] = (
    "gene_id",
    "pos_col",
    "chrom_col",
    "start_col",
    "end_col",
    "strand_col",
    "RBP",
    "cell_line",
    "replicate",
    "split",
)

#: Fields hashed as integers; all other identity fields are hashed as strings.
_INT_FIELDS = frozenset({"pos_col", "start_col", "end_col", "replicate"})

#: Version tag hashed together with the fields.
SITE_ID_SCHEME = "site_id/v1"

#: One genomic nucleotide in one experiment (identity fields without gene and position).
GENOMIC_SITE_FIELDS: tuple[str, ...] = (
    "chrom_col",
    "start_col",
    "end_col",
    "strand_col",
    "RBP",
    "cell_line",
    "replicate",
    "split",
)

ID_COLUMNS: tuple[str, ...] = ("site_id", "seq_id")

#: One experiment, i.e. one source file.
EXPERIMENT_FIELDS: tuple[str, ...] = ("cell_line", "RBP", "replicate", "split")


def _canonical(field: str, value: object) -> int | str:
    """``value`` as a plain int or str; raises on any other type so IDs cannot drift."""
    if field in _INT_FIELDS:
        if isinstance(value, bool):
            raise TypeError(f"{field} must be an integer, got bool {value!r}")
        try:
            return operator.index(value)
        except TypeError:
            raise TypeError(
                f"{field} must be an integer, got {type(value).__name__} {value!r}"
            ) from None
    if not isinstance(value, str):
        raise TypeError(f"{field} must be a string, got {type(value).__name__} {value!r}")
    return value


def site_id_payload(values: Sequence[object], fields: Sequence[str] = SITE_ID_FIELDS) -> str:
    """Canonical text hashed into a ``site_id``.

    Parameters
    ----------
    values : sequence
        One value per field, in the order of ``fields``.
    fields : sequence of str, default SITE_ID_FIELDS
        Field names (decide which values are integers).

    Returns
    -------
    str
        ``json.dumps([SITE_ID_SCHEME, *values])``, compact, ASCII only.

    Raises
    ------
    ValueError
        If the number of values differs from the number of fields.
    TypeError
        If a value is not an integer (integer fields) or a string (other fields).
    """
    if len(values) != len(fields):
        raise ValueError(f"Expected {len(fields)} values, got {len(values)}")
    canonical = [_canonical(field, value) for field, value in zip(fields, values, strict=True)]
    return json.dumps([SITE_ID_SCHEME, *canonical], separators=(",", ":"), ensure_ascii=True)


def make_site_id(values: Sequence[object], fields: Sequence[str] = SITE_ID_FIELDS) -> str:
    """SHA-256 hex digest (64 characters) of :func:`site_id_payload`.

    Parameters
    ----------
    values : sequence
        One value per field, in the order of ``fields``.
    fields : sequence of str, default SITE_ID_FIELDS
        Field names.

    Returns
    -------
    str
        Lowercase hexadecimal ``site_id``.
    """
    return hashlib.sha256(site_id_payload(values, fields).encode("ascii")).hexdigest()


def add_identifiers(sites: pd.DataFrame, fields: Sequence[str] = SITE_ID_FIELDS) -> pd.DataFrame:
    """Add ``site_id`` and ``seq_id`` to every site.

    Parameters
    ----------
    sites : pandas.DataFrame
        One row per site with all ``fields`` and ``length`` (e.g. after
        :func:`src.data.metadata.add_experiment_metadata`).
    fields : sequence of str, default SITE_ID_FIELDS
        Identity fields hashed into ``site_id``.

    Returns
    -------
    pandas.DataFrame
        ``sites`` (not modified) plus ``site_id`` (str, 64 hex characters) and ``seq_id``
        (str, ``f"{site_id}_L{length}"``). Rows, including duplicates, and other columns
        are unchanged.

    Raises
    ------
    ValueError
        If a field or ``length`` is missing, has missing values, or an ID column exists
        already (never overwritten).
    TypeError
        If a field value has the wrong type (see :func:`site_id_payload`).
    """
    fields = list(fields)
    existing = [col for col in ID_COLUMNS if col in sites.columns]
    if existing:
        raise ValueError(f"Columns already present, not overwritten: {existing}")
    required = [*fields, "length"]
    absent = [col for col in required if col not in sites.columns]
    if absent:
        raise ValueError(f"Missing columns for identifiers: {absent}")
    n_missing = sites[required].isna().sum()
    if n_missing.any():
        raise ValueError(
            f"Missing values in identifier columns: {n_missing[n_missing > 0].to_dict()}"
        )

    site_ids = [make_site_id(values, fields) for values in sites[fields].itertuples(index=False)]
    seq_ids = [
        f"{site_id}_L{operator.index(length)}"
        for site_id, length in zip(site_ids, sites["length"], strict=True)
    ]
    return sites.assign(
        site_id=pd.Series(site_ids, index=sites.index, dtype="str"),
        seq_id=pd.Series(seq_ids, index=sites.index, dtype="str"),
    )


def find_duplicate_observations(
    sites: pd.DataFrame, fields: Sequence[str] = SITE_ID_FIELDS
) -> pd.DataFrame:
    """All rows whose identity fields occur more than once (they share a ``site_id``).

    Parameters
    ----------
    sites : pandas.DataFrame
        Site table.
    fields : sequence of str, default SITE_ID_FIELDS
        Identity fields.

    Returns
    -------
    pandas.DataFrame
        The duplicated rows with their original index, sorted by ``fields``, plus
        ``n_copies``. Empty if every observation occurs once. ``sites`` is not changed.
    """
    fields = list(fields)
    mask = sites.duplicated(fields, keep=False)
    duplicates = sites[mask]
    copies = duplicates.groupby(fields, sort=False, dropna=False)[fields[0]].transform("size")
    return duplicates.assign(n_copies=copies).sort_values(fields, kind="stable")


def find_shared_genomic_sites(
    sites: pd.DataFrame, fields: Sequence[str] = GENOMIC_SITE_FIELDS
) -> pd.DataFrame:
    """All rows whose genomic site and experiment occur in more than one gene.

    The same crosslink nucleotide in two overlapping genes on the same strand: different
    ``gene_id`` and ``pos_col``, hence different ``site_id``, but the same genomic
    observation. Exact duplicates within one gene are not included (see
    :func:`find_duplicate_observations`).

    Parameters
    ----------
    sites : pandas.DataFrame
        Site table.
    fields : sequence of str, default GENOMIC_SITE_FIELDS
        Fields that define one genomic site in one experiment.

    Returns
    -------
    pandas.DataFrame
        The rows with their original index, sorted by ``fields``, plus ``n_rows`` (rows
        sharing the genomic site) and ``n_genes`` (distinct ``gene_id`` among them, at
        least 2). ``sites`` is not changed.
    """
    fields = list(fields)
    mask = sites.duplicated(fields, keep=False)
    shared = sites[mask]
    groups = shared.groupby(fields, sort=False, dropna=False)
    shared = shared.assign(
        n_rows=groups[fields[0]].transform("size"),
        n_genes=groups["gene_id"].transform("nunique"),
    )
    return shared[shared["n_genes"] > 1].sort_values(fields, kind="stable")


def find_identical_windows(
    sites: pd.DataFrame, within: Sequence[str] = EXPERIMENT_FIELDS, label_col: str = "label"
) -> pd.DataFrame:
    """Window sequences that occur at more than one observation of the same group.

    Parameters
    ----------
    sites : pandas.DataFrame
        Site table with ``seq``, ``label_col`` and the ``within`` columns. With a
        ``site_id`` column, a sequence counts only if it occurs under several site_ids
        (exact duplicate observations are reported by
        :func:`find_duplicate_observations`); without one, every row is an observation.
    within : sequence of str, default EXPERIMENT_FIELDS
        Groups in which sequences are compared (default: one source file); ``()``
        compares over the whole table. Columns missing from ``sites`` are ignored.
    label_col : str, default "label"
        0/1 label column.

    Returns
    -------
    pandas.DataFrame
        One row per (group, sequence): the group columns, ``seq``, ``copies`` (rows),
        ``positives``, ``negatives`` and ``conflicting`` (both labels present).
    """
    keys = [*[col for col in within if col in sites.columns], "seq"]
    repeated = sites[sites.duplicated(keys, keep=False)]
    grouped = repeated.groupby(keys, observed=True, dropna=False)
    table = pd.DataFrame({"copies": grouped.size(), "positives": grouped[label_col].sum()})
    if "site_id" in sites.columns:
        table = table[grouped["site_id"].nunique() > 1]
    table["negatives"] = table["copies"] - table["positives"]
    table["conflicting"] = (table["positives"] > 0) & (table["negatives"] > 0)
    return table.reset_index()


def duplicate_summary(sites: pd.DataFrame, label_col: str = "label") -> pd.Series:
    """Counts of duplicate observations and shared genomic sites in a site table.

    Parameters
    ----------
    sites : pandas.DataFrame
        Site table with ``site_id`` (:func:`add_identifiers`), ``seq`` and ``label_col``.
    label_col : str, default "label"
        Label column used to detect conflicts.

    Returns
    -------
    pandas.Series
        Rows, distinct ``site_id``; duplicate observations (rows, site_ids, with
        conflicting labels); shared genomic sites (sites, rows, with conflicting labels,
        with different windows); identical windows within an experiment (sequences, rows,
        with conflicting labels). The three kinds are reported separately; a row can be
        in more than one (e.g. a shared genomic site usually also has identical windows).
    """
    duplicates = find_duplicate_observations(sites)
    by_id = duplicates.groupby("site_id")
    shared = find_shared_genomic_sites(sites)
    by_site = shared.groupby(list(GENOMIC_SITE_FIELDS), dropna=False)
    identical = find_identical_windows(sites, label_col=label_col)
    return pd.Series(
        {
            "rows": len(sites),
            "distinct site_id": sites["site_id"].nunique(),
            "duplicate observations: rows": len(duplicates),
            "duplicate observations: site_ids": by_id.ngroups,
            "duplicate observations: conflicting labels": int(
                by_id[label_col].nunique().gt(1).sum()
            ),
            "shared genomic sites: sites": by_site.ngroups,
            "shared genomic sites: rows": len(shared),
            "shared genomic sites: conflicting labels": int(
                by_site[label_col].nunique().gt(1).sum()
            ),
            "shared genomic sites: different windows": int(by_site["seq"].nunique().gt(1).sum()),
            "identical windows: sequences": len(identical),
            "identical windows: rows": int(identical["copies"].sum()),
            "identical windows: conflicting labels": int(identical["conflicting"].sum()),
        },
        name="count",
    )
