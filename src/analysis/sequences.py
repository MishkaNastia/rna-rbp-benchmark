"""Descriptive tables of a prepared sequence set (``sequences.parquet`` and ``summary.csv``).

Used by ``notebooks/sequence_analysis.ipynb``. Every function takes a site table with the
columns it needs (load only those with :func:`src.data.sequence_set.load_sequence_set`)
and returns a small DataFrame; nothing is modified.
"""

from __future__ import annotations

from collections.abc import Sequence

import pandas as pd

from src.data.identifiers import find_identical_windows

LETTERS = ("A", "C", "G", "T", "N")
_EXPERIMENT = ["cell_line", "RBP", "replicate"]


def experiment_counts(sites: pd.DataFrame) -> pd.DataFrame:
    """Sites, positives and negatives per cell line, RBP and replicate.

    Parameters
    ----------
    sites : pandas.DataFrame
        Columns ``cell_line``, ``RBP``, ``replicate``, ``label``.

    Returns
    -------
    pandas.DataFrame
        Index (cell_line, RBP, replicate); columns ``sites``, ``positives``,
        ``negatives``, ``positive_fraction``.
    """
    grouped = sites.groupby(_EXPERIMENT, observed=True)["label"]
    counts = pd.DataFrame({"sites": grouped.size(), "positives": grouped.sum()})
    counts["negatives"] = counts["sites"] - counts["positives"]
    counts["positive_fraction"] = counts["positives"] / counts["sites"]
    return counts


def rbp_overview(sites: pd.DataFrame) -> pd.DataFrame:
    """Sites per RBP in each cell line and replicate, with totals.

    Parameters
    ----------
    sites : pandas.DataFrame
        Columns ``cell_line``, ``RBP``, ``replicate``.

    Returns
    -------
    pandas.DataFrame
        Index RBP, columns (cell_line, replicate) plus ``All``; 0 where an RBP has no
        file. Sorted by total, largest first.
    """
    table = pd.crosstab(sites["RBP"], [sites["cell_line"], sites["replicate"]], margins=True)
    return table.drop(index="All").sort_values("All", ascending=False)


def label_distribution(sites: pd.DataFrame, by: Sequence[str] = ("cell_line",)) -> pd.DataFrame:
    """Positives and negatives overall and per group.

    Parameters
    ----------
    sites : pandas.DataFrame
        Columns ``label`` and ``by``.
    by : sequence of str, default ("cell_line",)
        Grouping columns.

    Returns
    -------
    pandas.DataFrame
        One row per group plus ``all``: ``sites``, ``positives``, ``negatives``,
        ``positive_fraction``.
    """
    by = list(by)
    rows = sites.groupby(by, observed=True)["label"].agg(sites="size", positives="sum")
    rows.loc["all" if len(by) == 1 else ("all",) * len(by), :] = [len(sites), sites["label"].sum()]
    rows = rows.astype("int64")
    rows["negatives"] = rows["sites"] - rows["positives"]
    rows["positive_fraction"] = rows["positives"] / rows["sites"]
    return rows


def region_distribution(sites: pd.DataFrame) -> pd.DataFrame:
    """Sites per RNA region and label, as counts and as percent of the label.

    Parameters
    ----------
    sites : pandas.DataFrame
        Columns ``region_col`` and ``label``.

    Returns
    -------
    pandas.DataFrame
        Index region; columns ``positives``, ``negatives``, ``% of positives``,
        ``% of negatives``.
    """
    counts = pd.crosstab(sites["region_col"], sites["label"]).reindex(columns=[1, 0], fill_value=0)
    counts.columns = ["positives", "negatives"]
    for col in ["positives", "negatives"]:
        counts[f"% of {col}"] = 100 * counts[col] / counts[col].sum()
    return counts.sort_values("positives", ascending=False)


def nucleotide_composition(sites: pd.DataFrame) -> pd.DataFrame:
    """Fraction of each letter in the windows, for positives, negatives and all sites.

    Parameters
    ----------
    sites : pandas.DataFrame
        Columns ``seq`` and ``label``.

    Returns
    -------
    pandas.DataFrame
        Index ``positives``, ``negatives``, ``all``; columns A, C, G, T, N and ``other``
        (any further letter), each a fraction of all nucleotides of the group.
    """
    counts = {letter: sites["seq"].str.count(letter) for letter in LETTERS}
    letters = pd.DataFrame(counts)
    letters["other"] = sites["seq"].str.len() - letters.sum(axis=1)
    groups = {
        "positives": letters[sites["label"] == 1].sum(),
        "negatives": letters[sites["label"] == 0].sum(),
        "all": letters.sum(),
    }
    table = pd.DataFrame(groups).T
    return table.div(table.sum(axis=1), axis=0)


def ambiguous_summary(sites: pd.DataFrame) -> pd.DataFrame:
    """Windows with ambiguous nucleotides (``N``), per label.

    Parameters
    ----------
    sites : pandas.DataFrame
        Columns ``seq``, ``clip_index`` and ``label``.

    Returns
    -------
    pandas.DataFrame
        Index ``positives``, ``negatives``, ``all``; columns ``sites``,
        ``windows with N``, ``% windows with N``, ``N letters``, ``N at the site``.
    """
    n_letters = sites["seq"].str.count("N")
    at_site = [
        seq[clip] == "N" for seq, clip in zip(sites["seq"], sites["clip_index"], strict=True)
    ]
    frame = pd.DataFrame(
        {"label": sites["label"], "with_n": n_letters > 0, "n": n_letters, "at_site": at_site}
    )
    rows = {}
    for name, part in [
        ("positives", frame[frame["label"] == 1]),
        ("negatives", frame[frame["label"] == 0]),
        ("all", frame),
    ]:
        rows[name] = {
            "sites": len(part),
            "windows with N": int(part["with_n"].sum()),
            "% windows with N": 100 * part["with_n"].mean() if len(part) else 0.0,
            "N letters": int(part["n"].sum()),
            "N at the site": int(part["at_site"].sum()),
        }
    table = pd.DataFrame(rows).T
    ints = ["sites", "windows with N", "N letters", "N at the site"]
    return table.astype({col: "int64" for col in ints} | {"% windows with N": "float64"})


def clip_position_distribution(sites: pd.DataFrame) -> pd.DataFrame:
    """Where the crosslink nucleotide sits in its window, per label.

    Parameters
    ----------
    sites : pandas.DataFrame
        Columns ``clip_index``, ``window`` and ``label``.

    Returns
    -------
    pandas.DataFrame
        Index: offset from the centre (``clip_index - window``; 0 = centred, negative =
        window shifted towards the gene start); columns ``positives`` and ``negatives``.
        Only offsets that occur are listed.
    """
    offset = (sites["clip_index"] - sites["window"]).rename("offset from centre")
    table = pd.crosstab(offset, sites["label"]).reindex(columns=[1, 0], fill_value=0)
    table.columns = ["positives", "negatives"]
    return table


def exclusion_summary(summary: pd.DataFrame) -> pd.DataFrame:
    """Rows and sites kept and removed, per cell line and in total (from ``summary.csv``).

    Parameters
    ----------
    summary : pandas.DataFrame
        Per-file summary of a sequence set.

    Returns
    -------
    pandas.DataFrame
        Index cell lines and ``all``; columns ``files``, ``input rows``,
        ``rows without sites (removed)``, ``sites``, ``sites without window (removed)``,
        ``final sites``, ``% sites removed``.
    """
    cols = [
        "input rows",
        "rows without sites (removed)",
        "sites",
        "sites without window (removed)",
        "final sites",
    ]
    table = summary.groupby("cell_line")[cols].sum()
    table.insert(0, "files", summary.groupby("cell_line").size())
    table.loc["all"] = [len(summary), *summary[cols].sum()]
    table["% sites removed"] = 100 * table["sites without window (removed)"] / table["sites"]
    return table


def identical_sequence_summary(
    sites: pd.DataFrame, groupings: dict[str, Sequence[str]] | None = None
) -> pd.DataFrame:
    """How many windows are repeated, and how many repeats have conflicting labels.

    Uses :func:`src.data.identifiers.find_identical_windows` for each grouping.

    Parameters
    ----------
    sites : pandas.DataFrame
        Columns ``seq``, ``label``, the grouping columns and optionally ``site_id``.
    groupings : dict of str to sequence of str, optional
        Name -> columns within which sequences are compared. Default: within a source
        file (cell line, RBP, replicate), within an RBP and cell line (both replicates),
        within an RBP (both cell lines), and over the whole table.

    Returns
    -------
    pandas.DataFrame
        One row per grouping: ``repeated sequences``, ``sites in repeats``,
        ``conflicting sequences``, ``sites in conflicts``.
    """
    if groupings is None:
        groupings = {
            "within a source file": ["cell_line", "RBP", "replicate"],
            "within RBP and cell line": ["cell_line", "RBP"],
            "within RBP": ["RBP"],
            "whole table": [],
        }
    rows = {}
    for name, within in groupings.items():
        table = find_identical_windows(sites, within)
        conflicts = table[table["conflicting"]]
        rows[name] = {
            "repeated sequences": len(table),
            "sites in repeats": int(table["copies"].sum()),
            "conflicting sequences": len(conflicts),
            "sites in conflicts": int(conflicts["copies"].sum()),
        }
    return pd.DataFrame(rows).T
