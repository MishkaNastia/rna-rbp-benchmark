"""What the audit may cite, and how each number is taken from it.

Two declarations, and nothing else decides the audit's content:

:data:`SOURCES`
    The tables the audit is allowed to read: the tracked CSVs under ``figures/`` and the tables
    under ``results/``. Nothing under ``paths.root`` is a source, so the audit reproduces from a
    clone with no cluster access.
:data:`src.analysis.audit.declared.CLAIMS`
    One entry per number in ``docs/RESEARCH_AUDIT.md``: the source, the rows, the column and the
    reduction that produce it. :func:`resolve` is the only way a value enters the audit, so a
    claim cannot be written down without saying where it comes from.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any, Literal

import numpy as np
import pandas as pd

if TYPE_CHECKING:
    from pathlib import Path

#: How a claim's selected rows become one number.
Reduce = Literal["single", "mean", "sd", "sum", "min", "max", "count", "nunique", "ratio"]

#: How the value is written in the document, so the check can look for it there.
Format = Literal["f3", "f4", "f5", "int", "comma", "sci"]


@dataclass(frozen=True)
class Source:
    """One table the audit reads.

    Parameters
    ----------
    path : str
        Path inside the repository.
    what : str
        What the table holds, in one line.
    produced_by : str
        The command that writes it.
    tracked : bool
        Whether Git tracks it. A claim whose source is untracked reproduces on this machine but
        not in a fresh clone, and the audit says so rather than quietly relying on it.
    """

    path: str
    what: str
    produced_by: str
    tracked: bool


#: The tables the audit may cite, by key.
SOURCES: dict[str, Source] = {
    "fig1": Source(
        "figures/fig1_coral_validation.csv",
        "CORAL validation metrics of the four frozen encoders, every epoch and both splits, "
        "and the released checkpoint on fold 2161",
        "python scripts/make_figures.py figures.only=[1]",
        True,
    ),
    "fig1_folds": Source(
        "figures/fig1_coral_validation_folds.csv",
        "how much of each evaluation fold the released checkpoint had already seen in training",
        "python scripts/make_figures.py figures.only=[1]",
        True,
    ),
    "fig2": Source(
        "figures/fig2_linear_probing.csv",
        "per-RBP test AUROC of the five feature sets, with bootstrap intervals and the "
        "leakage-controlled value",
        "python scripts/make_figures.py figures.only=[2]",
        True,
    ),
    "fig2_summary": Source(
        "figures/fig2_linear_probing_summary.csv",
        "mean, sd, median, range and t-interval of each feature set over the 63 RBPs",
        "python scripts/make_figures.py figures.only=[2]",
        True,
    ),
    "fig3": Source(
        "figures/fig3_zero_shot_length.csv",
        "the eight zero-shot runs: 18 metrics x 3 groups, with intervals and provenance",
        "python scripts/make_figures.py figures.only=[3]",
        True,
    ),
    "fig4": Source(
        "figures/fig4_sequence_context.csv",
        "absolute AUROC of every arm of the three context experiments",
        "python scripts/make_figures.py figures.only=[4]",
        True,
    ),
    "fig4_differences": Source(
        "figures/fig4_sequence_context_differences.csv",
        "paired differences between context arms, by cell line and subset",
        "python scripts/make_figures.py figures.only=[4]",
        True,
    ),
    "probing_descriptives": Source(
        "results/statistics/probing_descriptives.csv",
        "each feature set over the 63 RBPs: mean, intervals between and within RBPs, and the "
        "two halves of the replication",
        "python scripts/statistics.py statistics.stage=probing",
        True,
    ),
    "probing_contrasts": Source(
        "results/statistics/probing_contrasts.csv",
        "the paired contrasts of the probing experiment, declared before the tests were run",
        "python scripts/statistics.py statistics.stage=probing",
        True,
    ),
    "probing_sensitivity": Source(
        "results/statistics/probing_sensitivity.csv",
        "the same contrasts on the leakage-controlled AUROC and on each half of the replication",
        "python scripts/statistics.py statistics.stage=probing",
        True,
    ),
    "probing_checks": Source(
        "results/statistics/probing_checks.csv",
        "the probing stage against the published per-RBP table",
        "python scripts/statistics.py statistics.stage=probing",
        True,
    ),
    "zero_shot_descriptives": Source(
        "results/statistics/zero_shot_descriptives.csv",
        "each zero-shot run over the 98 RBPs: mean, intervals, and how many experiments sit "
        "below or above chance",
        "python scripts/statistics.py statistics.stage=zero_shot",
        True,
    ),
    "zero_shot_contrasts": Source(
        "results/statistics/zero_shot_contrasts.csv",
        "the paired contrasts inside the length group and inside the encoder group",
        "python scripts/statistics.py statistics.stage=zero_shot",
        True,
    ),
    "zero_shot_vs_chance": Source(
        "results/statistics/zero_shot_vs_chance.csv",
        "each run against chance, Holm-adjusted within the metric",
        "python scripts/statistics.py statistics.stage=zero_shot",
        True,
    ),
    "zero_shot_length_trend": Source(
        "results/statistics/zero_shot_length_trend.csv",
        "the window-length trend fitted inside each RBP",
        "python scripts/statistics.py statistics.stage=zero_shot",
        True,
    ),
    "zero_shot_checks": Source(
        "results/statistics/zero_shot_checks.csv",
        "the zero-shot stage against the saved per-RBP values",
        "python scripts/statistics.py statistics.stage=zero_shot",
        True,
    ),
    "selection_counts": Source(
        "results/probing/selection/split_counts.csv",
        "the probing dataset: windows, genes and class balance of every RBP and split",
        "python scripts/probing_sites.py (step 1 of docs/PROBING.md)",
        False,
    ),
    "selection_overlaps": Source(
        "results/probing/selection/split_overlaps.csv",
        "what the probing splits share: gene ids, window positions, window sequence, homologues",
        "python scripts/probing_sites.py (step 1 of docs/PROBING.md)",
        False,
    ),
}


@dataclass(frozen=True)
class Claim:
    """One number the audit states, and where it comes from.

    Parameters
    ----------
    id : str
        Short id, quoted in ``docs/RESEARCH_AUDIT.md`` as ``[<id>]``.
    section : str
        The audit section the claim belongs to.
    statement : str
        What the number means, in one line.
    source : str
        Key in :data:`SOURCES`.
    column : str or tuple of str
        The column read. ``ratio`` takes two: numerator and denominator. ``sum`` may take
        several, and adds them all.
    where : dict
        Row filters. A plain value means equality; a ``(operator, value)`` pair means one of
        ``<``, ``<=``, ``>``, ``>=``, ``!=``; ``("in", [...])`` means membership.
    reduce : str
        How the selected rows become one number (:data:`Reduce`). ``single`` requires one
        distinct value, which is the strictest and the default.
    fmt : str
        How the value is written in the document (:data:`Format`).
    unit : str
        The unit of the number, e.g. ``AUROC`` or ``RBPs``.
    document : bool
        Whether ``docs/RESEARCH_AUDIT.md`` must quote it. ``False`` keeps a number in the table
        that the document only refers to in words.
    """

    id: str
    section: str
    statement: str
    source: str
    column: str | tuple[str, str]
    where: dict[str, Any] = field(default_factory=dict)
    reduce: Reduce = "single"
    fmt: Format = "f4"
    unit: str = "AUROC"
    document: bool = True


def _select(frame: pd.DataFrame, where: dict[str, Any]) -> pd.DataFrame:
    """Apply a claim's row filters.

    Parameters
    ----------
    frame : pandas.DataFrame
        The source table.
    where : dict
        Filters, as described in :class:`Claim`.

    Returns
    -------
    pandas.DataFrame
        The selected rows.

    Raises
    ------
    KeyError
        If a filter names a column the table does not have.
    ValueError
        If a filter uses an unknown operator.
    """
    mask = pd.Series(True, index=frame.index)
    for column, condition in where.items():
        if column not in frame.columns:
            raise KeyError(f"{column!r} is not a column of this source")
        values = frame[column]
        if isinstance(condition, tuple):
            operator, target = condition
            if operator == "in":
                mask &= values.isin(list(target))
            elif operator == "<":
                mask &= values < target
            elif operator == "<=":
                mask &= values <= target
            elif operator == ">":
                mask &= values > target
            elif operator == ">=":
                mask &= values >= target
            elif operator == "!=":
                mask &= values != target
            else:
                raise ValueError(f"unknown filter operator {operator!r}")
        else:
            mask &= values == condition
    return frame[mask]


def _reduce(rows: pd.DataFrame, claim: Claim) -> float:
    """Reduce a claim's rows to one number.

    Parameters
    ----------
    rows : pandas.DataFrame
        The rows :func:`_select` kept.
    claim : Claim
        The claim, for its column and reduction.

    Returns
    -------
    float
        The value.

    Raises
    ------
    ValueError
        If no row was selected, if ``single`` finds more than one distinct value, or if the
        reduction is unknown.
    TypeError
        If a reduction that takes one column was given several.
    """
    if claim.reduce == "count":
        return float(len(rows))  # no matching row is an answer here, not a failure
    if rows.empty:
        raise ValueError(f"{claim.id}: no row of {claim.source} matches {claim.where}")
    if claim.reduce == "ratio":
        numerator, denominator = claim.column
        total = float(rows[denominator].sum())
        if total == 0:
            raise ValueError(f"{claim.id}: the denominator {denominator} sums to zero")
        return float(rows[numerator].sum()) / total
    column = claim.column
    if claim.reduce == "sum" and not isinstance(column, str):
        return float(sum(float(rows[name].sum()) for name in column))
    if not isinstance(column, str):
        raise TypeError(f"{claim.id}: {claim.reduce} takes one column, got {column!r}")
    values = rows[column]
    if claim.reduce == "single":
        distinct = values.dropna().unique()
        if len(distinct) != 1:
            raise ValueError(f"{claim.id}: expected one value in {column}, got {list(distinct)}")
        return float(distinct[0])
    if claim.reduce == "nunique":
        return float(values.nunique())
    if claim.reduce == "sd":
        return float(values.std(ddof=1))
    reductions = {"mean": np.mean, "sum": np.sum, "min": np.min, "max": np.max}
    if claim.reduce not in reductions:
        raise ValueError(f"{claim.id}: unknown reduction {claim.reduce!r}")
    return float(reductions[claim.reduce](values.to_numpy(dtype=float)))


def resolve(claim: Claim, root: Path) -> float:
    """Re-derive one claim's value from its source table.

    Parameters
    ----------
    claim : Claim
        The claim.
    root : pathlib.Path
        The repository root, which :data:`SOURCES` paths are relative to.

    Returns
    -------
    float
        The value, taken from the table and nowhere else.
    """
    frame = pd.read_csv(root / SOURCES[claim.source].path)
    return _reduce(_select(frame, claim.where), claim)


def present(claim: Claim, root: Path) -> bool:
    """Whether a claim's source table exists on this machine.

    Parameters
    ----------
    claim : Claim
        The claim.
    root : pathlib.Path
        The repository root.

    Returns
    -------
    bool
        ``True`` if the source file is there.
    """
    return (root / SOURCES[claim.source].path).exists()


def format_value(value: float, fmt: Format) -> str:
    """Write a value the way the document writes it.

    Parameters
    ----------
    value : float
        The value.
    fmt : str
        One of :data:`Format`.

    Returns
    -------
    str
        The string the document must contain on the claim's line.

    Raises
    ------
    ValueError
        If ``fmt`` is unknown.
    """
    if fmt == "int":
        return f"{round(value)}"
    if fmt == "comma":
        return f"{round(value):,}"
    if fmt == "sci":
        return f"{value:.1e}"
    if fmt in {"f3", "f4", "f5"}:
        return f"{value:.{int(fmt[1])}f}"
    raise ValueError(f"unknown format {fmt!r}")
