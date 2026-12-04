"""Shared parts of the independent checks: the check record, the output columns, report files.

Nothing in :mod:`src.verify` imports :mod:`src.data`. The columns and rules of the pipeline are
written again here, so a mistake in the pipeline code is not repeated by the code that checks it.
"""

from __future__ import annotations

import re
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

#: Columns of a prepared ``<RBP>/<split>.parquet``, in order, with their Arrow types.
OUTPUT_TYPES: dict[str, str] = {
    "gene_id": "string",
    "pos_col": "int64",
    "chrom_col": "string",
    "start_col": "int64",
    "end_col": "int64",
    "strand_col": "string",
    "region_col": "string",
    "RBP": "string",
    "is_crosslinked": "bool",
    "seq": "string",
    "clip_index": "int64",
    "window": "int64",
    "length": "int64",
    "label": "int64",
    "cell_line": "string",
    "replicate": "int64",
    "split": "string",
    "site_id": "string",
    "seq_id": "string",
}
OUTPUT_COLUMNS = list(OUTPUT_TYPES)
#: Records of a finished set in its report folder (``prepare_sequences.log`` is for people).
REPORT_FILES = ("summary.csv", "excluded.parquet", "sources.csv", "config.yaml")
#: RBP folders with these prefixes are not RBPs (a running job's staging folder, a user's copy).
SKIPPED_PREFIXES = (".", "_")
#: Name of an rbpkit split file: ``rep<N>_<split>.parquet``.
SPLIT_FILE_RE = re.compile(r"rep(?P<replicate>\d+)_(?P<split>[A-Za-z]+)\.parquet")
#: Text columns of ``summary.csv`` and ``sources.csv``, read as written.
_TEXT_COLUMNS = {"path": "str", "cell_line": "str", "rbp": "str", "split": "str", "sha256": "str"}


@dataclass(frozen=True)
class Check:
    """One check of a sequence set.

    Attributes
    ----------
    name : str
        What was checked, starting with its group, e.g. ``"genome: every window = ..."``.
    passed : bool
        Whether it holds.
    detail : str
        What differed, for a failed check; empty if it passed.
    """

    name: str
    passed: bool
    detail: str = ""


class CheckList:
    """Collects the checks of one group, each name prefixed with the group.

    Parameters
    ----------
    group : str
        Group of the checks, e.g. ``"rebuild"``.
    """

    def __init__(self, group: str) -> None:
        self.prefix = f"{group}: "
        self.checks: list[Check] = []

    def add(self, name: str, passed: object, detail: str = "") -> bool:
        """Record one check; ``detail`` is kept only if it failed.

        Parameters
        ----------
        name : str
            What is checked.
        passed : object
            Whether it holds (anything with a truth value, e.g. a NumPy bool).
        detail : str, optional
            What differed.

        Returns
        -------
        bool
            Whether it passed.
        """
        ok = bool(passed)
        self.checks.append(Check(self.prefix + name, ok, "" if ok else detail))
        return ok


class VerificationError(ValueError):
    """A sequence set failed independent checks.

    Parameters
    ----------
    checks : list of Check
        Every check that ran; :attr:`checks` keeps them.
    """

    def __init__(self, checks: list[Check]) -> None:
        self.checks = checks
        failed = [check for check in checks if not check.passed]
        lines = [f"{len(failed)} of {len(checks)} checks failed:"]
        for check in failed:
            lines.append(f"- {check.name}" + (f"\n{check.detail}" if check.detail else ""))
        super().__init__("\n".join(lines))


def type_ok(arrow_type: object, expected: str) -> bool:
    """Whether an Arrow type is the pipeline's (``large_string`` counts as ``string``).

    Parameters
    ----------
    arrow_type : object
        Arrow type of a column, e.g. ``pa.int64()``.
    expected : str
        ``"string"``, ``"int64"`` or ``"bool"``.

    Returns
    -------
    bool
    """
    found = str(arrow_type)
    return found == expected or (expected == "string" and found == "large_string")


def read_report_csv(path: str | Path) -> pd.DataFrame:
    """Read ``summary.csv`` or ``sources.csv`` with its text as written.

    pandas' defaults would read an RBP named ``NA`` or ``None`` as a missing value; only an
    empty field is missing here.

    Parameters
    ----------
    path : str or Path
        The CSV file.

    Returns
    -------
    pandas.DataFrame
    """
    return pd.read_csv(path, dtype=_TEXT_COLUMNS, keep_default_na=False, na_values=[""])


def failed_checks(checks: Iterable[Check]) -> list[Check]:
    """The checks that did not pass.

    Parameters
    ----------
    checks : iterable of Check

    Returns
    -------
    list of Check
    """
    return [check for check in checks if not check.passed]
