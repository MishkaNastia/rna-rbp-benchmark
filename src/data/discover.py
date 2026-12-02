"""Find the rbpkit split files under ``paths.clip_dir`` and read their metadata from the paths.

Expected layout::

    <clip_dir>/<protocol>_<cell_line>/<RBP>/rep<N>_<split>.parquet

Each RBP folder also holds ``rep<N>_report.json`` and ``gtfs/``. These are known and not
reported. Only paths are inspected: no file is opened.
"""

from __future__ import annotations

import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

SPLIT_FILE_RE = re.compile(r"rep(?P<replicate>\d+)_(?P<split>[A-Za-z]+)\.parquet")
DATASET_RE = re.compile(r"(?P<protocol>[A-Za-z]+)_(?P<cell_line>\w+)")
KNOWN_EXTRA_RE = re.compile(r"rep\d+_report\.json|gtfs")

FILE_COLUMNS = ["cell_line", "rbp", "replicate", "split", "dataset", "path"]
ISSUE_COLUMNS = ["kind", "dataset", "rbp", "item", "detail"]


@dataclass(frozen=True)
class SplitFiles:
    """Result of :func:`discover_split_files`.

    Attributes
    ----------
    files : pandas.DataFrame
        One row per split file, columns ``FILE_COLUMNS``. Only configured datasets,
        replicates and splits.
    issues : pandas.DataFrame
        One row per problem, columns ``ISSUE_COLUMNS``. ``kind`` is ``"missing"`` or
        ``"unexpected"``.
    """

    files: pd.DataFrame
    issues: pd.DataFrame


def cell_line_of(dataset: str) -> str:
    """Cell line of a dataset folder name, e.g. ``"eCLIP_HepG2"`` -> ``"HepG2"``.

    Parameters
    ----------
    dataset : str
        Folder name ``<protocol>_<cell_line>``.

    Returns
    -------
    str
        The cell line part.

    Raises
    ------
    ValueError
        If the name is not ``<protocol>_<cell_line>``.
    """
    match = DATASET_RE.fullmatch(dataset)
    if match is None:
        raise ValueError(f"Dataset folder {dataset!r} is not named <protocol>_<cell_line>")
    return match["cell_line"]


def dataset_dirs(protocol: str, cell_lines: Sequence[str]) -> list[str]:
    """Dataset folder names ``<protocol>_<cell_line>`` (``data.protocol``, ``data.cell_lines``).

    Parameters
    ----------
    protocol : str
        CLIP protocol, e.g. ``"eCLIP"``.
    cell_lines : sequence of str
        Cell lines, e.g. ``["HepG2", "K562"]``.

    Returns
    -------
    list of str
        E.g. ``["eCLIP_HepG2", "eCLIP_K562"]``.

    Raises
    ------
    ValueError
        If a name is not ``<protocol>_<cell_line>`` (see :func:`cell_line_of`).
    """
    names = [f"{protocol}_{cell_line}" for cell_line in cell_lines]
    for name in names:
        cell_line_of(name)
    return names


@dataclass(frozen=True)
class SplitFileInfo:
    """Experimental metadata of one split file, read from its path.

    Attributes
    ----------
    dataset : str
        Dataset folder, e.g. ``"eCLIP_HepG2"``.
    cell_line : str
        Cell line from the dataset folder, e.g. ``"HepG2"``.
    rbp : str
        Protein folder name, e.g. ``"AUH"``.
    replicate : int
        Replicate number from the file name.
    split : str
        Split from the file name, e.g. ``"train"``.
    path : Path
        The parsed path.
    """

    dataset: str
    cell_line: str
    rbp: str
    replicate: int
    split: str
    path: Path


def parse_split_path(path: str | Path, splits: Sequence[str] | None = None) -> SplitFileInfo:
    """Read dataset, cell line, RBP, replicate and split from a split file path.

    Uses the same file name pattern (``SPLIT_FILE_RE``) and dataset parsing
    (:func:`cell_line_of`) as :func:`discover_split_files`.

    Parameters
    ----------
    path : str or Path
        ``.../<protocol>_<cell_line>/<RBP>/rep<N>_<split>.parquet``, absolute or relative.
    splits : sequence of str, optional
        Allowed splits (``cfg.data.splits``). Default: any.

    Returns
    -------
    SplitFileInfo
        The metadata. The file is not opened.

    Raises
    ------
    ValueError
        If the file name is not ``rep<N>_<split>.parquet``, the path has no
        ``<dataset>/<RBP>/`` folders, the dataset folder is not
        ``<protocol>_<cell_line>``, or the split is not in ``splits``.
    """
    path = Path(path)
    match = SPLIT_FILE_RE.fullmatch(path.name)
    if match is None:
        raise ValueError(f"Not a split file name rep<N>_<split>.parquet: {path}")
    rbp, dataset = path.parent.name, path.parent.parent.name
    if not rbp or not dataset:
        raise ValueError(f"Expected <dataset>/<RBP>/{path.name}, got: {path}")
    try:
        cell_line = cell_line_of(dataset)
    except ValueError as err:
        raise ValueError(f"{err}: {path}") from err
    split = match["split"]
    if splits is not None and split not in splits:
        raise ValueError(f"Split {split!r} not in {list(splits)}: {path}")
    return SplitFileInfo(
        dataset=dataset,
        cell_line=cell_line,
        rbp=rbp,
        replicate=int(match["replicate"]),
        split=split,
        path=path,
    )


def discover_split_files(
    clip_dir: str | Path,
    datasets: Sequence[str],
    splits: Sequence[str],
    replicates: Sequence[int],
) -> SplitFiles:
    """List the split files of the configured datasets and report gaps and extras.

    Parameters
    ----------
    clip_dir : str or Path
        rbpkit output folder (``cfg.paths.clip_dir``).
    datasets : sequence of str
        Dataset folders to include (``dataset_dirs(cfg.data.protocol, cfg.data.cell_lines)``).
    splits : sequence of str
        Expected splits per replicate (``cfg.data.splits``).
    replicates : sequence of int
        Expected replicates per RBP (``cfg.data.replicates``).

    Returns
    -------
    SplitFiles
        The files found and the issues. Missing: configured dataset, replicate or split
        file not found, or an RBP folder without split files. Unexpected: folders in
        ``clip_dir`` that are not configured, unknown files, and split files whose
        replicate or split is not configured (these are left out of ``files``).

    Raises
    ------
    FileNotFoundError
        If ``clip_dir`` does not exist.
    ValueError
        If a configured dataset name is not ``<protocol>_<cell_line>``.
    """
    clip_dir = Path(clip_dir)
    if not clip_dir.is_dir():
        raise FileNotFoundError(f"CLIP folder not found: {clip_dir}")
    datasets, splits, replicates = list(datasets), list(splits), [int(r) for r in replicates]
    cell_lines = {dataset: cell_line_of(dataset) for dataset in datasets}

    rows: list[dict] = []
    issues: list[dict] = []

    def report(kind: str, dataset: str | None, rbp: str | None, item: str, detail: str) -> None:
        issues.append(
            {"kind": kind, "dataset": dataset, "rbp": rbp, "item": item, "detail": detail}
        )

    for entry in sorted(clip_dir.iterdir()):
        if entry.name not in cell_lines:
            what = "folder not in configured datasets" if entry.is_dir() else "file in clip_dir"
            report("unexpected", None, None, entry.name, what)

    for dataset, cell_line in cell_lines.items():
        dataset_dir = clip_dir / dataset
        if not dataset_dir.is_dir():
            report("missing", dataset, None, dataset, "dataset folder not found")
            continue
        for rbp_dir in sorted(dataset_dir.iterdir()):
            if not rbp_dir.is_dir():
                report("unexpected", dataset, None, rbp_dir.name, "file next to RBP folders")
                continue
            rbp = rbp_dir.name
            found: dict[int, set[str]] = {}
            for path in sorted(rbp_dir.iterdir()):
                match = SPLIT_FILE_RE.fullmatch(path.name)
                if match is None:
                    if not KNOWN_EXTRA_RE.fullmatch(path.name):
                        report("unexpected", dataset, rbp, path.name, "unknown file")
                    continue
                replicate, split = int(match["replicate"]), match["split"]
                if replicate not in replicates or split not in splits:
                    report(
                        "unexpected", dataset, rbp, path.name, "replicate or split not configured"
                    )
                    continue
                found.setdefault(replicate, set()).add(split)
                rows.append(
                    {
                        "cell_line": cell_line,
                        "rbp": rbp,
                        "replicate": replicate,
                        "split": split,
                        "dataset": dataset,
                        "path": path,
                    }
                )
            if not found:
                report("missing", dataset, rbp, rbp, "no split files")
                continue
            for replicate in replicates:
                if replicate not in found:
                    report("missing", dataset, rbp, f"rep{replicate}", "replicate not found")
                    continue
                for split in splits:
                    if split not in found[replicate]:
                        name = f"rep{replicate}_{split}.parquet"
                        report("missing", dataset, rbp, name, "split file not found")

    files = pd.DataFrame(rows, columns=FILE_COLUMNS)
    files["split"] = pd.Categorical(files["split"], categories=splits, ordered=True)
    files = files.sort_values(["cell_line", "rbp", "replicate", "split"], ignore_index=True)
    return SplitFiles(files=files, issues=pd.DataFrame(issues, columns=ISSUE_COLUMNS))


def format_tree(clip_dir: str | Path, n_rbps: int = 3) -> str:
    """Text tree of ``clip_dir/<dataset>/<RBP>/``, for display.

    Parameters
    ----------
    clip_dir : str or Path
        rbpkit output folder (``cfg.paths.clip_dir``).
    n_rbps : int, default 3
        RBP folders listed per dataset; the files of the first one are listed too.

    Returns
    -------
    str
        One line per entry, with the number of RBP folders per dataset.
    """
    clip_dir = Path(clip_dir)
    lines = [f"{clip_dir.name}/"]
    for dataset in sorted(clip_dir.iterdir()):
        rbps = sorted(dataset.iterdir()) if dataset.is_dir() else []
        lines.append(f"├── {dataset.name}/  ({len(rbps)} entries)")
        for i, rbp in enumerate(rbps[:n_rbps]):
            lines.append(f"│   ├── {rbp.name}/")
            if i == 0 and rbp.is_dir():
                for path in sorted(rbp.iterdir()):
                    extra = f"/  ({sum(1 for _ in path.iterdir())} files)" if path.is_dir() else ""
                    lines.append(f"│   │   ├── {path.name}{extra}")
        if len(rbps) > n_rbps:
            lines.append(f"│   └── ... {len(rbps) - n_rbps} more")
    return "\n".join(lines)


def summarize_split_files(files: pd.DataFrame) -> pd.DataFrame:
    """Counts per cell line: RBPs, RBP-replicates and split files, plus a total row.

    Parameters
    ----------
    files : pandas.DataFrame
        ``SplitFiles.files`` from :func:`discover_split_files`.

    Returns
    -------
    pandas.DataFrame
        Index: cell lines and ``"total"``; columns ``rbps``, ``rbp_replicates``,
        ``split_files``. The total counts distinct RBP names.
    """
    rbp_reps = files.drop_duplicates(["cell_line", "rbp", "replicate"])
    summary = pd.DataFrame(
        {
            "rbps": files.groupby("cell_line")["rbp"].nunique(),
            "rbp_replicates": rbp_reps.groupby("cell_line").size(),
            "split_files": files.groupby("cell_line").size(),
        }
    )
    summary.loc["total"] = [files["rbp"].nunique(), len(rbp_reps), len(files)]
    return summary


def rbp_overlap(files: pd.DataFrame) -> pd.Series:
    """Number of RBPs found in all cell lines, and only in each one.

    Parameters
    ----------
    files : pandas.DataFrame
        ``SplitFiles.files`` from :func:`discover_split_files`.

    Returns
    -------
    pandas.Series
        ``"in all"`` and ``"only <cell line>"`` counts.
    """
    by_line = {line: set(group["rbp"]) for line, group in files.groupby("cell_line")}
    shared = set.intersection(*by_line.values()) if by_line else set()
    counts = {"in all": len(shared)}
    counts.update({f"only {line}": len(rbps - shared) for line, rbps in by_line.items()})
    return pd.Series(counts, name="rbps")


def select_files(
    files: pd.DataFrame,
    split: str | None = None,
    selectors: Sequence[Mapping[str, object]] | None = None,
) -> pd.DataFrame:
    """Rows of a discovery table for one split and/or matching any of the selectors.

    Parameters
    ----------
    files : pandas.DataFrame
        ``SplitFiles.files`` from :func:`discover_split_files`.
    split : str, optional
        Keep only this split, e.g. ``"train"``.
    selectors : sequence of mappings, optional
        Each maps column names to values, e.g. ``{"cell_line": "HepG2", "rbp": "AUH",
        "replicate": 1}``; a file is kept if it matches all values of any selector.

    Returns
    -------
    pandas.DataFrame
        The selected rows in their original order, index ``0..n-1``.

    Raises
    ------
    ValueError
        If a selector names an unknown column or matches no file.
    """
    selected = files if split is None else files[files["split"] == split]
    if selectors is not None:
        keep = pd.Series(False, index=selected.index)
        for selector in selectors:
            selector = dict(selector)
            unknown = [col for col in selector if col not in selected.columns]
            if unknown:
                raise ValueError(f"Unknown selector columns {unknown} in {selector}")
            match = pd.Series(True, index=selected.index)
            for col, value in selector.items():
                match &= selected[col] == value
            if not match.any():
                raise ValueError(f"No file matches {selector}")
            keep |= match
        selected = selected[keep]
    return selected.reset_index(drop=True)
