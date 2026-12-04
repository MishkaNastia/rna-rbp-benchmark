"""Steps 1-7 on whole split files, one file at a time (Step 8).

:func:`process_file` loads one rbpkit split file and runs the validated steps in order:
:func:`~src.data.sites.clean_gene_rows`, :func:`~src.data.windows.add_windows` (windows
before exploding), :func:`~src.data.windows.explode_windows`,
:func:`~src.data.labels.add_binary_label`,
:func:`~src.data.metadata.add_experiment_metadata` and
:func:`~src.data.identifiers.add_identifiers`, checking each step with its ``check_*``
function. The full gene sequences (``seq_col``) only exist inside the call; it returns the
site table (:data:`src.data.schema.FINAL_DTYPES`) and an account of what was excluded.
:func:`iter_process_files` and :func:`process_files` do this file by file;
:func:`write_site_tables` writes each RBP's sites to its own Parquet file
(``<RBP>/<split>.parquet``).
"""

from __future__ import annotations

import hashlib
import logging
from collections.abc import Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from src.data.checks import (
    check_clean_rows,
    check_experiment_metadata,
    check_identifiers,
    check_input_rows,
    check_labels,
    check_window_sites,
    check_windows,
    require_checks,
)
from src.data.clip import load_split
from src.data.discover import SplitFileInfo, parse_split_path
from src.data.identifiers import add_identifiers, duplicate_summary
from src.data.labels import add_binary_label
from src.data.metadata import add_experiment_metadata
from src.data.profiling import StepStats, profile
from src.data.schema import arrow_schema, empty_site_table, schema_matches
from src.data.sequence_set import rbp_file
from src.data.sites import clean_gene_rows
from src.data.windows import add_windows, explode_windows

log = logging.getLogger(__name__)


@dataclass(frozen=True)
class ProcessedFile:
    """Result of :func:`process_file` for one split file.

    Attributes
    ----------
    info : SplitFileInfo
        Metadata of the source path.
    sites : pandas.DataFrame
        Final site table (:data:`src.data.schema.FINAL_DTYPES`), index ``0..n-1``.
    invalid : pandas.DataFrame
        Sites removed because the gene is shorter than one window (a record), with
        ``cell_line``, ``replicate`` and ``split`` of the source file.
    counts : dict of str to int
        Exclusion accounting: ``input rows = rows without sites + rows with sites`` and
        ``sites = final sites + sites without window``; also labels, shifted windows and
        duplicate counts of :func:`src.data.identifiers.duplicate_summary`.
    checks : dict of str to bool
        Results of every step's ``check_*`` function (empty if not validated).
    """

    info: SplitFileInfo
    sites: pd.DataFrame
    invalid: pd.DataFrame
    counts: dict[str, int]
    checks: dict[str, bool] = field(default_factory=dict)


def process_file(
    path: str | Path,
    window: int,
    *,
    drop_columns: Sequence[str],
    splits: Sequence[str] | None = None,
    validate: bool = True,
) -> ProcessedFile:
    """Run steps 1-7 on one split file.

    Parameters
    ----------
    path : str or Path
        ``<clip_dir>/<protocol>_<cell_line>/<RBP>/rep<N>_<split>.parquet``.
    window : int
        Window radius W (``window_radius(cfg.data.length)``).
    drop_columns : sequence of str
        Gene-level columns removed in step 2 (``cfg.preprocessing.drop_columns``).
    splits : sequence of str, optional
        Allowed splits (``cfg.data.splits``).
    validate : bool, default True
        Run every step's ``check_*`` function and raise if one fails.

    Returns
    -------
    ProcessedFile
        Site table, removed sites without a window, exclusion counts and check results.
        The input file is only read.

    Raises
    ------
    ValueError
        If the path is invalid, a step rejects the data, or (``validate``) a check fails.
    """
    info = parse_split_path(path, splits)
    raw = load_split(info.path.parent.parent, info.rbp, info.replicate, info.split)
    checks: dict[str, bool] = {}

    def record(step: str, results: Mapping[str, bool]) -> None:
        checks.update({f"{step}: {name}": passed for name, passed in results.items()})

    if validate:
        record("1 input", check_input_rows(raw))
    genes = clean_gene_rows(raw, drop_columns)
    if validate:
        record("2 clean", check_clean_rows(raw, genes, drop_columns))
    counts = {
        "input rows": len(raw),
        "rows without sites (removed)": len(raw) - len(genes),
        "rows with sites": len(genes),
    }
    del raw

    windowed = add_windows(genes, window)
    del genes
    if validate:
        record("3 windows", check_windows(windowed, window))
    exploded = explode_windows(windowed)
    if validate:
        record("4 explode", check_window_sites(windowed, exploded))
    del windowed

    labelled = add_binary_label(exploded.sites)
    if validate:
        record("5 labels", check_labels(labelled))
    annotated = add_experiment_metadata(labelled, info)
    if validate:
        record("6 metadata", check_experiment_metadata(labelled, annotated, info))
    sites = add_identifiers(annotated)
    if validate:
        record("7 identifiers", check_identifiers(annotated, sites))
        checks["8 schema: final columns and dtypes"] = schema_matches(sites)

    duplicates = duplicate_summary(sites)
    counts.update(
        {
            "sites": len(sites) + len(exploded.invalid),
            "sites without window (removed)": len(exploded.invalid),
            "final sites": len(sites),
            "positives": int(sites["label"].sum()),
            "negatives": int((sites["label"] == 0).sum()),
            "shifted windows": int((sites["clip_index"] != sites["window"]).sum()),
            "duplicate observations (rows)": int(duplicates["duplicate observations: rows"]),
            "duplicate observations (site_ids)": int(
                duplicates["duplicate observations: site_ids"]
            ),
            "shared genomic sites (rows)": int(duplicates["shared genomic sites: rows"]),
            "shared genomic sites (conflicting labels)": int(
                duplicates["shared genomic sites: conflicting labels"]
            ),
            "identical windows (rows)": int(duplicates["identical windows: rows"]),
            "identical windows (conflicting labels)": int(
                duplicates["identical windows: conflicting labels"]
            ),
        }
    )
    if validate:
        try:
            require_checks(checks)
        except ValueError as err:
            raise ValueError(f"{info.path}: {err}") from err
    return ProcessedFile(
        info=info,
        sites=sites,
        invalid=add_experiment_metadata(exploded.invalid, info),
        counts=counts,
        checks=checks,
    )


def iter_process_files(
    paths: Iterable[str | Path],
    window: int,
    *,
    drop_columns: Sequence[str],
    splits: Sequence[str] | None = None,
    validate: bool = True,
) -> Iterator[tuple[ProcessedFile, StepStats]]:
    """Process split files one at a time, yielding each result with its time and memory.

    Only one file's gene sequences are in memory at a time. Note that measuring memory
    resets the process's peak counter (see :func:`src.data.profiling.profile`).

    Parameters
    ----------
    paths : iterable of str or Path
        Split files, processed in the given order.
    window : int
        Window radius W.
    drop_columns : sequence of str
        Columns removed in step 2.
    splits : sequence of str, optional
        Allowed splits.
    validate : bool, default True
        Validate every step (see :func:`process_file`).

    Yields
    ------
    tuple of (ProcessedFile, StepStats)
    """
    for path in paths:
        yield profile(
            process_file,
            path,
            window,
            drop_columns=drop_columns,
            splits=splits,
            validate=validate,
        )


def summary_row(processed: ProcessedFile, stats: StepStats) -> dict[str, object]:
    """One row of a per-file summary: path metadata, counts, checks, time and memory.

    Parameters
    ----------
    processed : ProcessedFile
        Result of :func:`process_file`.
    stats : StepStats
        Its time and memory (:func:`iter_process_files`).

    Returns
    -------
    dict
    """
    info = processed.info
    return {
        "path": str(info.path),
        "cell_line": info.cell_line,
        "rbp": info.rbp,
        "replicate": info.replicate,
        "split": info.split,
        **processed.counts,
        "checks passed": sum(processed.checks.values()),
        "checks": len(processed.checks),
        "seconds": round(stats.seconds, 2),
        "peak_gb": round(stats.peak_gb, 2),
    }


@dataclass(frozen=True)
class ProcessedFiles:
    """Result of :func:`process_files`.

    Attributes
    ----------
    sites : pandas.DataFrame
        Site tables of all files, concatenated in processing order, index ``0..n-1``.
    invalid : pandas.DataFrame
        Removed sites without a window, all files.
    summary : pandas.DataFrame
        One row per file: path metadata, exclusion counts, checks passed, seconds and
        peak memory (GB).
    """

    sites: pd.DataFrame
    invalid: pd.DataFrame
    summary: pd.DataFrame


def process_files(
    paths: Iterable[str | Path],
    window: int,
    *,
    drop_columns: Sequence[str],
    splits: Sequence[str] | None = None,
    validate: bool = True,
) -> ProcessedFiles:
    """Process split files one at a time and combine their site tables.

    Parameters
    ----------
    paths : iterable of str or Path
        Split files, processed in the given order.
    window : int
        Window radius W.
    drop_columns : sequence of str
        Columns removed in step 2.
    splits : sequence of str, optional
        Allowed splits.
    validate : bool, default True
        Validate every step of every file.

    Returns
    -------
    ProcessedFiles
        Combined site table, removed sites and a per-file summary. Only the site tables
        are kept between files, not the gene sequences.
    """
    tables, invalid, rows = [], [], []
    for processed, stats in iter_process_files(
        paths, window, drop_columns=drop_columns, splits=splits, validate=validate
    ):
        tables.append(processed.sites)
        invalid.append(processed.invalid)
        rows.append(summary_row(processed, stats))
    sites = pd.concat(tables, ignore_index=True) if tables else empty_site_table()
    removed = pd.concat(invalid, ignore_index=True) if invalid else pd.DataFrame()
    return ProcessedFiles(sites=sites, invalid=removed, summary=pd.DataFrame(rows))


def write_site_tables(
    paths: Iterable[str | Path],
    window: int,
    sites_dir: str | Path,
    excluded_path: str | Path,
    *,
    drop_columns: Sequence[str],
    splits: Sequence[str] | None = None,
    validate: bool = True,
) -> pd.DataFrame:
    """Process split files one at a time and write each RBP's sites to its own Parquet file.

    The sites of a source file go to ``<sites_dir>/<RBP>/<split>.parquet``
    (:func:`src.data.sequence_set.rbp_file`), one row group per source file, so the cell
    lines and replicates of an RBP share one file per split. The files are processed
    grouped by output file (a stable sort by RBP and split, which keeps the given order
    within an RBP): each output file is written while its source files are processed and
    closed before the next one starts. Only one source file is in memory at a time. The
    schema is :func:`src.data.schema.arrow_schema` (writing fails on a missing value).

    Parameters
    ----------
    paths : iterable of str or Path
        Split files.
    window : int
        Window radius W.
    sites_dir : str or Path
        Folder for the RBP files (created if needed); files written here are replaced.
    excluded_path : str or Path
        Parquet file for the sites without a window (all files).
    drop_columns : sequence of str
        Columns removed in step 2.
    splits : sequence of str, optional
        Allowed splits.
    validate : bool, default True
        Validate every step of every file (see :func:`process_file`).

    Returns
    -------
    pandas.DataFrame
        Per-file summary (:func:`summary_row`), in processing order.
    """
    infos = [parse_split_path(path, splits) for path in paths]
    ordered = [info.path for info in sorted(infos, key=lambda info: (info.rbp, info.split))]
    schema = arrow_schema()
    rows, excluded = [], []
    writer: pq.ParquetWriter | None = None
    target: Path | None = None
    written = {"sites": 0, "files": 0}

    def close() -> None:
        if writer is not None:
            writer.close()
            log.info(
                "wrote %s/%s: %d sites from %d files",
                target.parent.name,
                target.name,
                written["sites"],
                written["files"],
            )

    try:
        for i, (processed, stats) in enumerate(
            iter_process_files(
                ordered, window, drop_columns=drop_columns, splits=splits, validate=validate
            ),
            start=1,
        ):
            info = processed.info
            path = rbp_file(sites_dir, info.rbp, info.split)
            if path != target:
                close()
                path.parent.mkdir(parents=True, exist_ok=True)
                writer, target = pq.ParquetWriter(path, schema), path
                written.update(sites=0, files=0)
            writer.write_table(
                pa.Table.from_pandas(processed.sites, schema=schema, preserve_index=False)
            )
            written["sites"] += len(processed.sites)
            written["files"] += 1
            excluded.append(processed.invalid)
            row = summary_row(processed, stats)
            rows.append(row)
            log.info(
                "[%d/%d] %s/%s/%s: %d sites, %d without window, %d/%d checks, %.1f s, peak %.1f GB",
                i,
                len(ordered),
                info.dataset,
                info.rbp,
                info.path.name,
                row["final sites"],
                row["sites without window (removed)"],
                row["checks passed"],
                row["checks"],
                row["seconds"],
                row["peak_gb"],
            )
        close()
    except BaseException:
        if writer is not None:
            writer.close()
        raise
    removed = pd.concat(excluded, ignore_index=True) if excluded else pd.DataFrame()
    removed.to_parquet(excluded_path, index=False)
    return pd.DataFrame(rows)


def file_fingerprints(paths: Iterable[str | Path]) -> pd.DataFrame:
    """Size, modification time and SHA-256 of files, to show they were not changed.

    Parameters
    ----------
    paths : iterable of str or Path
        Files to fingerprint.

    Returns
    -------
    pandas.DataFrame
        Columns ``path``, ``size``, ``mtime_ns``, ``sha256``, one row per file.
    """
    rows = []
    for path in map(Path, paths):
        digest = hashlib.sha256()
        with path.open("rb") as handle:
            for block in iter(lambda: handle.read(1 << 24), b""):
                digest.update(block)
        stat = path.stat()
        rows.append(
            {
                "path": str(path),
                "size": stat.st_size,
                "mtime_ns": stat.st_mtime_ns,
                "sha256": digest.hexdigest(),
            }
        )
    return pd.DataFrame(rows, columns=["path", "size", "mtime_ns", "sha256"])
