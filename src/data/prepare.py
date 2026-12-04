"""Prepare the RNA sequence dataset for one sequence length and split (Step 9, task ``prepare``).

Config: ``conf/prepare.yaml``. The entry point is ``scripts/prepare_sequences.py``, a Hydra
wrapper around :func:`prepare_sequences`. Run from the repository root::

    python scripts/prepare_sequences.py                       # data.length from conf/data/
    python scripts/prepare_sequences.py data.length=101
    python scripts/prepare_sequences.py -m data.length=21,51,101,201,301,601,1001

Each run checks ``data.length`` and derives the window radius, discovers the rbpkit split
files of ``data.split`` (``data.protocol`` x ``data.cell_lines``), processes them one at a
time, grouped by RBP, with :func:`src.data.pipeline.process_file` (the same functions as
the notebook), writes the sites of each RBP to its own Parquet file, validates the written
dataset, and only then moves the outputs into place (:mod:`src.data.sequence_set`):

- ``<paths.rbp_sequences_dir>/<RBP>/<split>.parquet``: the sites of one RBP in every
  selected cell line and replicate (:data:`src.data.schema.FINAL_DTYPES`), one row group
  per source file. ``paths.rbp_sequences_dir`` is ``<sequences_dir>/L<length>``, so the
  other splits of the RBP sit next to it.
- ``paths.sequence_report_dir`` (``<sequences_dir>/reports/L<length>/<split>``), the
  run's records: ``summary.csv`` (one row per source file: counts, exclusions, checks,
  time, memory), ``excluded.parquet`` (sites removed because their gene is shorter than
  ``data.length``), ``sources.csv`` (size, modification time and SHA-256 of every source
  file, taken before processing; the run checks that the files are unchanged afterwards),
  ``prepare_sequences.log`` (this run's part of the log file, for runs from the command
  line) and ``config.yaml`` (resolved configuration, moved in last: a report without it is
  an unfinished run).

A run writes the whole split of its length. With ``preprocessing.overwrite=true`` it
replaces the earlier report and every ``<RBP>/<split>.parquet`` of that length and split,
also those of RBPs it does not process; other splits are kept.

Before processing, every selected source file is checked to be a readable rbpkit split
file (:func:`src.data.validation.check_source_files`), so a bad file stops the run early.
Settings are checked before anything is read: ``preprocessing.overwrite`` and
``preprocessing.validate`` must be booleans (on the command line ``no`` or ``'false'``
arrive as text, which would count as true), ``preprocessing.max_files`` a positive whole
number or null. Everything is written before publishing starts, so publishing itself only
deletes and renames files.

Hydra also keeps the configuration and its own log in its run folder (``hydra.run.dir``).
:func:`prepare_sequences` itself does not need Hydra: tests and notebooks call it with a
config from :func:`src.config.load_config`.
"""

from __future__ import annotations

import logging
import os
import shutil
import time
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

import pandas as pd
from omegaconf import DictConfig, OmegaConf
from omegaconf.errors import InterpolationResolutionError

from src.data.checks import check_files_unchanged, check_sequence_files, require_checks
from src.data.discover import dataset_dirs, discover_split_files, select_files
from src.data.pipeline import file_fingerprints, write_site_tables
from src.data.sequence_set import (
    CONFIG_FILE,
    EXCLUDED_FILE,
    LOG_FILE,
    REPORT_FILES,
    SKIPPED_PREFIXES,
    SOURCES_FILE,
    SUMMARY_FILE,
    rbp_file,
    rbp_files,
)
from src.data.validation import check_source_files
from src.data.windows import window_radius

log = logging.getLogger(__name__)

__all__ = [
    "PreparedSequences",
    "existing_outputs",
    "prepare_sequences",
    "resolved_config_yaml",
    "select_source_files",
]


@dataclass(frozen=True)
class PreparedSequences:
    """Result of :func:`prepare_sequences`.

    Attributes
    ----------
    rbp_dir : Path
        Folder with one subfolder per RBP (``paths.rbp_sequences_dir``).
    report_dir : Path
        The run's records (``paths.sequence_report_dir``).
    files : dict of str to Path
        RBP name to its ``<RBP>/<split>.parquet``, for every RBP of the run.
    summary : pandas.DataFrame
        Per-file summary (also in ``summary.csv``), in processing order.
    checks : dict of str to bool
        Validation of the written dataset (all passed, otherwise nothing was written).
    issues : pandas.DataFrame
        Missing or unexpected source files reported by discovery.
    seconds : float
        Wall-clock time of the run.
    """

    rbp_dir: Path
    report_dir: Path
    files: dict[str, Path]
    summary: pd.DataFrame
    checks: dict[str, bool]
    issues: pd.DataFrame
    seconds: float


def resolved_config_yaml(cfg: DictConfig) -> str:
    """The configuration as YAML with interpolations resolved.

    ``paths.output_dir`` points to the Hydra run folder and only resolves inside a Hydra
    run; outside one it is saved as null.

    Parameters
    ----------
    cfg : DictConfig
        Composed configuration.

    Returns
    -------
    str
        YAML text.
    """
    try:
        return OmegaConf.to_yaml(cfg, resolve=True)
    except InterpolationResolutionError:
        copy = OmegaConf.create(OmegaConf.to_container(cfg, resolve=False))
        OmegaConf.update(copy, "paths.output_dir", None, force_add=True)
        return OmegaConf.to_yaml(copy, resolve=True)


def select_source_files(cfg: DictConfig) -> tuple[pd.DataFrame, pd.DataFrame]:
    """The source files a run processes, in processing order.

    Discovery covers ``data.protocol`` x ``data.cell_lines`` under ``paths.clip_dir``; then
    ``preprocessing.files`` (selectors) and ``preprocessing.max_files`` (the first N in
    discovery order) apply. The result is grouped by RBP, the order in which the run writes
    the RBP files; each RBP keeps the discovery order of its files.

    Parameters
    ----------
    cfg : DictConfig
        Full configuration.

    Returns
    -------
    files : pandas.DataFrame
        Selected files (discovery table rows, with ``path``), index ``0..n-1``.
    issues : pandas.DataFrame
        Missing or unexpected files reported by discovery.

    Raises
    ------
    ValueError
        If ``preprocessing.max_files`` is not null or a positive whole number.
    """
    datasets = dataset_dirs(cfg.data.protocol, cfg.data.cell_lines)
    found = discover_split_files(cfg.paths.clip_dir, datasets, cfg.data.splits, cfg.data.replicates)
    files = select_files(found.files, cfg.data.split, cfg.preprocessing.files)
    limit = cfg.preprocessing.max_files
    if limit is not None:
        # pandas reads head(-1) as "all but the last", so -1 would quietly drop a file
        if isinstance(limit, bool) or not isinstance(limit, int) or limit < 1:
            raise ValueError(
                f"preprocessing.max_files must be a positive whole number or null (all "
                f"files), got {limit!r}"
            )
        files = files.head(limit)
    files = files.sort_values("rbp", kind="stable").reset_index(drop=True)
    return files, found.issues


def existing_outputs(rbp_dir: str | Path, report_dir: str | Path, split: str) -> list[Path]:
    """Outputs of an earlier run of the same length and split.

    Parameters
    ----------
    rbp_dir : str or Path
        Folder with one subfolder per RBP (``cfg.paths.rbp_sequences_dir``).
    report_dir : str or Path
        Records of the run (``cfg.paths.sequence_report_dir``).
    split : str
        Split of the run.

    Returns
    -------
    list of Path
        Every ``<RBP>/<split>.parquet`` under ``rbp_dir`` and every record in
        ``report_dir`` that exists.
    """
    report_dir = Path(report_dir)
    records = [report_dir / name for name in REPORT_FILES if (report_dir / name).exists()]
    return [*rbp_files(rbp_dir, split).values(), *records]


def _flag(cfg: DictConfig, key: str) -> bool:
    """A true/false setting of ``preprocessing``.

    On the command line Hydra reads only ``true`` and ``false`` (any case) as booleans:
    ``no``, ``off`` or ``'false'`` arrive as text, which Python counts as true. (In YAML
    files ``no``/``off``/``yes``/``on`` are booleans too.)

    Raises
    ------
    TypeError
        If the setting is not a boolean.
    """
    value = cfg.preprocessing[key]
    if not isinstance(value, bool):
        raise TypeError(f"preprocessing.{key} must be true or false, got {value!r}")
    return value


def _log_size(log_file: Path | None) -> int:
    """Current size of the log file in bytes (0 if there is none)."""
    return log_file.stat().st_size if log_file is not None and log_file.is_file() else 0


def _copy_log(log_file: Path | None, start: int, target: Path) -> None:
    """Copy the part of ``log_file`` written since it had ``start`` bytes to ``target``.

    Hydra appends to the log file of a reused run folder, so the earlier part belongs to
    other runs. Nothing is written if there is no log file.
    """
    if log_file is None or not log_file.is_file():
        return
    with log_file.open("rb") as handle:
        handle.seek(start if start <= _log_size(log_file) else 0)
        target.write_bytes(handle.read())


def _publish(
    staging: Path,
    written: Mapping[str, Path],
    stale: Sequence[Path],
    rbp_dir: Path,
    report_dir: Path,
    split: str,
) -> None:
    """Move a validated run into place; it replaces the whole split of its length.

    Every file is written before this starts, so publishing only deletes and renames: the
    old report goes first (``config.yaml`` first of all), then the new RBP files move in,
    ``stale`` (the ``<split>.parquet`` of RBPs outside this run) is deleted, and the new
    report moves in with ``config.yaml`` last. A report without ``config.yaml`` therefore
    marks a run that stopped while publishing. Other splits and lengths are not touched.
    """
    targets = {rbp: rbp_file(rbp_dir, rbp, split) for rbp in written}
    for folder in {report_dir, *(target.parent for target in targets.values())}:
        folder.mkdir(parents=True, exist_ok=True)
    for name in reversed(REPORT_FILES):
        (report_dir / name).unlink(missing_ok=True)
    for rbp, path in written.items():
        os.replace(path, targets[rbp])
    for path in stale:
        path.unlink(missing_ok=True)
    for name in REPORT_FILES:
        if name != LOG_FILE or (staging / name).exists():  # no log outside the command line
            os.replace(staging / name, report_dir / name)


def prepare_sequences(cfg: DictConfig, log_file: str | Path | None = None) -> PreparedSequences:
    """Build, validate and save the sequence dataset for ``cfg.data.length`` and ``cfg.data.split``.

    Parameters
    ----------
    cfg : DictConfig
        Full configuration (``paths``, ``data``, ``preprocessing``).
    log_file : str or Path, optional
        Log file the run's log lines go to (the command line passes Hydra's). The part
        written during this run becomes the report's ``prepare_sequences.log``.

    Returns
    -------
    PreparedSequences
        Where the outputs are, the per-file summary and the validation results.

    Raises
    ------
    ValueError
        If ``data.length`` or ``preprocessing.max_files`` is invalid, no file is selected,
        an RBP folder name starts with ``.`` or ``_``, a file fails a step check, or the
        written dataset fails validation (then nothing is moved into place).
    TypeError
        If ``preprocessing.overwrite`` or ``preprocessing.validate`` is not true or false.
    FileExistsError
        If outputs of this length and split exist (RBP files or report) and
        ``preprocessing.overwrite`` is false.
    """
    start = time.perf_counter()
    log_file = Path(log_file) if log_file is not None else None
    log_start = _log_size(log_file)
    length = cfg.data.length
    window = window_radius(length)
    split = cfg.data.split
    overwrite = _flag(cfg, "overwrite")
    validate = _flag(cfg, "validate")
    rbp_dir = Path(cfg.paths.rbp_sequences_dir)
    report_dir = Path(cfg.paths.sequence_report_dir)
    existing = existing_outputs(rbp_dir, report_dir, split)
    if existing and not overwrite:
        raise FileExistsError(
            f"{len(existing)} outputs of length {length}, split {split} exist, e.g. "
            f"{[str(path) for path in existing[:3]]}; set preprocessing.overwrite=true to "
            "replace them"
        )
    log.info("sequence length %d (window radius %d), split %s", length, window, split)
    log.info("output: %s/<RBP>/%s.parquet, report %s", rbp_dir, split, report_dir)

    files, issues = select_source_files(cfg)
    for issue in issues.itertuples(index=False):
        where = "/".join(str(v) for v in (issue.dataset, issue.rbp) if pd.notna(v))
        log.warning(
            "discovery: %s %s%s: %s",
            issue.kind,
            issue.item,
            f" in {where}" if where else "",
            issue.detail,
        )
    if files.empty:
        raise ValueError(f"No {split} files selected under {cfg.paths.clip_dir}")
    skipped = sorted({rbp for rbp in files["rbp"] if rbp.startswith(SKIPPED_PREFIXES)})
    if skipped:
        raise ValueError(
            f"RBP folders {skipped} start with '.' or '_': readers skip such folders "
            f"(rbp_files), so their sites could never be published. Rename them under "
            f"{cfg.paths.clip_dir} or select other files with preprocessing.files"
        )
    log.info(
        "%d %s files: %s",
        len(files),
        split,
        files.groupby("cell_line")["rbp"].nunique().to_dict()
        | {"files": len(files), "RBPs": files["rbp"].nunique()},
    )

    readiness = check_source_files(files["path"])
    for name, passed in readiness.items():
        log.info("source check %s: %s", "PASS" if passed else "FAIL", name)
    require_checks(readiness)

    # Each output is built next to its destination, so it moves in with a rename on the
    # same file system (rbp_sequences_dir and sequence_report_dir may be on different
    # ones). The names start with ".", so readers of the folders skip them (rbp_files,
    # pyarrow).
    staging = report_dir.parent / f".{report_dir.name}.staging-{os.getpid()}"
    staged = rbp_dir / f".{split}.staging-{os.getpid()}"
    try:
        for folder in (staging, staged):
            if folder.exists():
                shutil.rmtree(folder)
            folder.mkdir(parents=True)
        sources = file_fingerprints(files["path"])
        sources.to_csv(staging / SOURCES_FILE, index=False)
        log.info(
            "fingerprinted %d source files (%.1f GB)",
            len(sources),
            sources["size"].sum() / 1e9,
        )
        summary = write_site_tables(
            files["path"],
            window,
            staged,
            staging / EXCLUDED_FILE,
            drop_columns=cfg.preprocessing.drop_columns,
            splits=cfg.data.splits,
            validate=validate,
        )
        summary.to_csv(staging / SUMMARY_FILE, index=False)
        written = rbp_files(staged, split)
        checks = check_sequence_files(written, summary, length)
        unchanged = check_files_unchanged(sources, file_fingerprints(files["path"]))
        checks.update({f"source files: {name}": ok for name, ok in unchanged.items()})
        for name, passed in checks.items():
            log.info("validation %s: %s", "PASS" if passed else "FAIL", name)
        require_checks(checks)
        (staging / CONFIG_FILE).write_text(resolved_config_yaml(cfg))
        stale = [path for rbp, path in rbp_files(rbp_dir, split).items() if rbp not in written]
        for path in stale:
            log.info("deleting %s: from an earlier run, RBP not in this run", path)
        seconds = time.perf_counter() - start
        log.info(
            "publishing %d sites of %d RBPs from %d files to %s/<RBP>/%s.parquet after %.0f s "
            "(peak memory %.1f GB per file)",
            int(summary["final sites"].sum()),
            len(written),
            len(summary),
            rbp_dir,
            split,
            seconds,
            summary["peak_gb"].max(),
        )
        _copy_log(log_file, log_start, staging / LOG_FILE)
        _publish(staging, written, stale, rbp_dir, report_dir, split)
    finally:
        shutil.rmtree(staging, ignore_errors=True)
        shutil.rmtree(staged, ignore_errors=True)

    outputs = {rbp: rbp_file(rbp_dir, rbp, split) for rbp in written}
    return PreparedSequences(rbp_dir, report_dir, outputs, summary, checks, issues, seconds)
