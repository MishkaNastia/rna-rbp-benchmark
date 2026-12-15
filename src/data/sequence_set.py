"""Files of a prepared sequence set (one ``data.length`` and ``data.split``) and their loader.

A sequence set is what one run of :func:`src.data.prepare.prepare_sequences` writes:

- one file per RBP, ``<paths.rbp_sequences_dir>/<RBP>/<split>.parquet``
  (:func:`rbp_file`): the sites of that RBP in every selected cell line and replicate, one
  row group per source file. ``paths.rbp_sequences_dir`` is ``<sequences_dir>/L<length>``,
  so the other splits of an RBP sit next to it (``AUH/train.parquet``, ``AUH/test.parquet``)
  and ``pd.read_parquet(<rbp_sequences_dir>/AUH)`` reads all of them;
- the run's records in ``paths.sequence_report_dir``
  (``<sequences_dir>/reports/L<length>/<split>``): :data:`REPORT_FILES`.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq
from omegaconf import OmegaConf

from src.data.schema import FINAL_DTYPES, empty_site_table

SUMMARY_FILE = "summary.csv"  # one row per source file: counts, checks, time, memory
EXCLUDED_FILE = "excluded.parquet"  # sites without a window (gene shorter than the length)
SOURCES_FILE = "sources.csv"  # size, modification time and SHA-256 of every source file
LOG_FILE = "prepare_sequences.log"  # log lines of the run
CONFIG_FILE = "config.yaml"  # resolved configuration of the run; moved in last
#: Records of a run, in the order they are moved into place: ``config.yaml`` comes last, so a
#: report without it is a run that stopped while publishing.
REPORT_FILES = (SUMMARY_FILE, EXCLUDED_FILE, SOURCES_FILE, LOG_FILE, CONFIG_FILE)
#: Records a reader needs; the log is for people.
REQUIRED_REPORT_FILES = (SUMMARY_FILE, EXCLUDED_FILE, SOURCES_FILE, CONFIG_FILE)
#: Folders under ``paths.rbp_sequences_dir`` with these prefixes are not RBPs (e.g. the
#: staging folder of a running job, or a user's ``_old`` copy); readers skip them.
SKIPPED_PREFIXES = (".", "_")
#: Text columns of ``summary.csv`` and ``sources.csv``: read as written, so an RBP named
#: ``NA`` or ``None`` stays a name instead of becoming a missing value.
_TEXT_COLUMNS = {"path": "str", "cell_line": "str", "rbp": "str", "split": "str", "sha256": "str"}


def rbp_file(rbp_dir: str | Path, rbp: str, split: str) -> Path:
    """Path of the sites of one RBP and split, ``<rbp_dir>/<rbp>/<split>.parquet``.

    Parameters
    ----------
    rbp_dir : str or Path
        Folder with one subfolder per RBP (``cfg.paths.rbp_sequences_dir``).
    rbp : str
        RBP name, e.g. ``"AUH"``.
    split : str
        Split, e.g. ``"test"``.

    Returns
    -------
    Path
    """
    return Path(rbp_dir) / rbp / f"{split}.parquet"


def rbp_files(rbp_dir: str | Path, split: str) -> dict[str, Path]:
    """The ``<RBP>/<split>.parquet`` files that exist under ``rbp_dir``.

    Folders whose name starts with ``.`` or ``_`` (:data:`SKIPPED_PREFIXES`) are skipped.

    Parameters
    ----------
    rbp_dir : str or Path
        Folder with one subfolder per RBP (``cfg.paths.rbp_sequences_dir``).
    split : str
        Split, e.g. ``"test"``.

    Returns
    -------
    dict of str to Path
        RBP name to file, sorted by RBP name; empty if ``rbp_dir`` does not exist.
    """
    rbp_dir = Path(rbp_dir)
    if not rbp_dir.is_dir():
        return {}
    return {
        path.parent.name: path
        for path in sorted(rbp_dir.glob(f"*/{split}.parquet"))
        if path.is_file() and not path.parent.name.startswith(SKIPPED_PREFIXES)
    }


def read_report_csv(path: str | Path) -> pd.DataFrame:
    """Read ``summary.csv`` or ``sources.csv`` of a report.

    Text is kept as written: pandas' defaults would read an RBP named ``NA``, ``None`` or
    ``nan`` as a missing value. Only an empty field is missing, e.g. ``peak_gb`` when the
    peak memory could not be measured (read as NaN, so the column stays numeric).

    Parameters
    ----------
    path : str or Path
        The CSV file.

    Returns
    -------
    pandas.DataFrame
    """
    return pd.read_csv(path, dtype=_TEXT_COLUMNS, keep_default_na=False, na_values=[""])


def _set_split(summary: pd.DataFrame) -> str:
    """The one split of a set, from its ``summary.csv``.

    Parameters
    ----------
    summary : pandas.DataFrame
        ``summary.csv`` of the set.

    Returns
    -------
    str

    Raises
    ------
    ValueError
        If the summary does not name exactly one split.
    """
    splits = sorted(set(summary["split"].astype(str)))
    if len(splits) != 1:
        raise ValueError(f"A sequence set has one split, its summary.csv has {splits}")
    return splits[0]


def _stamp(path: Path) -> tuple[int, int] | None:
    """Inode and modification time of ``path``, or None if it does not exist."""
    try:
        stat = path.stat()
    except FileNotFoundError:
        return None
    return stat.st_ino, stat.st_mtime_ns


def _column_values(parquet: pq.ParquetFile, column: str) -> set[object]:
    """Smallest and largest value of ``column`` in each non-empty row group.

    They come from the footer statistics; a file without them is read for that column.
    The result is one value exactly when the whole column holds that value.
    """
    metadata = parquet.metadata
    index = parquet.schema_arrow.get_field_index(column)
    values: set[object] = set()
    for i in range(metadata.num_row_groups):
        group = metadata.row_group(i)
        if group.num_rows == 0:
            continue
        stats = group.column(index).statistics
        if stats is None or not stats.has_min_max:
            return set(parquet.read(columns=[column]).column(0).unique().to_pylist())
        values.update((stats.min, stats.max))
    return values


def _check_rbp_files(
    files: Mapping[str, Path], summary: pd.DataFrame, split: str, length: int
) -> list[str]:
    """Compare the footers of RBP files with the report (no site data is read).

    Parameters
    ----------
    files : mapping of str to Path
        RBP name to its file.
    summary : pandas.DataFrame
        ``summary.csv`` of the set.
    split : str
        Split of the set.
    length : int
        Sequence length of the set (``config.yaml``).

    Returns
    -------
    list of str
        One line per file that does not match: its rows differ from the summary's final
        sites of that RBP, or a row has another RBP, split or length. Empty if all match.
    """
    problems = []
    final_sites = summary.groupby("rbp")["final sites"].sum()
    for rbp, path in files.items():
        parquet = pq.ParquetFile(path)
        missing = [c for c in ("RBP", "split", "length") if c not in parquet.schema_arrow.names]
        if missing:
            problems.append(f"{rbp}: no column {missing}")
            continue
        rows, expected = parquet.metadata.num_rows, int(final_sites.get(rbp, 0))
        if rows != expected:
            problems.append(f"{rbp}: {rows} rows, the summary has {expected} final sites")
        for column, value in (("RBP", rbp), ("split", split), ("length", length)):
            found = _column_values(parquet, column)
            if found - {value}:
                problems.append(f"{rbp}: {column} {sorted(found, key=str)}, expected {value!r}")
    return problems


@dataclass(frozen=True)
class SequenceSet:
    """A prepared sequence set loaded with :func:`load_sequence_set`.

    With ``rbps``, every attribute but ``report_dir`` and ``split`` covers only those RBPs.

    Attributes
    ----------
    report_dir : Path
        The run's records (``cfg.paths.sequence_report_dir``).
    split : str
        Split of the set.
    files : dict of str to Path
        RBP name to its ``<RBP>/<split>.parquet``, sorted by RBP name.
    sites : pandas.DataFrame or None
        Site tables (only the requested columns), RBP after RBP sorted by name, index
        ``0..n-1``, or None if not loaded.
    summary : pandas.DataFrame
        ``summary.csv``: one row per source file.
    excluded : pandas.DataFrame
        ``excluded.parquet``: sites without a window.
    sources : pandas.DataFrame
        ``sources.csv``: fingerprint of every source file.
    """

    report_dir: Path
    split: str
    files: dict[str, Path]
    sites: pd.DataFrame | None
    summary: pd.DataFrame
    excluded: pd.DataFrame
    sources: pd.DataFrame


def load_sequence_set(
    rbp_dir: str | Path,
    report_dir: str | Path,
    columns: Sequence[str] | None = (),
    load_sites: bool = True,
    rbps: Iterable[str] | None = None,
) -> SequenceSet:
    """Load a sequence set written by :func:`src.data.prepare.prepare_sequences`.

    The RBPs and the split come from the set's report (``summary.csv``, ``config.yaml``);
    other files under ``rbp_dir`` are ignored. Before any site is read, the footer of each
    RBP file is compared with the report (its rows with the summary's final sites, and the
    RBP, split and length of its rows), so files of another run (another length, or an
    overwrite with other paths) are refused. :func:`src.data.validation.check_sequence_set`
    validates the contents in full. If ``config.yaml`` or a loaded RBP file is replaced while
    the set loads (a run published a new set of the same length and split), the load fails
    with RuntimeError instead of mixing the two.

    Parameters
    ----------
    rbp_dir : str or Path
        Folder with one subfolder per RBP (``cfg.paths.rbp_sequences_dir``).
    report_dir : str or Path
        The run's records (``cfg.paths.sequence_report_dir``).
    columns : sequence of str or None, default ()
        Columns of the site tables to load, each once; ``()`` or None loads all. The largest
        columns are ``seq`` (L characters per site), ``seq_id`` (about 70) and ``site_id``
        (64): from L = 101 on ``seq`` is the largest, at L = 21 and 51 the two ids are
        (together about 40 % of the memory).
    load_sites : bool, default True
        Load the site tables at all.
    rbps : iterable of str, optional
        Only these RBPs (default: every RBP of the set). Sites, files, summary, excluded
        sites and sources then cover only them; a name given twice counts once.

    Returns
    -------
    SequenceSet

    Raises
    ------
    FileNotFoundError
        If a record or an RBP file of the set is missing.
    TypeError
        If ``columns`` or ``rbps`` is a single string instead of a list of names.
    ValueError
        If ``rbps`` names an RBP that is not in the set, ``columns`` a column that is not in
        the site tables, the summary and ``config.yaml`` disagree on the split, or an RBP
        file does not match the report.
    RuntimeError
        If ``config.yaml`` or a loaded RBP file was replaced while the set was loading (load
        it again). An error raised by that change while loading becomes this RuntimeError.
    """
    report_dir = Path(report_dir)
    for name, value in (("columns", columns), ("rbps", rbps)):
        if isinstance(value, str):
            raise TypeError(f"{name} must be a list of names, not the string {value!r}")
    selected = list(dict.fromkeys(columns)) if columns is not None else []
    unknown = [column for column in selected if column not in FINAL_DTYPES]
    if unknown:
        raise ValueError(f"Columns {unknown} are not in the site tables {list(FINAL_DTYPES)}")
    marker = report_dir / CONFIG_FILE
    # config.yaml, then each RBP file, as found before reading: a publish removes config.yaml
    # first and moves every file in under a new inode, so any change shows here
    stamps = {marker: _stamp(marker)}

    def replaced() -> bool:
        return any(_stamp(path) != stamp for path, stamp in stamps.items())

    def replaced_error() -> RuntimeError:
        return RuntimeError(
            f"The sequence set {report_dir} was replaced while it was loading (a run "
            "published a new set of this length and split); load it again"
        )

    try:
        missing = [name for name in REQUIRED_REPORT_FILES if not (report_dir / name).exists()]
        if stamps[marker] is None or missing:
            raise FileNotFoundError(
                f"{report_dir} is not a complete sequence set report, missing {missing}"
            )
        config = OmegaConf.load(marker)
        summary = read_report_csv(report_dir / SUMMARY_FILE)
        split = _set_split(summary)
        if split != str(config.data.split):
            raise ValueError(
                f"{report_dir}: summary.csv has split {split}, config.yaml has {config.data.split}"
            )
        files = {rbp: rbp_file(rbp_dir, rbp, split) for rbp in sorted(set(summary["rbp"]))}
        if rbps is not None:
            requested = set(rbps)
            unknown_rbps = sorted(requested - set(files))
            if unknown_rbps:
                raise ValueError(f"RBPs {unknown_rbps} are not in the sequence set {report_dir}")
            files = {rbp: path for rbp, path in files.items() if rbp in requested}
        stamps.update((path, _stamp(path)) for path in files.values())
        absent = [str(path) for path in files.values() if stamps[path] is None]
        if absent:
            raise FileNotFoundError(f"Sequence set {report_dir} misses its RBP files {absent}")
        problems = _check_rbp_files(files, summary, split, int(config.data.length))
        if problems:
            raise ValueError(
                f"The RBP files under {rbp_dir} do not match the report {report_dir}, so "
                f"they come from another run: {problems}"
            )

        sites = None
        if load_sites:
            tables = [pd.read_parquet(path, columns=selected or None) for path in files.values()]
            if tables:
                sites = pd.concat(tables, ignore_index=True)
                del tables  # the per-file copies double peak memory while the reads below run
            else:
                empty = empty_site_table()
                sites = empty[selected] if selected else empty
        excluded = pd.read_parquet(report_dir / EXCLUDED_FILE)
        sources = read_report_csv(report_dir / SOURCES_FILE)
    except (OSError, ValueError) as err:
        if replaced():
            raise replaced_error() from err
        raise
    if replaced():
        raise replaced_error()
    if rbps is not None:
        summary = summary[summary["rbp"].isin(list(files))].reset_index(drop=True)
        if "RBP" in excluded:
            excluded = excluded[excluded["RBP"].isin(list(files))].reset_index(drop=True)
        sources = sources[sources["path"].isin(summary["path"])].reset_index(drop=True)
    return SequenceSet(
        report_dir=report_dir,
        split=split,
        files=files,
        sites=sites,
        summary=summary,
        excluded=excluded,
        sources=sources,
    )
