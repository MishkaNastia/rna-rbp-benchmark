"""Validation of source files, of a complete sequence set, and across sequence lengths.

- :func:`check_source_files`: every source file exists and is an rbpkit split file
  (Parquet footers only, fast), run before processing starts.
- :func:`check_sequence_set`: a written set (RBP files and report) covers every expected
  file and is internally consistent (schema, lengths, labels, identifiers, metadata,
  summary and exclusion counts, no stray RBP file, unchanged source files).
- :func:`check_across_lengths`: sets of the same files at different lengths agree
  (site_id, seq_id, labels, metadata, nested windows, retention).

Each returns ``{check name: passed}``; see :func:`src.data.checks.require_checks`.
"""

from __future__ import annotations

import itertools
from collections.abc import Iterable, Mapping, Sequence
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq
from omegaconf import OmegaConf

from src.data.checks import check_files_unchanged, check_sequence_files
from src.data.clip import RBPKIT_COLUMNS
from src.data.discover import parse_split_path
from src.data.identifiers import SITE_ID_FIELDS
from src.data.pipeline import file_fingerprints
from src.data.sequence_set import (
    CONFIG_FILE,
    EXCLUDED_FILE,
    SOURCES_FILE,
    SUMMARY_FILE,
    rbp_file,
    rbp_files,
    read_report_csv,
)

_FILE_KEYS = ["cell_line", "RBP", "replicate", "split"]


def check_source_files(paths: Iterable[str | Path]) -> dict[str, bool]:
    """Every source file exists, opens as Parquet and has exactly the rbpkit columns (any order) and rows.

    Only the Parquet footers are read.

    Parameters
    ----------
    paths : iterable of str or Path
        Source split files.

    Returns
    -------
    dict of str to bool
    """
    paths = [Path(p) for p in paths]
    exists = [p.is_file() for p in paths]
    readable, columns_ok, non_empty = [], [], []
    for path, present in zip(paths, exists, strict=True):
        if not present:
            readable.append(False)
            continue
        try:
            parquet = pq.ParquetFile(path)
        except Exception:  # noqa: BLE001 - any unreadable file fails the check
            readable.append(False)
            continue
        readable.append(True)
        columns_ok.append(set(parquet.schema_arrow.names) == set(RBPKIT_COLUMNS))
        non_empty.append(parquet.metadata.num_rows > 0)
    return {
        "at least one source file": bool(paths),
        "every source file exists": all(exists),
        "every source file opens as Parquet": all(readable),
        "every source file has the rbpkit columns": all(columns_ok)
        and len(columns_ok) == len(paths),
        "every source file has rows": all(non_empty) and len(non_empty) == len(paths),
    }


def check_sequence_set(
    rbp_dir: str | Path,
    report_dir: str | Path,
    expected_paths: Iterable[str | Path],
    length: int,
    check_sources: bool = True,
    batch_size: int = 250_000,
) -> dict[str, bool]:
    """Validate a written sequence set against the files it should cover.

    Parameters
    ----------
    rbp_dir : str or Path
        Folder with one subfolder per RBP (``cfg.paths.rbp_sequences_dir``).
    report_dir : str or Path
        The set's records (``cfg.paths.sequence_report_dir``); its ``config.yaml`` gives
        the split, its ``summary.csv`` the RBPs.
    expected_paths : iterable of str or Path
        Every source file the set should contain (e.g. all discovered training files).
    length : int
        Sequence length L of the set.
    check_sources : bool, default True
        Recompute the SHA-256 of every source file and compare with ``sources.csv``
        (reads all source files once).
    batch_size : int, default 250000
        Rows read at a time from the RBP files.

    Returns
    -------
    dict of str to bool
        Coverage, no stray RBP file of the split, the dataset checks of
        :func:`src.data.checks.check_sequence_files` on the set's RBP files (prefixed
        ``dataset:``), step checks run in every file, summary and exclusion counts, label
        balance, metadata of every file, source files, and the saved configuration.
    """
    report_dir = Path(report_dir)
    config = OmegaConf.load(report_dir / CONFIG_FILE)
    split = str(config.data.split)
    summary = read_report_csv(report_dir / SUMMARY_FILE)
    excluded = pd.read_parquet(report_dir / EXCLUDED_FILE)
    sources = read_report_csv(report_dir / SOURCES_FILE)
    expected = sorted(str(p) for p in expected_paths)
    paths = summary["path"].astype(str)
    rbps = sorted(set(summary["rbp"]))
    files = {rbp: rbp_file(rbp_dir, rbp, split) for rbp in rbps}
    present = {rbp: path for rbp, path in files.items() if path.exists()}

    infos = [parse_split_path(path) for path in paths]
    metadata_ok = all(
        (info.cell_line, info.rbp, info.replicate, info.split) == (c, r, int(rep), s)
        for info, c, r, rep, s in zip(
            infos,
            summary["cell_line"],
            summary["rbp"],
            summary["replicate"],
            summary["split"],
            strict=True,
        )
    )
    excluded_per_file = excluded.groupby(_FILE_KEYS).size() if len(excluded) else pd.Series()
    expected_excluded = {
        (c, r, int(rep), s): int(n)
        for c, r, rep, s, n in summary[
            ["cell_line", "rbp", "replicate", "split", "sites without window (removed)"]
        ].itertuples(index=False)
    }
    found_excluded = {
        (c, r, int(rep), s): int(n) for (c, r, rep, s), n in excluded_per_file.items()
    }

    checks = {
        "every expected source file processed": sorted(paths) == expected,
        "no source file processed twice": bool(paths.is_unique),
        "summary metadata = metadata of the source path": metadata_ok,
        "summary: every file of the split in config.yaml": bool(
            (summary["split"].astype(str) == split).all()
        ),
        "no RBP file of this split outside the set": sorted(rbp_files(rbp_dir, split)) == rbps,
    }
    checks.update(
        {
            f"dataset: {name}": passed
            for name, passed in check_sequence_files(present, summary, length, batch_size).items()
        }
    )
    checks.update(
        {
            # "dataset: per-file step checks: none failed" also passes when a file ran no
            # step checks (preprocessing.validate=false); a validated set needs both.
            "summary: per-file step checks ran in every file": bool((summary["checks"] > 0).all()),
            "summary: input rows = rows removed + rows kept (every file)": bool(
                (
                    summary["input rows"]
                    == summary["rows without sites (removed)"] + summary["rows with sites"]
                ).all()
            ),
            "summary: sites = final sites + sites without window (every file)": bool(
                (
                    summary["sites"]
                    == summary["final sites"] + summary["sites without window (removed)"]
                ).all()
            ),
            "summary: positives + negatives = final sites (every file)": bool(
                (summary["positives"] + summary["negatives"] == summary["final sites"]).all()
            ),
            "positives = negatives in every file": bool(
                (summary["positives"] == summary["negatives"]).all()
            ),
            "excluded.parquet rows = sites without window": len(excluded)
            == int(summary["sites without window (removed)"].sum()),
            "excluded sites per file = summary": found_excluded
            == {key: n for key, n in expected_excluded.items() if n > 0},
            "excluded sites have no window": bool(
                excluded.empty
                or (excluded["seq"].isna().all() and excluded["clip_index"].isna().all())
            ),
            "sources.csv lists every processed file": sorted(sources["path"].astype(str))
            == sorted(paths),
        }
    )
    if check_sources:
        current = file_fingerprints(sources["path"])
        checks.update(
            {
                f"source files: {name}": passed
                for name, passed in check_files_unchanged(sources, current).items()
            }
        )
    checks["config.yaml: data.length = length"] = config.data.length == length
    return checks


def check_across_lengths(
    sites_by_length: Mapping[int, pd.DataFrame],
    excluded_by_length: Mapping[int, pd.DataFrame] | None = None,
    fields: Sequence[str] = SITE_ID_FIELDS,
) -> dict[str, bool]:
    """Sequence sets of the same source files at different lengths agree with each other.

    Lengths are compared in increasing order, each with the next one.

    Parameters
    ----------
    sites_by_length : mapping of int to pandas.DataFrame
        Site tables (e.g. :func:`src.data.sequence_set.load_sequence_set` ``.sites``) by
        sequence length, at least two.
    excluded_by_length : mapping of int to pandas.DataFrame, optional
        ``excluded.parquet`` by length, to check that every lost site is accounted for. It
        must cover the same RBPs as the site tables, as ``load_sequence_set`` returns them
        (also with ``rbps``).
    fields : sequence of str, default SITE_ID_FIELDS
        Identity fields of an observation.

    Returns
    -------
    dict of str to bool
        ``seq_id`` unique over all lengths; for each pair of lengths: every site of the
        longer set is in the shorter one, the same ``site_id`` means the same
        observation, label and metadata, the shorter window lies inside the longer one
        around the same site, and the sites lost are exactly the newly excluded ones.

    Raises
    ------
    ValueError
        If fewer than two lengths are given.
    """
    lengths = sorted(sites_by_length)
    if len(lengths) < 2:
        raise ValueError("Need site tables of at least two lengths")
    all_seq_ids = pd.concat([sites_by_length[n]["seq_id"] for n in lengths], ignore_index=True)
    checks = {"seq_id unique across all lengths": bool(all_seq_ids.is_unique)}
    meta = [
        c for c in ["region_col", "is_crosslinked", "label"] if c in sites_by_length[lengths[0]]
    ]
    for short, long in itertools.pairwise(lengths):
        a, b = sites_by_length[short], sites_by_length[long]
        pair = f"L{short} vs L{long}"
        merged = a.merge(b, on="site_id", how="outer", suffixes=("_s", "_l"), indicator=True)
        both = merged[merged["_merge"] == "both"]
        # the outer merge makes columns float; matched rows have no missing values
        offset = (both["clip_index_l"] - both["clip_index_s"]).astype("int64")
        nested = all(
            0 <= o and seq_l[o : o + short] == seq_s
            for o, seq_s, seq_l in zip(offset, both["seq_s"], both["seq_l"], strict=True)
        )
        checks.update(
            {
                f"{pair}: every site of L{long} is in L{short}": bool(
                    (merged["_merge"] != "right_only").all()
                ),
                f"{pair}: same site_id -> same observation": all(
                    (both[f"{f}_s"] == both[f"{f}_l"]).all() for f in fields
                ),
                f"{pair}: same site_id -> same label and metadata": all(
                    (both[f"{c}_s"] == both[f"{c}_l"]).all() for c in meta
                ),
                f"{pair}: shorter window inside the longer one": nested,
            }
        )
        if excluded_by_length is not None:
            lost = len(a) - len(b)
            newly_excluded = len(excluded_by_length[long]) - len(excluded_by_length[short])
            checks[f"{pair}: sites lost = sites newly excluded"] = lost == newly_excluded
    return checks
