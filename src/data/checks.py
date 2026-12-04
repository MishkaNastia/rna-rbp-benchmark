"""Validation of each sequence-preparation step, for notebooks and scripts.

Each ``check_*`` function recomputes what a step should produce (with plain loops where
possible, not with the step's own code) and returns ``{check name: passed}``.
:func:`require_checks` raises if any check failed.
"""

from __future__ import annotations

import hashlib
import json
from collections import Counter
from collections.abc import Mapping, Sequence
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

from src.data.clip import RBPKIT_COLUMNS
from src.data.discover import SplitFileInfo
from src.data.identifiers import ID_COLUMNS, SITE_ID_FIELDS, SITE_ID_SCHEME
from src.data.metadata import METADATA_DTYPES
from src.data.schema import arrow_schema, schema_matches
from src.data.sites import SITE_LIST_COLS
from src.data.windows import WINDOW_LIST_COLS, WindowSites


def require_checks(checks: Mapping[str, bool]) -> None:
    """Raise if any check failed.

    Parameters
    ----------
    checks : mapping of str to bool
        Result of a ``check_*`` function.

    Raises
    ------
    ValueError
        Listing the failed checks.
    """
    failed = [name for name, passed in checks.items() if not passed]
    if failed:
        raise ValueError(f"{len(failed)} check(s) failed: {failed}")


def _n_items(value: object) -> int:
    return len(value) if pd.api.types.is_list_like(value) else 0


def _row_kind(flags: object) -> str:
    flags = list(flags) if pd.api.types.is_list_like(flags) else []
    if not flags:
        return "empty"
    if all(flags):
        return "positive"
    return "negative" if not any(flags) else "mixed"


def check_input_rows(rows: pd.DataFrame) -> dict[str, bool]:
    """Step 1: a loaded split file has the rbpkit layout (docs/DATA.md).

    Parameters
    ----------
    rows : pandas.DataFrame
        A split file as loaded by :func:`src.data.clip.load_split`.

    Returns
    -------
    dict of str to bool
        Columns present, no missing ``gene_id``, non-empty sequences, two rows per gene
        with the same sequence, each row all-positive, all-negative or empty, and every
        position inside its sequence.
    """
    columns_ok = all(col in rows.columns for col in RBPKIT_COLUMNS)
    checks = {"rbpkit columns present": columns_ok}
    if not columns_ok:
        return checks
    kinds = rows["is_crosslinked"].map(_row_kind)
    positions_inside = all(
        bool(((np.asarray(pos) >= 0) & (np.asarray(pos) < len(seq))).all())
        for seq, pos in zip(rows["seq_col"], rows["pos_col"], strict=True)
    )
    checks.update(
        {
            "gene_id never missing": bool(rows["gene_id"].notna().all()),
            "seq_col non-empty in every row": all(
                isinstance(seq, str) and len(seq) > 0 for seq in rows["seq_col"]
            ),
            "two rows per gene": bool(rows.groupby("gene_id").size().eq(2).all()),
            "same seq_col in both rows of a gene": bool(
                rows.groupby("gene_id")["seq_col"].nunique().eq(1).all()
            ),
            "each row all positive, all negative or empty": bool(kinds.ne("mixed").all()),
            "pos_col inside seq_col": positions_inside,
        }
    )
    return checks


def check_clean_rows(
    raw: pd.DataFrame,
    clean: pd.DataFrame,
    drop_columns: Sequence[str],
    list_cols: Sequence[str] = SITE_LIST_COLS,
) -> dict[str, bool]:
    """Step 2: ``clean`` is ``raw`` without empty rows and ``drop_columns``, otherwise equal.

    Parameters
    ----------
    raw : pandas.DataFrame
        Rows as loaded.
    clean : pandas.DataFrame
        Result of :func:`src.data.sites.clean_gene_rows`.
    drop_columns : sequence of str
        Columns that should be gone.
    list_cols : sequence of str, default SITE_LIST_COLS
        Site list columns.

    Returns
    -------
    dict of str to bool
    """
    has_sites = raw["pos_col"].map(_n_items) > 0
    keep = [col for col in raw.columns if col not in drop_columns]
    expected = raw.loc[has_sites, keep].reset_index(drop=True)
    try:
        pd.testing.assert_frame_equal(clean, expected)
        unchanged = True
    except AssertionError:
        unchanged = False
    lengths = clean[list(list_cols)].map(_n_items)
    return {
        "site lists aligned in every row": bool(lengths.nunique(axis=1).le(1).all()),
        "no row with empty pos_col": bool(lengths["pos_col"].gt(0).all()),
        "removed rows = rows with empty pos_col": len(raw) - len(clean) == int((~has_sites).sum()),
        "drop_columns removed": not any(col in clean.columns for col in drop_columns),
        "other columns, values and dtypes unchanged": unchanged,
        "index 0..n-1": clean.index.equals(pd.RangeIndex(len(clean))),
    }


def check_windows(rows: pd.DataFrame, radius: int) -> dict[str, bool]:
    """Step 3: windows from :func:`src.data.windows.add_windows` match ``seq_col``.

    Parameters
    ----------
    rows : pandas.DataFrame
        Gene-level rows with ``seq_col``, ``pos_col``, ``seq``, ``clip_index``,
        ``window`` and ``length``.
    radius : int
        Requested window radius W.

    Returns
    -------
    dict of str to bool
    """
    length = 2 * radius + 1
    aligned = all(
        len(windows) == len(clips) == len(positions)
        for positions, windows, clips in zip(
            rows["pos_col"], rows["seq"], rows["clip_index"], strict=True
        )
    )
    counts = dict.fromkeys(["sites", "length", "clip", "base", "slice", "none_ok"], 0)
    cols = ["seq_col", "pos_col", "seq", "clip_index"]
    for seq, positions, windows, clips in rows[cols].itertuples(index=False):
        for pos, window, clip in zip(positions, windows, clips, strict=True):
            counts["sites"] += 1
            if window is None:
                counts["none_ok"] += clip is None and len(seq) < length
                continue
            counts["none_ok"] += 1
            counts["length"] += len(window) == length
            counts["clip"] += 0 <= clip < length
            counts["base"] += 0 <= clip < len(window) and window[clip] == seq[pos]
            counts["slice"] += window == seq[pos - clip : pos - clip + length]
    n_windows = sum(window is not None for windows in rows["seq"] for window in windows)
    return {
        "seq and clip_index aligned with pos_col": aligned,
        "window = W and length = 2W + 1 in every row": bool(
            (rows["window"] == radius).all() and (rows["length"] == length).all()
        ),
        "every window has the requested length": counts["length"] == n_windows,
        "clip_index in [0, length)": counts["clip"] == n_windows,
        "window[clip_index] = seq_col[pos_col]": counts["base"] == n_windows,
        "window = seq_col[pos - clip_index : + length]": counts["slice"] == n_windows,
        "None only where the gene is shorter than length": counts["none_ok"] == counts["sites"],
    }


_WINDOW_SITE_DTYPES = {
    "pos_col": "int64",
    "start_col": "int64",
    "end_col": "int64",
    "clip_index": "int64",
    "window": "int64",
    "length": "int64",
    "is_crosslinked": "bool",
    "seq": "str",
}


def check_window_sites(rows: pd.DataFrame, result: WindowSites) -> dict[str, bool]:
    """Step 4: the exploded sites equal the list entries of ``rows``, one by one.

    The expected site records are built from ``rows`` with plain loops, not with
    ``DataFrame.explode``.

    Parameters
    ----------
    rows : pandas.DataFrame
        Gene-level rows from :func:`src.data.windows.add_windows` (with ``seq_col``).
    result : WindowSites
        Output of :func:`src.data.windows.explode_windows` for ``rows``.

    Returns
    -------
    dict of str to bool
    """
    sites, invalid = result.sites, result.invalid
    meta_cols = [col for col in rows.columns if col not in WINDOW_LIST_COLS and col != "seq_col"]
    records = []
    for _, row in rows.iterrows():
        for k in range(_n_items(row["pos_col"])):
            records.append(
                {**{c: row[c] for c in meta_cols}, **{c: row[c][k] for c in WINDOW_LIST_COLS}}
            )
    expected = pd.DataFrame(records, columns=[*meta_cols, *WINDOW_LIST_COLS])
    has_window = expected["seq"].notna().to_numpy()
    valid, missing = expected[has_window], expected[~has_window]
    seq_of_gene = dict(zip(rows["gene_id"], rows["seq_col"], strict=True))

    def same_as_expected(cols: Sequence[str]) -> bool:
        return all(sites[col].tolist() == valid[col].tolist() for col in cols)

    columns_ok = list(sites.columns) == [col for col in rows.columns if col != "seq_col"]
    return {
        "sites + invalid = sum of pos_col lengths": len(sites) + len(invalid) == len(expected),
        "invalid = sites without a window": len(invalid) == len(missing),
        "invalid only where the gene is shorter than length": all(
            len(seq_of_gene[gene]) < n for gene, n in zip(invalid["gene_id"], invalid["length"])
        ),
        "seq_col dropped, other columns kept in order": columns_ok,
        "index 0..n-1": sites.index.equals(pd.RangeIndex(len(sites))),
        "every site equals its list entries": columns_ok and same_as_expected(WINDOW_LIST_COLS),
        "metadata repeated on every site": columns_ok and same_as_expected(meta_cols),
        "labels preserved": sites["is_crosslinked"].tolist() == valid["is_crosslinked"].tolist(),
        "dtypes restored": all(
            str(sites[col].dtype) == dtype
            for col, dtype in _WINDOW_SITE_DTYPES.items()
            if col in sites
        ),
        "seq length = length": bool((sites["seq"].str.len() == sites["length"]).all()),
        "clip_index in [0, length)": bool(
            ((sites["clip_index"] >= 0) & (sites["clip_index"] < sites["length"])).all()
        ),
        "seq[clip_index] = seq_col[pos_col]": all(
            seq[clip] == seq_of_gene[gene][pos]
            for gene, pos, seq, clip in sites[["gene_id", "pos_col", "seq", "clip_index"]].values
        ),
    }


def check_labels(
    sites: pd.DataFrame, source: str = "is_crosslinked", target: str = "label"
) -> dict[str, bool]:
    """Step 5: ``target`` is 1 where ``source`` is True and 0 where it is False.

    Parameters
    ----------
    sites : pandas.DataFrame
        Output of :func:`src.data.labels.add_binary_label`.
    source, target : str
        Boolean column and label column.

    Returns
    -------
    dict of str to bool
    """
    labels, flags = sites[target], sites[source]
    return {
        "label is int64": str(labels.dtype) == "int64",
        "label only 0 or 1": bool(labels.isin([0, 1]).all()),
        "label = 1 exactly where is_crosslinked": [int(v) for v in labels]
        == [1 if f else 0 for f in flags],
        f"{source} kept": source in sites.columns,
    }


def check_experiment_metadata(
    before: pd.DataFrame, after: pd.DataFrame, info: SplitFileInfo, rbp_col: str = "RBP"
) -> dict[str, bool]:
    """Step 6: metadata columns added with the path's values, nothing else changed.

    Parameters
    ----------
    before : pandas.DataFrame
        Site table before :func:`src.data.metadata.add_experiment_metadata`.
    after : pandas.DataFrame
        Its result.
    info : SplitFileInfo
        Metadata parsed from the source path.
    rbp_col : str, default "RBP"
        RBP column.

    Returns
    -------
    dict of str to bool
    """
    new_cols = list(METADATA_DTYPES)
    columns_ok = list(after.columns) == [*before.columns, *new_cols]
    try:
        pd.testing.assert_frame_equal(after[list(before.columns)], before)
        unchanged = True
    except (AssertionError, KeyError):
        unchanged = False
    expected = {"cell_line": info.cell_line, "replicate": info.replicate, "split": info.split}
    checks = {
        "row count unchanged": len(after) == len(before),
        "existing columns, values and dtypes unchanged": unchanged,
        "cell_line, replicate, split appended": columns_ok,
        f"{rbp_col} = protein folder of the path": bool((after[rbp_col] == info.rbp).all()),
    }
    if not columns_ok:
        return checks
    checks["no missing values in new columns"] = not after[new_cols].isna().any().any()
    checks["new column dtypes (str, int64, str)"] = all(
        str(after[col].dtype) == dtype for col, dtype in METADATA_DTYPES.items()
    )
    for col, value in expected.items():
        checks[f"{col} = {value!r} on every row"] = bool((after[col] == value).all())
    return checks


_INT_ID_FIELDS = frozenset({"pos_col", "start_col", "end_col", "replicate"})


def _reference_site_ids(frame: pd.DataFrame, fields: Sequence[str]) -> list[str]:
    """site_id recomputed from the documented definition, without src.data.identifiers."""
    ids = []
    for row in frame[list(fields)].itertuples(index=False, name=None):
        values = [
            int(v) if f in _INT_ID_FIELDS else str(v) for f, v in zip(fields, row, strict=True)
        ]
        text = json.dumps([SITE_ID_SCHEME, *values], separators=(",", ":"), ensure_ascii=True)
        ids.append(hashlib.sha256(text.encode("ascii")).hexdigest())
    return ids


def check_identifiers(
    before: pd.DataFrame, after: pd.DataFrame, fields: Sequence[str] = SITE_ID_FIELDS
) -> dict[str, bool]:
    """Step 7: ``site_id`` and ``seq_id`` added, well formed and stable; nothing else changed.

    Parameters
    ----------
    before : pandas.DataFrame
        Site table before :func:`src.data.identifiers.add_identifiers`.
    after : pandas.DataFrame
        Its result.
    fields : sequence of str, default SITE_ID_FIELDS
        Identity fields of an observation.

    Returns
    -------
    dict of str to bool
        Row count, other columns unchanged, ID columns appended; 64-character hex
        ``site_id``; ``seq_id = site_id + "_L" + length``; no missing IDs; one ``site_id``
        per observation and one observation per ``site_id`` (no collisions); ``site_id``
        equal to the SHA-256 of the identity fields, recomputed here from the documented
        definition (not with :mod:`src.data.identifiers`) on the rows reversed and
        re-indexed, so it also shows independence from row order and index.
    """
    fields = list(fields)
    columns_ok = list(after.columns) == [*before.columns, *ID_COLUMNS]
    try:
        pd.testing.assert_frame_equal(after[list(before.columns)], before)
        unchanged = True
    except (AssertionError, KeyError):
        unchanged = False
    checks = {
        "row count unchanged": len(after) == len(before),
        "existing columns, values and dtypes unchanged": unchanged,
        "site_id, seq_id appended": columns_ok,
    }
    if not columns_ok:
        return checks
    site_ids, seq_ids = after["site_id"], after["seq_id"]
    expected_seq_ids = [f"{s}_L{n}" for s, n in zip(site_ids, after["length"], strict=True)]
    reversed_rows = before.iloc[::-1].reset_index(drop=True)
    reference = _reference_site_ids(reversed_rows, fields)[::-1]
    distinct = after[[*fields, "site_id"]].drop_duplicates()
    checks.update(
        {
            "no missing site_id or seq_id": not after[list(ID_COLUMNS)].isna().any().any(),
            "ID dtypes str": all(str(after[col].dtype) == "str" for col in ID_COLUMNS),
            "site_id = 64 lowercase hex characters": bool(
                site_ids.str.fullmatch(r"[0-9a-f]{64}").all()
            ),
            "seq_id = site_id + '_L' + length": seq_ids.tolist() == expected_seq_ids,
            "same observation -> same site_id": bool(
                distinct.groupby(fields, dropna=False)["site_id"].nunique().eq(1).all()
            ),
            "different observations -> different site_id": bool(distinct["site_id"].is_unique),
            "site_id = SHA-256 of the identity fields (independent, rows reversed)": reference
            == site_ids.tolist(),
        }
    )
    return checks


def check_ids_across_windows(
    sites_a: pd.DataFrame, sites_b: pd.DataFrame, fields: Sequence[str] = SITE_ID_FIELDS
) -> dict[str, bool]:
    """Step 7: an observation keeps its ``site_id`` but gets a new ``seq_id`` per window size.

    Observations are matched on their identity ``fields`` (not on ``site_id``).

    Parameters
    ----------
    sites_a, sites_b : pandas.DataFrame
        The same file processed with two window sizes, both with IDs.
    fields : sequence of str, default SITE_ID_FIELDS
        Identity fields of an observation.

    Returns
    -------
    dict of str to bool
    """
    fields = list(fields)
    cols = [*fields, "site_id", "seq_id", "length"]
    both = sites_a[cols].merge(sites_b[cols], on=fields, suffixes=("_a", "_b"))
    # A site with a window of the larger length also has one of the smaller length.
    longer, shorter = (
        (sites_a, sites_b)
        if sites_a["length"].max() >= sites_b["length"].max()
        else (sites_b, sites_a)
    )
    covered = longer[fields].merge(
        shorter[fields].drop_duplicates(), on=fields, how="left", indicator=True
    )["_merge"]
    return {
        "observations in both tables": len(both) > 0,
        "every observation of the longer window is in the other table": bool(
            covered.eq("both").all()
        ),
        "window lengths differ": bool((both["length_a"] != both["length_b"]).all()),
        "same observation -> same site_id in both": bool(
            (both["site_id_a"] == both["site_id_b"]).all()
        ),
        "same observation -> different seq_id": bool((both["seq_id_a"] != both["seq_id_b"]).all()),
    }


def check_processed_files(
    sites: pd.DataFrame,
    summary: pd.DataFrame,
    window: int,
    paths: Sequence[object],
) -> dict[str, bool]:
    """Step 8: the combined site table agrees with the per-file summaries and the schema.

    Parameters
    ----------
    sites : pandas.DataFrame
        ``ProcessedFiles.sites`` from :func:`src.data.pipeline.process_files`.
    summary : pandas.DataFrame
        ``ProcessedFiles.summary`` of the same call.
    window : int
        Window radius W used.
    paths : sequence
        The input paths, in processing order.

    Returns
    -------
    dict of str to bool
    """
    expected_paths = [str(path) for path in paths]
    if summary.empty:
        return {
            "one summary row per input file, in order": not expected_paths,
            "combined rows = sum of final sites": sites.empty,
            "combined columns and dtypes = final schema": schema_matches(sites),
        }
    length = 2 * window + 1
    keys = ["cell_line", "RBP", "replicate", "split"]
    found = {key: n for key, n in sites.groupby(keys, sort=False).size().items()}
    per_file = summary[["cell_line", "rbp", "replicate", "split", "final sites"]]
    expected = {(c, r, int(rep), s): int(n) for c, r, rep, s, n in per_file.itertuples(index=False)}
    positives = sites.groupby(keys, sort=False)["label"].sum()
    expected_positives = {
        (c, r, int(rep), s): int(n)
        for c, r, rep, s, n in summary[
            ["cell_line", "rbp", "replicate", "split", "positives"]
        ].itertuples(index=False)
    }
    return {
        "one summary row per input file, in order": summary["path"].tolist() == expected_paths,
        "all step checks passed in every file": bool(
            (summary["checks"] > 0).all() and (summary["checks passed"] == summary["checks"]).all()
        ),
        "per file: input rows = rows removed + rows kept": bool(
            (
                summary["input rows"]
                == summary["rows without sites (removed)"] + summary["rows with sites"]
            ).all()
        ),
        "per file: sites = final sites + sites without window": bool(
            (
                summary["sites"]
                == summary["final sites"] + summary["sites without window (removed)"]
            ).all()
        ),
        "combined rows = sum of final sites": len(sites) == int(summary["final sites"].sum()),
        "rows of each source file = its final sites": set(found) <= set(expected)
        and all(found.get(key, 0) == n for key, n in expected.items()),
        "positives of each source file = summary": all(
            int(positives.get(key, 0)) == n for key, n in expected_positives.items()
        ),
        "combined columns and dtypes = final schema": schema_matches(sites),
        "index 0..n-1": sites.index.equals(pd.RangeIndex(len(sites))),
        "site_id unique across files": bool(sites["site_id"].is_unique),
        "seq_id unique across files": bool(sites["seq_id"].is_unique),
        "label = is_crosslinked": bool(
            (sites["label"] == sites["is_crosslinked"].astype("int64")).all()
        ),
        "window = W, length = 2W + 1, len(seq) = length": bool(
            (sites["window"] == window).all()
            and (sites["length"] == length).all()
            and (sites["seq"].str.len() == length).all()
        ),
        "clip_index in [0, length)": bool(sites["clip_index"].between(0, length - 1).all()),
    }


def check_same_sites(a: pd.DataFrame, b: pd.DataFrame, key: str = "site_id") -> dict[str, bool]:
    """Two site tables contain the same rows, whatever their order.

    Parameters
    ----------
    a, b : pandas.DataFrame
        Site tables, e.g. the same files processed in two orders.
    key : str, default "site_id"
        Column to sort by before comparing.

    Returns
    -------
    dict of str to bool
    """
    sorted_a = a.sort_values(key, kind="stable").reset_index(drop=True)
    sorted_b = b.sort_values(key, kind="stable").reset_index(drop=True)
    try:
        pd.testing.assert_frame_equal(sorted_a, sorted_b)
        identical = True
    except AssertionError:
        identical = False
    return {
        "same number of rows": len(a) == len(b),
        f"same {key} values": set(a[key]) == set(b[key]),
        f"identical rows after sorting by {key}": identical,
    }


def check_files_unchanged(before: pd.DataFrame, after: pd.DataFrame) -> dict[str, bool]:
    """Input files have the same size, modification time and SHA-256 as before.

    Parameters
    ----------
    before, after : pandas.DataFrame
        :func:`src.data.pipeline.file_fingerprints` before and after processing.

    Returns
    -------
    dict of str to bool
    """
    same_files = before["path"].tolist() == after["path"].tolist()
    checks = {"same files": same_files}
    for col, name in [("size", "sizes"), ("mtime_ns", "modification times"), ("sha256", "SHA-256")]:
        checks[f"same {name}"] = same_files and before[col].tolist() == after[col].tolist()
    return checks


def check_sequence_files(
    files: Mapping[str, str | Path],
    summary: pd.DataFrame,
    length: int,
    batch_size: int = 250_000,
) -> dict[str, bool]:
    """Step 9: validate the written RBP files of a run against its per-file summary.

    Reads every file in batches (never a whole file at once); only the ``site_id`` column
    is kept in full, to check uniqueness over all files.

    Parameters
    ----------
    files : mapping of str to str or Path
        RBP name to its ``<RBP>/<split>.parquet`` written by
        :func:`src.data.pipeline.write_site_tables` (see
        :func:`src.data.sequence_set.rbp_files`).
    summary : pandas.DataFrame
        The per-file summary returned with them.
    length : int
        Sequence length L (``data.length``).
    batch_size : int, default 250000
        Rows read at a time.

    Returns
    -------
    dict of str to bool
        One file per RBP of the summary, schema of every file, RBP of every row = its
        file's RBP, row counts (total, per source file, positives per source file), no
        missing values, unique ``site_id`` over all files, ``seq_id = site_id + "_L" + L``,
        ``length``, ``window``, sequence lengths and letters, ``clip_index`` range, labels,
        and the per-file step checks recorded in ``summary``.
    """
    keys = ["cell_line", "RBP", "replicate", "split"]
    window = (length - 1) // 2
    suffix = pa.scalar(f"_L{length}")
    rows_per_file: Counter = Counter()
    positives_per_file: Counter = Counter()
    site_ids = []
    n_rows = 0
    flags = dict.fromkeys(
        ["schema", "rbp", "nulls", "length", "window", "seq", "letters", "clip", "label", "seq_id"],
        True,
    )
    for rbp, path in files.items():
        parquet = pq.ParquetFile(path)
        n_rows += parquet.metadata.num_rows
        flags["schema"] &= parquet.schema_arrow.equals(arrow_schema(), check_metadata=False)
        for batch in parquet.iter_batches(batch_size=batch_size):
            table = pa.Table.from_batches([batch])
            flags["nulls"] &= all(column.null_count == 0 for column in table.columns)
            flags["rbp"] &= pc.all(pc.equal(table["RBP"], rbp)).as_py() is not False
            meta = table.select([*keys, "label"]).to_pandas()
            rows_per_file.update(meta.groupby(keys).size().to_dict())
            positives_per_file.update(meta.groupby(keys)["label"].sum().to_dict())
            clip = table["clip_index"]
            flags["length"] &= pc.all(pc.equal(table["length"], length)).as_py() is not False
            flags["window"] &= pc.all(pc.equal(table["window"], window)).as_py() is not False
            flags["seq"] &= (
                pc.all(pc.equal(pc.utf8_length(table["seq"]), length)).as_py() is not False
            )
            flags["letters"] &= (
                pc.all(pc.match_substring_regex(table["seq"], "^[ACGTN]+$")).as_py() is not False
            )
            flags["clip"] &= (
                pc.all(pc.and_(pc.greater_equal(clip, 0), pc.less(clip, length))).as_py()
                is not False
            )
            flags["label"] &= (
                pc.all(
                    pc.equal(table["label"], pc.cast(table["is_crosslinked"], pa.int64()))
                ).as_py()
                is not False
            )
            expected_seq_ids = pc.binary_join_element_wise(table["site_id"], suffix, "")
            flags["seq_id"] &= (
                pc.all(pc.equal(table["seq_id"], expected_seq_ids)).as_py() is not False
            )
            site_ids.append(table["site_id"])

    distinct = pc.count_distinct(pa.chunked_array(site_ids, pa.string())).as_py() if site_ids else 0
    per_file = summary[["cell_line", "rbp", "replicate", "split", "final sites", "positives"]]
    expected_rows = {
        (c, r, int(rep), s): int(n) for c, r, rep, s, n, _ in per_file.itertuples(index=False)
    }
    expected_pos = {
        (c, r, int(rep), s): int(p) for c, r, rep, s, _, p in per_file.itertuples(index=False)
    }
    return {
        "one file per RBP of the summary": sorted(files) == sorted(set(summary["rbp"])),
        "schema = final schema (no missing values allowed)": flags["schema"],
        "RBP of every row = the RBP of its file": flags["rbp"],
        "rows = sum of final sites in the summary": n_rows == int(summary["final sites"].sum()),
        "rows of each source file = summary": dict(rows_per_file)
        == {key: n for key, n in expected_rows.items() if n > 0},
        "positives of each source file = summary": all(
            int(positives_per_file.get(key, 0)) == n for key, n in expected_pos.items()
        ),
        "per-file step checks: none failed": bool(
            (summary["checks passed"] == summary["checks"]).all()
        ),
        "no missing values": flags["nulls"],
        "site_id unique": distinct == n_rows,
        f"seq_id = site_id + '_L{length}'": flags["seq_id"],
        f"length = {length}": flags["length"],
        f"window = {window}": flags["window"],
        f"every seq has {length} nt": flags["seq"],
        "seq letters only A, C, G, T, N": flags["letters"],
        "clip_index in [0, length)": flags["clip"],
        "label = is_crosslinked (0/1)": flags["label"],
    }
