"""Rebuild a prepared sequence set from its source files, without the pipeline code.

:func:`check_rebuild` recomputes every row of a set that ``scripts/prepare_sequences.py`` wrote
from the rbpkit split files with plain Python, and compares all 19 columns, ``excluded.parquet``,
``summary.csv`` and ``sources.csv`` with the rebuild. Length, split, protocol and file selection
come from the set's own ``config.yaml``. The rules are the pipeline's, written again here
(nothing is imported from :mod:`src.data`), so a mistake in the pipeline is not repeated here.

Rules (L = ``data.length``, W = (L - 1) // 2):

1. Every site of a source file (one entry of a gene row's ``pos_col`` list) gives one row.
2. Window: ``start = min(max(pos - W, 0), len(seq_col) - L)``, ``seq = seq_col[start:start + L]``,
   ``clip_index = pos - start``: centred on the site, pushed inwards at a gene end.
3. A gene shorter than L has no window: its sites go to ``excluded.parquet`` instead, with
   ``window`` W and ``length`` L and no ``seq`` or ``clip_index``.
4. ``label`` = 1 if ``is_crosslinked`` else 0 (``is_crosslinked`` must be a boolean);
   ``window`` = W; ``length`` = L.
5. ``cell_line``, ``replicate`` and ``split`` come from the path
   ``<protocol>_<cell_line>/<RBP>/rep<N>_<split>.parquet``; RBP and the other site fields are
   copied from the source lists.
6. ``site_id`` = SHA-256 of the JSON list ``["site_id/v1", gene_id, pos_col, chrom_col,
   start_col, end_col, strand_col, RBP, cell_line, replicate, split]`` (the definition in
   ``src/data/identifiers.py``, written again); ``seq_id`` = ``site_id + "_L<L>"``.
7. Files: the ``rep<N>_<split>.parquet`` files of the configured protocol, cell lines and
   replicates, narrowed by ``preprocessing.files``, then the first ``preprocessing.max_files``.
8. The rows of all source files of an RBP go to ``<rbp_sequences_dir>/<RBP>/<split>.parquet``:
   19 columns with the pipeline's types (string, int64, bool). No other RBP folder has a
   ``<split>.parquet`` (folders starting with ``.`` or ``_`` do not count).
9. ``summary.csv`` has one row per source file: the metadata of its path, the counts of rules
   1-4, the duplicate counts of its rows (rows sharing a site_id; rows of one genomic site in
   2+ genes, and such sites with both labels; rows whose window occurs under 2+ site_ids, and
   such windows with both labels), and all step checks passed. ``sources.csv`` lists every
   processed file once, with the size and SHA-256 it has now.
"""

from __future__ import annotations

import hashlib
import json
import logging
import re
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from omegaconf import DictConfig, OmegaConf

from src.verify.common import (
    OUTPUT_COLUMNS,
    OUTPUT_TYPES,
    REPORT_FILES,
    SKIPPED_PREFIXES,
    SPLIT_FILE_RE,
    Check,
    CheckList,
    read_report_csv,
    type_ok,
)

log = logging.getLogger(__name__)

__all__ = ["check_rebuild", "path_meta", "rebuild_file", "selected_files", "set_problem", "site_id"]

#: Site fields copied from the source lists, in output order.
SITE_COLUMNS = OUTPUT_COLUMNS[:9]
#: Columns of ``excluded.parquet`` compared with the rebuild; its seq and clip_index are missing.
EXCLUDED_COLUMNS = [*SITE_COLUMNS, "window", "length", "cell_line", "replicate", "split"]
_EXCLUDED_ALL = {*EXCLUDED_COLUMNS, "seq", "clip_index"}
#: Counts of ``summary.csv`` that the rebuild recomputes.
COUNTS = [
    "input rows",
    "rows without sites (removed)",
    "rows with sites",
    "sites",
    "sites without window (removed)",
    "final sites",
    "positives",
    "negatives",
    "shifted windows",
    "duplicate observations (rows)",
    "duplicate observations (site_ids)",
    "shared genomic sites (rows)",
    "shared genomic sites (conflicting labels)",
    "identical windows (rows)",
    "identical windows (conflicting labels)",
]

Row = tuple[Any, ...]


def path_meta(path: str | Path, protocol: str) -> dict[str, Any] | None:
    """Dataset, cell line, RBP, replicate and split of a source path (rule 5).

    Parameters
    ----------
    path : str or Path
        ``<protocol>_<cell_line>/<RBP>/rep<N>_<split>.parquet``.
    protocol : str
        ``data.protocol`` of the set, e.g. ``"eCLIP"``.

    Returns
    -------
    dict or None
        Keys ``dataset``, ``cell_line``, ``rbp``, ``replicate``, ``split``; None if the path
        does not have that form.
    """
    path = Path(path)
    match = SPLIT_FILE_RE.fullmatch(path.name)
    dataset = path.parent.parent.name
    if match is None or not dataset.startswith(f"{protocol}_") or dataset == f"{protocol}_":
        return None
    return {
        "dataset": dataset,
        "cell_line": dataset[len(protocol) + 1 :],
        "rbp": path.parent.name,
        "replicate": int(match["replicate"]),
        "split": match["split"],
    }


def site_id(values: list[Any]) -> str:
    """Rule 6: SHA-256 of the identity fields of one site.

    Parameters
    ----------
    values : list
        gene_id, pos_col, chrom_col, start_col, end_col, strand_col, RBP, cell_line,
        replicate, split.

    Returns
    -------
    str
        64 lowercase hexadecimal characters.
    """
    text = json.dumps(["site_id/v1", *values], separators=(",", ":"), ensure_ascii=True)
    return hashlib.sha256(text.encode("ascii")).hexdigest()


def _sha256(path: Path) -> str:
    """SHA-256 of a file's bytes."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 22), b""):
            digest.update(block)
    return digest.hexdigest()


def rebuild_file(
    path: Path, meta: dict[str, Any], length: int, w: int
) -> tuple[Counter[Row], Counter[Row], dict[str, int]]:
    """Rules 1-6 and 9 on one source file: the expected rows, excluded rows and counts.

    Parameters
    ----------
    path : Path
        rbpkit split file.
    meta : dict
        :func:`path_meta` of ``path``.
    length : int
        Sequence length L.
    w : int
        Window radius W.

    Returns
    -------
    rows : Counter
        Expected output rows (tuples in :data:`OUTPUT_COLUMNS` order) and how often each occurs.
    excluded : Counter
        Expected rows of ``excluded.parquet`` (tuples in :data:`EXCLUDED_COLUMNS` order).
    counts : dict of str to int
        The :data:`COUNTS` of the file, and ``"is_crosslinked not boolean"``.
    """
    source = pd.read_parquet(path, columns=["gene_id", "seq_col", *SITE_COLUMNS[1:]])
    rows: Counter[Row] = Counter()
    excluded: Counter[Row] = Counter()
    counts = dict.fromkeys(COUNTS, 0)
    counts["input rows"] = len(source)
    counts["is_crosslinked not boolean"] = 0
    experiment = (meta["cell_line"], meta["replicate"], meta["split"])
    for gene, seq, *lists in source.itertuples(index=False, name=None):
        lists = [[] if values is None else values for values in lists]
        counts["rows with sites"] += len(lists[0]) > 0
        for pos, chrom, start, end, strand, region, rbp, crosslinked in zip(*lists, strict=True):
            counts["is_crosslinked not boolean"] += not isinstance(crosslinked, (bool, np.bool_))
            site = (
                str(gene),
                int(pos),
                str(chrom),
                int(start),
                int(end),
                str(strand),
                str(region),
                str(rbp),
                bool(crosslinked),
            )
            counts["sites"] += 1
            if len(seq) < length:
                excluded[(*site, w, length, *experiment)] += 1
                continue
            a = min(max(site[1] - w, 0), len(seq) - length)
            sid = site_id([*site[:6], site[7], *experiment])
            row = (
                *site,
                seq[a : a + length],
                site[1] - a,
                w,
                length,
                int(site[8]),
                *experiment,
                sid,
                f"{sid}_L{length}",
            )
            rows[row] += 1
    counts["rows without sites (removed)"] = counts["input rows"] - counts["rows with sites"]
    counts["sites without window (removed)"] = sum(excluded.values())
    counts["final sites"] = sum(rows.values())
    counts["positives"] = sum(n for row, n in rows.items() if row[8])
    counts["negatives"] = counts["final sites"] - counts["positives"]
    counts["shifted windows"] = sum(n for row, n in rows.items() if row[10] != w)
    # rule 9: row indices 0 gene, 2-5 coordinates and strand, 7 RBP, 9 seq, 13 label, 17 site_id
    by_id: Counter[str] = Counter()
    by_site: defaultdict[Row, list[Any]] = defaultdict(
        lambda: [0, set(), set()]
    )  # rows, genes, labels
    by_seq: defaultdict[Row, list[Any]] = defaultdict(
        lambda: [0, set(), set()]
    )  # rows, ids, labels
    for row, n in rows.items():
        by_id[row[17]] += n
        for group, member in (
            (by_site[(*row[2:6], row[7])], row[0]),
            (by_seq[(row[7], row[9])], row[17]),
        ):
            group[0] += n
            group[1].add(member)
            group[2].add(row[13])
    shared = [g for g in by_site.values() if g[0] > 1 and len(g[1]) > 1]
    identical = [g for g in by_seq.values() if g[0] > 1 and len(g[1]) > 1]
    counts["duplicate observations (rows)"] = sum(n for n in by_id.values() if n > 1)
    counts["duplicate observations (site_ids)"] = sum(n > 1 for n in by_id.values())
    counts["shared genomic sites (rows)"] = sum(g[0] for g in shared)
    counts["shared genomic sites (conflicting labels)"] = sum(len(g[2]) > 1 for g in shared)
    counts["identical windows (rows)"] = sum(g[0] for g in identical)
    counts["identical windows (conflicting labels)"] = sum(len(g[2]) > 1 for g in identical)
    return rows, excluded, counts


def _differences(
    expected: Counter[Row], got: Counter[Row], columns: list[str], limit: int = 3
) -> str:
    """The first rows that differ; for rows of the same site, the columns that differ."""
    missing, extra = expected - got, got - expected

    def key(row: Row) -> Row:
        return row[0], row[1], row[3]  # gene_id, pos_col, start_col

    def where(row: Row) -> str:
        return f"gene {row[0]} pos {row[1]} ({row[7]}, crosslinked={row[8]})"

    extra_by_key = {key(row): row for row in extra}
    lines = [
        (
            f"{sum(missing.values())} rebuilt rows not in the output, "
            f"{sum(extra.values())} output rows not in the rebuild"
        )
    ]
    for row in list(missing)[:limit]:
        other = extra_by_key.get(key(row))
        if other is None:
            lines.append(f"missing from the output: {where(row)}")
        else:
            cols = [col for col, a, b in zip(columns, row, other, strict=True) if a != b]
            lines.append(f"{where(row)}: differs in {', '.join(cols)}")
    missing_keys = {key(row) for row in missing}
    unpaired = [row for row in extra if key(row) not in missing_keys]
    lines += [f"extra in the output: {where(row)}" for row in unpaired[:limit]]
    return "\n".join(lines)


def selected_files(cfg: DictConfig, protocol: str) -> tuple[list[Path], str]:
    """Rule 7: the files a run with this configuration processes, and how they were chosen.

    Parameters
    ----------
    cfg : DictConfig
        The set's own ``config.yaml``.
    protocol : str
        ``cfg.data.protocol``.

    Returns
    -------
    files : list of Path
    how : str
        How the files were chosen, for messages.
    """
    clip_dir = Path(cfg.paths.clip_dir)
    replicates = {int(r) for r in cfg.data.replicates}
    split = str(cfg.data.split)
    cell_lines = list(dict.fromkeys(cfg.data.cell_lines))  # a cell line listed twice counts once
    candidates: list[tuple[tuple[str, str, int], Path]] = []
    for cell_line in cell_lines:
        for path in (clip_dir / f"{protocol}_{cell_line}").glob(f"*/rep*_{split}.parquet"):
            meta = path_meta(path, protocol)
            if meta and meta["replicate"] in replicates and meta["split"] == split:
                candidates.append(((meta["cell_line"], meta["rbp"], meta["replicate"]), path))
    selected = [path for _, path in sorted(candidates)]
    how = f"{len(selected)} {split} files of {protocol} {cell_lines} rep {sorted(replicates)}"
    if cfg.preprocessing.files is not None:
        selectors = OmegaConf.to_container(cfg.preprocessing.files, resolve=True)
        selected = [
            path
            for path in selected
            if any(
                all((path_meta(path, protocol) or {}).get(k) == v for k, v in selector.items())
                for selector in selectors
            )
        ]
        how += f", {len(selectors)} selectors in preprocessing.files"
    if cfg.preprocessing.max_files is not None:
        selected = selected[: int(cfg.preprocessing.max_files)]
        how += f", first {cfg.preprocessing.max_files}"
    return selected, how


def set_problem(rbp_dir: str | Path, report_dir: str | Path, split: str) -> str | None:
    """Why there is no finished set to check, or None if there is one.

    Parameters
    ----------
    rbp_dir : str or Path
        Folder with one subfolder per RBP (``paths.rbp_sequences_dir``).
    report_dir : str or Path
        The run's records (``paths.sequence_report_dir``).
    split : str
        Split of the set.

    Returns
    -------
    str or None
        A message saying what to do, or None.
    """
    rbp_dir, report_dir = Path(rbp_dir), Path(report_dir)
    staging = sorted(report_dir.parent.glob(f".{report_dir.name}.staging-*"))
    missing = [name for name in REPORT_FILES if not (report_dir / name).exists()]
    if staging and missing:
        return (
            f"{report_dir}: a prepare run is still writing this set ({staging[-1].name}). "
            "Wait until it has finished, then run this again."
        )
    if (rbp_dir / split / "sequences.parquet").exists() and missing:
        return (
            f"{rbp_dir / split} holds a set in the old layout (one sequences.parquet for all "
            "RBPs). scripts/prepare_sequences.py now writes <sequences_dir>/L<L>/<RBP>/<split>"
            ".parquet and the records in <sequences_dir>/reports/L<L>/<split>/: rerun it."
        )
    if len(missing) == len(REPORT_FILES):
        return (
            f"No sequence set in {report_dir}. Run scripts/prepare_sequences.py first with the "
            "same paths.sequences_dir, data.length and data.split, or give their values here."
        )
    if missing:
        return (
            f"{report_dir} is incomplete, missing {missing}: rerun the prepare run with overwrite."
        )
    return None


def _same_path(a: str | Path | None, b: Path) -> bool:
    return a is not None and Path(a).resolve() == b.resolve()


def _rows_of(table: pd.DataFrame, meta: dict[str, Any], rbp: str) -> pd.Series:
    """Rows of ``excluded.parquet`` that belong to one source file."""
    return (
        (table["cell_line"] == meta["cell_line"])
        & (table["RBP"] == rbp)
        & (table["replicate"] == meta["replicate"])
        & (table["split"] == meta["split"])
    )


def check_rebuild(rbp_dir: str | Path, report_dir: str | Path) -> list[Check]:
    """Rebuild a finished set from its source files and compare it with what was written.

    Parameters
    ----------
    rbp_dir : str or Path
        Folder with one subfolder per RBP (``paths.rbp_sequences_dir``).
    report_dir : str or Path
        The run's records (``paths.sequence_report_dir``); see :func:`set_problem` first.

    Returns
    -------
    list of Check
        Group ``rebuild``: checks of the whole set, then per RBP file and per source file.
    """
    rbp_dir, report_dir = Path(rbp_dir), Path(report_dir)
    checks = CheckList("rebuild")
    cfg = OmegaConf.load(report_dir / "config.yaml")
    length = int(cfg.data.length)
    w = (length - 1) // 2
    split, protocol = str(cfg.data.split), str(cfg.data.protocol)
    summary = read_report_csv(report_dir / "summary.csv")
    sources = read_report_csv(report_dir / "sources.csv")
    excluded_table = pq.read_table(report_dir / "excluded.parquet")
    excluded = excluded_table.to_pandas(ignore_metadata=True)
    processed = [Path(p) for p in summary["path"]]
    metas = [path_meta(p, protocol) for p in processed]
    log.info("rebuild: L=%d (W=%d), split %s, %d source files", length, w, split, len(summary))

    saved_rbp_dir = OmegaConf.select(cfg, "paths.rbp_sequences_dir")
    saved_report = OmegaConf.select(cfg, "paths.sequence_report_dir")
    default_names = rbp_dir.name == f"L{length}" and report_dir.parts[-3:] == (
        "reports",
        f"L{length}",
        split,
    )
    where_written = _same_path(saved_rbp_dir, rbp_dir) and _same_path(saved_report, report_dir)
    named_like_a_set = bool(re.fullmatch(r"L\d+", rbp_dir.name)) or (
        report_dir.parent.parent.name == "reports"
    )
    if not (default_names or where_written) and not named_like_a_set:
        log.warning(
            "not where the run wrote it (%s, %s): moved or copied?", saved_rbp_dir, saved_report
        )
    checks.add(
        f"folders fit L{length}, split {split} of config.yaml (default names, or where the run "
        "wrote them)",
        default_names or where_written or not named_like_a_set,
        f"{rbp_dir.name}/ and {'/'.join(report_dir.parts[-3:])}/, written to {saved_rbp_dir} "
        f"and {saved_report}",
    )
    checks.add(
        f"every processed path is {protocol}_<cell_line>/<RBP>/rep<N>_<split>.parquet", all(metas)
    )
    excluded_columns_ok = set(excluded.columns) == _EXCLUDED_ALL
    checks.add(
        "excluded.parquet has the 16 columns of the pipeline",
        excluded_columns_ok,
        f"missing {sorted(_EXCLUDED_ALL - set(excluded.columns))}, "
        f"extra {sorted(set(excluded.columns) - _EXCLUDED_ALL)}",
    )
    if not all(metas) or not excluded_columns_ok:
        return checks.checks  # rows cannot be compared
    if len(excluded):
        wrong = [
            f"{field.name}: {field.type}"
            for field in excluded_table.schema
            if field.name in OUTPUT_TYPES
            and field.name not in ("seq", "clip_index")
            and not type_ok(field.type, OUTPUT_TYPES[field.name])
        ]
        checks.add(
            "excluded.parquet column types = the pipeline's (string, int64, bool)",
            not wrong,
            str(wrong),
        )
    checks.add("no file processed twice", len(set(processed)) == len(processed))
    path_fields = ["cell_line", "rbp", "replicate", "split"]
    wrong_meta = [
        f"{path}: summary {[row[c] for c in path_fields]}, path {[meta[c] for c in path_fields]}"
        for (_, row), path, meta in zip(summary.iterrows(), processed, metas, strict=True)
        if [str(row[c]) for c in path_fields] != [str(meta[c]) for c in path_fields]
    ]
    checks.add(
        "summary.csv cell_line, rbp, replicate, split = those of the path",
        not wrong_meta,
        "\n".join(wrong_meta[:5]),
    )
    not_all = summary["checks passed"] != summary["checks"]
    checks.add(
        "summary.csv: every step check passed in every file",
        not not_all.any(),
        summary.loc[not_all, ["path", "checks passed", "checks"]].to_string(),
    )
    if (summary["checks"] == 0).any():
        log.warning(
            "%d files ran no step checks (preprocessing.validate=false)",
            (summary["checks"] == 0).sum(),
        )
    expected, how = selected_files(cfg, protocol)
    checks.add(
        f"processed files = the {len(expected)} files the config selects ({how})",
        set(processed) == set(expected),
        f"not processed: {sorted(map(str, set(expected) - set(processed)))[:5]}\n"
        f"not selected: {sorted(map(str, set(processed) - set(expected)))[:5]}",
    )
    listed = [Path(p) for p in sources["path"]]
    checks.add(
        "sources.csv lists every processed file once",
        sorted(listed) == sorted(processed) and len(set(listed)) == len(listed),
    )
    changed, touched = [], []
    for path_text, size, mtime, digest in sources[
        ["path", "size", "mtime_ns", "sha256"]
    ].itertuples(index=False):
        path = Path(path_text)
        if not path.is_file() or path.stat().st_size != size or _sha256(path) != digest:
            changed.append(str(path))
        elif path.stat().st_mtime_ns != mtime:
            touched.append(str(path))
    checks.add(
        "source files unchanged since the run (size and SHA-256 in sources.csv)",
        not changed,
        f"changed or missing: {changed[:5]} (the rebuild reads them as they are now)",
    )
    if touched:
        log.info(
            "%d source files have a new modification time but the same bytes, e.g. %s",
            len(touched),
            touched[0],
        )

    by_rbp: dict[str, list[tuple[pd.Series, Path, dict[str, Any]]]] = {}
    for (_, row), path, meta in zip(summary.iterrows(), processed, metas, strict=True):
        by_rbp.setdefault(meta["rbp"], []).append((row, path, meta))
    files = {rbp: rbp_dir / rbp / f"{split}.parquet" for rbp in sorted(by_rbp)}
    on_disk = sorted(
        path.parent.name
        for path in (rbp_dir.glob(f"*/{split}.parquet") if rbp_dir.is_dir() else [])
        if path.is_file() and not path.parent.name.startswith(SKIPPED_PREFIXES)
    )
    absent = [rbp for rbp, path in files.items() if not path.is_file()]
    stray = [rbp for rbp in on_disk if rbp not in files]
    checks.add(
        f"one {split}.parquet per RBP of the set in {rbp_dir.name}/ ({len(files)} RBPs)",
        not absent,
        f"missing: {absent[:10]}",
    )
    checks.add(
        f"no {split}.parquet of an RBP outside the set in {rbp_dir.name}/",
        not stray,
        f"not in summary.csv: {stray[:10]} (left by an earlier run?)",
    )

    rows_seen = excluded_seen = 0
    for rbp, entries in by_rbp.items():
        path = files[rbp]
        readable, names, n_rows = path.is_file(), None, 0
        positions: defaultdict[Row, list[int]] = defaultdict(list)
        got_all = pd.DataFrame()
        if readable:
            try:
                parquet = pq.ParquetFile(path)
                names = parquet.schema_arrow.names
            except Exception as err:  # noqa: BLE001 - a broken file is a finding, not a crash
                readable = False
                names = f"not readable as Parquet: {type(err).__name__}: {str(err)[:100]}"
            readable = readable and names == OUTPUT_COLUMNS
        if not readable:
            if path.is_file():
                checks.add(
                    f"{rbp}: readable, with the 19 output columns in order", False, str(names)
                )
        else:
            # every row group, read without the pandas metadata: the rows stored, not the footer
            got_all = parquet.read().to_pandas(ignore_metadata=True)
            n_rows = len(got_all)
            log.info("rebuild: %s/%s, %d rows from %d files", rbp, path.name, n_rows, len(entries))
            checks.add(f"{rbp}: readable, with the 19 output columns in order", True)
            wrong = [
                f"{field.name}: {field.type}"
                for field in parquet.schema_arrow
                if not type_ok(field.type, OUTPUT_TYPES[field.name])
            ]
            checks.add(
                f"{rbp}: column types = the pipeline's (string, int64, bool)", not wrong, str(wrong)
            )
            found_rbps = sorted(map(str, set(got_all["RBP"])))
            found_splits = sorted(map(str, set(got_all["split"])))
            checks.add(
                f"{rbp}: every row has RBP {rbp} and split {split}",
                set(found_rbps) <= {rbp} and set(found_splits) <= {split},
                f"RBP {found_rbps[:10]}, split {found_splits[:10]}",
            )
            keys = zip(got_all["cell_line"], got_all["RBP"], got_all["replicate"], got_all["split"])
            for i, key in enumerate(keys):
                positions[key].append(i)
        for row, source, meta in entries:
            label = f"{meta['cell_line']} {rbp} rep{meta['replicate']} {meta['split']}"
            key = (meta["cell_line"], rbp, meta["replicate"], meta["split"])
            if not source.is_file():
                checks.add(f"{label}: source file exists, to rebuild from ({source})", False)
                if readable:
                    rows_seen += len(positions.pop(key, []))
                if not excluded.empty:  # its rows are accounted for, though not compared
                    excluded_seen += int(_rows_of(excluded, meta, rbp).sum())
                continue
            rows, excl, counts = rebuild_file(source, meta, length, w)
            checks.add(
                f"{label}: is_crosslinked of every source site is a boolean",
                counts["is_crosslinked not boolean"] == 0,
                f"{counts['is_crosslinked not boolean']} sites with other values",
            )
            if readable:  # otherwise already failed: no RBP file, or not the output columns
                got = got_all.iloc[positions.pop(key, [])]
                rows_seen += len(got)
                got_rows = Counter(got[OUTPUT_COLUMNS].itertuples(index=False, name=None))
                checks.add(
                    f"{label}: rows = rebuild, all 19 columns ({len(got)} rows, "
                    f"{counts['final sites']} rebuilt)",
                    got_rows == rows,
                    _differences(rows, got_rows, OUTPUT_COLUMNS),
                )
            mine = excluded[_rows_of(excluded, meta, rbp)] if not excluded.empty else excluded
            excluded_seen += len(mine)
            got_excl: Counter[Row] = (
                Counter(mine[EXCLUDED_COLUMNS].itertuples(index=False, name=None))
                if len(mine)
                else Counter()
            )
            no_window = mine.empty or bool(
                mine["seq"].isna().all() and mine["clip_index"].isna().all()
            )
            checks.add(
                f"{label}: excluded.parquet = sites on genes shorter than {length} nt, without "
                f"window ({len(mine)} rows, {counts['sites without window (removed)']} rebuilt)",
                got_excl == excl and no_window,
                _differences(excl, got_excl, EXCLUDED_COLUMNS),
            )
            wrong = [
                f"{c}: summary {row[c]}, rebuild {counts[c]}"
                for c in COUNTS
                if int(row[c]) != counts[c]
            ]
            shown = ", ".join(
                f"{counts[c]} {c}" for c in ["positives", "negatives", "shifted windows"]
            )
            checks.add(
                f"{label}: summary.csv counts = rebuild ({shown}, duplicate counts)",
                not wrong,
                "\n".join(wrong),
            )
        if readable:
            left = sum(len(v) for v in positions.values())
            checks.add(
                f"{rbp}: every row of {rbp}/{split}.parquet is from a processed file "
                f"({n_rows - left} of {n_rows})",
                left == 0,
            )

    checks.add(
        f"every row of excluded.parquet is from a processed file ({excluded_seen} of "
        f"{len(excluded)})",
        excluded_seen == len(excluded),
    )
    log.info(
        "rebuild: %d rows in %d RBP files and %d excluded sites compared",
        rows_seen,
        len(files),
        excluded_seen,
    )
    return checks.checks
