"""Step 1: the site table that every model and baseline reads, in the same order.

The RBPs are drawn at random from the HepG2 RBPs that have replicate-1 windows in all three
splits. Their 201-nt windows are read from the existing sequence sets (test: ours; train and
val: the same pipeline at commit a4f5082), each checked against its run report by
:func:`src.data.sequence_set.load_sequence_set`. Only rows of the configured cell line and
replicate are kept: the train/val files also hold K562 rows, whose split is drawn separately.

Checks that stop the run: the three runs' settings agree, the source files are unchanged since
the windows were cut (SHA-256 against ``sources.csv``), every row is a 201-nt window with a 0/1
label, site ids are unique, and an RBP's train, val and test genes are disjoint.

The only removal, the same for every model: windows with a letter outside
``filters.alphabet``. Its effect on class balance and on the matching of negatives (cells of
gene x region x target nucleotide) is measured before and after; a split beyond ``balance`` is
flagged. Windows whose exact sequence also occurs in an earlier split (overlapping genes in
different splits) are kept, as the splits were built, and counted in the report.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import yaml

from src.data.checks import require_checks
from src.data.sequence_set import load_sequence_set, read_report_csv

# The columns of sites.csv.gz, the copy for environments without pyarrow (HydraRNA).
CSV_COLUMNS = ["site_id", "RBP", "split", "label", "gene_id", "clip_index", "seq"]
# The columns that define the table's content hash, in this order (see table_hash).
HASH_COLUMNS = ["site_id", "seq", "clip_index", "label"]
# A matching cell: rbpkit matches each negative to a positive on these.
CELL_COLUMNS = ["gene_id", "region_col", "target_nt"]
SELECTION_METHOD = "numpy.random.default_rng(seed).choice(sorted(eligible), n, replace=False)"
REPO = Path(__file__).resolve().parents[2]


@dataclass
class SiteTable:
    """The site table and everything recorded while building it.

    Attributes
    ----------
    sites : pandas.DataFrame
        The kept windows: RBP after RBP (sorted by name), split after split
        (``data.splits``), each in file order; all columns of the window files.
    report : pandas.DataFrame
        One row per RBP and split: input file, rows read and kept, the alphabet removals,
        classes, identical windows within the split, genes, and the kept windows whose
        sequence also occurs in an earlier split (``dup_*``, see :func:`cross_split_duplicates`).
    balance : pandas.DataFrame
        One row per RBP, split and stage (``before`` / ``after`` the removals): see
        :func:`balance`, plus the ``disrupted`` flag on ``after`` rows.
    sources : pandas.DataFrame
        One row per source file: recorded and current size and SHA-256.
    overlaps : pandas.DataFrame
        Genes shared by two splits of an RBP (all 0, or the build stops).
    selection : dict
        Seed, method, eligible RBPs, draw order and the selected RBPs (sorted).
    checks : dict of str to bool
        Run-level checks (all passed, or the build stops).
    inputs : dict of str to str
        SHA-256 of every window file and report file read.
    table_hash : str
        :func:`table_hash` of ``sites``.
    disrupted : list of str
        ``"<RBP> <split>"`` of every split beyond the ``balance`` limits.
    """

    sites: pd.DataFrame
    report: pd.DataFrame
    balance: pd.DataFrame
    sources: pd.DataFrame
    overlaps: pd.DataFrame
    selection: dict[str, Any]
    checks: dict[str, bool]
    inputs: dict[str, str]
    table_hash: str
    disrupted: list[str]


def eligible_rbps(
    summaries: Mapping[str, pd.DataFrame], cell_line: str, replicate: int
) -> list[str]:
    """RBPs with windows of one cell line and replicate in every split.

    Parameters
    ----------
    summaries : mapping of str to pandas.DataFrame
        ``summary.csv`` of each split's run (columns ``cell_line``, ``rbp``, ``replicate``,
        ``final sites``).
    cell_line : str
    replicate : int

    Returns
    -------
    list of str
        Sorted by name.
    """
    if not summaries:
        raise ValueError("no split summaries given")
    per_split = []
    for summary in summaries.values():
        rows = summary[
            (summary["cell_line"] == cell_line)
            & (summary["replicate"] == replicate)
            & (summary["final sites"] > 0)
        ]
        per_split.append(set(rows["rbp"]))
    return sorted(set.intersection(*per_split))


def draw_rbps(eligible: Sequence[str], n: int, seed: int) -> list[str]:
    """Draw ``n`` RBPs without replacement, in draw order.

    The names are sorted first, so the draw does not depend on the order they are given in.

    Parameters
    ----------
    eligible : sequence of str
        Candidate RBPs, each once.
    n : int
        Number to draw, 1 to ``len(eligible)``.
    seed : int
        Seed of ``numpy.random.default_rng``.

    Returns
    -------
    list of str
    """
    names = sorted(eligible)
    if len(set(names)) != len(names):
        raise ValueError("eligible RBPs must be distinct")
    if not 1 <= n <= len(names):
        raise ValueError(f"cannot draw {n} of {len(names)} RBPs")
    drawn = np.random.default_rng(seed).choice(names, size=n, replace=False)
    return [str(name) for name in drawn]


def compare_configs(configs: Mapping[str, Mapping[str, Any]], length: int) -> dict[str, bool]:
    """Whether the splits' runs used the same settings.

    Parameters
    ----------
    configs : mapping of str to dict
        Each split's ``config.yaml``, keyed by split.
    length : int
        Expected window length.

    Returns
    -------
    dict of str to bool
        Per split: its config names this split, this length, and the same ``data`` (but for
        ``split``), ``preprocessing`` and ``paths.clip_dir`` as the first split's config.
        Output paths may differ.
    """

    def settings(cfg: Mapping[str, Any]) -> dict[str, Any]:
        data = {key: value for key, value in cfg["data"].items() if key != "split"}
        return {
            "data": data,
            "preprocessing": cfg["preprocessing"],
            "clip_dir": cfg["paths"]["clip_dir"],
        }

    first = next(iter(configs))
    reference = settings(configs[first])
    checks = {}
    for split, cfg in configs.items():
        checks[f"{split}: config.yaml is of split {split}"] = cfg["data"]["split"] == split
        checks[f"{split}: length {length}"] = cfg["data"]["length"] == length
        checks[f"{split}: same settings as {first}"] = settings(cfg) == reference
    return checks


def sha256_file(path: str | Path, chunk: int = 1 << 22) -> str:
    """SHA-256 of a file, read in chunks."""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        while block := handle.read(chunk):
            digest.update(block)
    return digest.hexdigest()


def check_sources(
    summary: pd.DataFrame,
    sources: pd.DataFrame,
    rbps: Sequence[str],
    cell_line: str,
    replicate: int,
    clip_dir: str | Path,
) -> pd.DataFrame:
    """Compare the source files of some RBPs with the fingerprints their run recorded.

    Parameters
    ----------
    summary, sources : pandas.DataFrame
        ``summary.csv`` and ``sources.csv`` of one split's run.
    rbps : sequence of str
    cell_line : str
    replicate : int
    clip_dir : str or Path
        Folder the source files must be in.

    Returns
    -------
    pandas.DataFrame
        One row per RBP: ``rbp``, ``source_file``, ``in_clip_dir``, ``size_ok``,
        ``sha256_ok``, ``sha256``.
    """
    rows = summary[
        (summary["cell_line"] == cell_line)
        & (summary["replicate"] == replicate)
        & summary["rbp"].isin(rbps)
    ]
    if sorted(rows["rbp"]) != sorted(rbps):
        raise ValueError(f"summary.csv does not have exactly one {cell_line} file per RBP")
    recorded = sources.set_index("path")
    out = []
    for rbp, path in zip(rows["rbp"], rows["path"]):
        source = Path(path)
        current = sha256_file(source)
        out.append(
            {
                "rbp": rbp,
                "source_file": str(source),
                "in_clip_dir": source.is_relative_to(clip_dir),
                "size_ok": int(recorded.loc[path, "size"]) == source.stat().st_size,
                "sha256_ok": recorded.loc[path, "sha256"] == current,
                "sha256": current,
            }
        )
    return pd.DataFrame(out)


def check_rows(
    rows: pd.DataFrame, split: str, cell_line: str, replicate: int, length: int
) -> dict[str, bool]:
    """Checks of one RBP's windows of one split.

    Returns
    -------
    dict of str to bool
        Split, cell line and replicate columns; ``length``, ``window`` and the sequence
        length; ``clip_index`` inside the window; labels 0/1 and equal to
        ``is_crosslinked``; both classes present; ``site_id`` unique.
    """
    return {
        "has rows": len(rows) > 0,
        "split column": bool((rows["split"] == split).all()),
        "cell line": bool((rows["cell_line"] == cell_line).all()),
        "replicate": bool((rows["replicate"] == replicate).all()),
        "length column": bool((rows["length"] == length).all()),
        "window radius": bool((rows["window"] == (length - 1) // 2).all()),
        "sequence length": bool((rows["seq"].str.len() == length).all()),
        "clip_index inside the window": bool(rows["clip_index"].between(0, length - 1).all()),
        "labels 0/1": bool(rows["label"].isin([0, 1]).all()),
        "label equals is_crosslinked": bool(
            (rows["label"] == rows["is_crosslinked"].astype(int)).all()
        ),
        "both classes": rows["label"].nunique() == 2,
        "site_id unique": bool(rows["site_id"].is_unique),
    }


def gene_overlaps(frames: Mapping[str, pd.DataFrame]) -> dict[str, int]:
    """Number of genes shared by each pair of splits, keyed ``"<a>&<b>"`` in split order."""
    genes = {split: set(frame["gene_id"]) for split, frame in frames.items()}
    splits = list(frames)
    return {
        f"{a}&{b}": len(genes[a] & genes[b]) for i, a in enumerate(splits) for b in splits[i + 1 :]
    }


def target_nucleotides(rows: pd.DataFrame) -> pd.Series:
    """The letter at ``clip_index`` of each window (the crosslink or negative site)."""
    letters = [seq[index] for seq, index in zip(rows["seq"], rows["clip_index"])]
    return pd.Series(letters, index=rows.index, dtype=object)


def in_alphabet(seqs: pd.Series, alphabet: str) -> pd.Series:
    """Whether each sequence has only letters of ``alphabet`` (case-sensitive)."""
    return seqs.str.fullmatch(f"[{re.escape(alphabet)}]+").astype(bool)


def cross_split_duplicates(frames: Mapping[str, pd.DataFrame]) -> dict[str, pd.DataFrame]:
    """Which windows repeat the exact sequence of a window of an earlier split.

    Parameters
    ----------
    frames : mapping of str to pandas.DataFrame
        One RBP's windows per split, in split order (columns ``seq``, ``label``).

    Returns
    -------
    dict of str to pandas.DataFrame
        Per split, aligned with its frame, boolean columns: ``in_earlier`` (the sequence
        occurs in an earlier split), ``in_first`` (it occurs in the first split, i.e. in
        training) and ``same_label_in_first`` (a window of the first split with this sequence
        has the same label). All False in the first split; identical windows within a split
        are not marked.
    """
    first: dict[str, set[int]] = {}  # sequence -> labels in the first split
    seen: set[str] = set()
    out = {}
    for position, (split, frame) in enumerate(frames.items()):
        labels_first = [first.get(seq) for seq in frame["seq"]]
        out[split] = pd.DataFrame(
            {
                "in_earlier": frame["seq"].isin(seen).to_numpy(),
                "in_first": [labels is not None for labels in labels_first],
                "same_label_in_first": [
                    labels is not None and int(label) in labels
                    for labels, label in zip(labels_first, frame["label"])
                ],
            },
            index=frame.index,
        )
        seen.update(frame["seq"])
        if position == 0:
            for seq, label in zip(frame["seq"], frame["label"]):
                first.setdefault(seq, set()).add(int(label))
    return out


def balance(rows: pd.DataFrame) -> dict[str, float]:
    """Class balance and matching of a set of windows.

    A matching cell is a gene x region x target nucleotide; rbpkit draws one negative per
    positive inside such a cell, so in a matched set each cell has as many positives as
    negatives.

    Returns
    -------
    dict
        ``sites``, ``positives``, ``negatives``, ``positive_share``; ``cells``,
        ``unbalanced_cells`` (positives != negatives), ``sites_in_unbalanced_cells``,
        ``unbalanced_share`` (their share of sites) and ``excess_share`` (sum over cells of
        abs(positives - negatives), over sites: the share that would have to go to rebalance
        every cell).
    """
    n = len(rows)
    if n == 0:
        raise ValueError("no windows")
    cells = (
        rows.assign(target_nt=target_nucleotides(rows))
        .groupby(CELL_COLUMNS, observed=True)["label"]
        .agg(["sum", "size"])
    )
    positives = cells["sum"]
    negatives = cells["size"] - cells["sum"]
    unbalanced = positives != negatives
    in_unbalanced = int(cells.loc[unbalanced, "size"].sum())
    n_positive = int(rows["label"].sum())
    return {
        "sites": n,
        "positives": n_positive,
        "negatives": n - n_positive,
        "positive_share": n_positive / n,
        "cells": len(cells),
        "unbalanced_cells": int(unbalanced.sum()),
        "sites_in_unbalanced_cells": in_unbalanced,
        "unbalanced_share": in_unbalanced / n,
        "excess_share": float((positives - negatives).abs().sum()) / n,
    }


def disrupted(
    before: Mapping[str, float],
    after: Mapping[str, float],
    share_range: Sequence[float],
    max_unbalanced_increase: float,
) -> bool:
    """Whether the removals moved a split beyond the limits.

    True if the positive share after is outside ``share_range``, or the share of sites in
    unbalanced cells grew by more than ``max_unbalanced_increase``.
    """
    low, high = share_range
    outside = not low <= after["positive_share"] <= high
    grown = after["unbalanced_share"] - before["unbalanced_share"] > max_unbalanced_increase
    return bool(outside or grown)


def table_hash(sites: pd.DataFrame) -> str:
    """Content hash of a site table, the same for its parquet and CSV copies.

    SHA-256 over one line per row, in order: the ``HASH_COLUMNS`` written with ``str`` and
    joined by tabs, ending in a newline. Every embedding and feature file records it, so a
    probe can check that all of them hold the same samples in the same order.
    """
    digest = hashlib.sha256()
    columns = [sites[column].astype(str).tolist() for column in HASH_COLUMNS]
    for values in zip(*columns):
        digest.update(("\t".join(values) + "\n").encode())
    return digest.hexdigest()


def _rbp_frames(
    loaded: Mapping[str, Any], rbp: str, data: Mapping[str, Any]
) -> tuple[dict[str, pd.DataFrame], dict[str, int]]:
    """One RBP's checked windows of the configured cell line and replicate, per split."""
    frames, rows_in_file = {}, {}
    for split, sequence_set in loaded.items():
        rows = sequence_set.sites[sequence_set.sites["RBP"] == rbp]
        rows_in_file[split] = len(rows)
        rows = rows[
            (rows["cell_line"] == data["cell_line"]) & (rows["replicate"] == data["replicate"])
        ].reset_index(drop=True)
        checks = check_rows(rows, split, data["cell_line"], data["replicate"], data["length"])
        require_checks({f"{rbp} {split}: {name}": passed for name, passed in checks.items()})
        frames[split] = rows
    return frames, rows_in_file


def build_site_table(cfg: Mapping[str, Any]) -> SiteTable:
    """Draw the RBPs, read and check their windows, remove, measure, and assemble the table.

    Parameters
    ----------
    cfg : dict
        :func:`src.probing.config.load_config`.

    Returns
    -------
    SiteTable

    Raises
    ------
    ValueError
        If a run-level check, a row check, the source check or gene disjointness fails.
    """
    paths, data = cfg["paths"], cfg["data"]
    splits = list(data["splits"])
    reports = {split: Path(paths[f"{split}_report"]) for split in splits}
    summaries = {split: read_report_csv(reports[split] / "summary.csv") for split in splits}
    configs = {
        split: yaml.safe_load((reports[split] / "config.yaml").read_text()) for split in splits
    }
    checks = compare_configs(configs, data["length"])
    require_checks(checks)

    eligible = eligible_rbps(summaries, data["cell_line"], data["replicate"])
    drawn = draw_rbps(eligible, cfg["selection"]["n_rbps"], cfg["selection"]["seed"])
    rbps = sorted(drawn)
    selection = {
        "method": SELECTION_METHOD,
        "seed": cfg["selection"]["seed"],
        "n": cfg["selection"]["n_rbps"],
        "numpy": np.__version__,
        "cell_line": data["cell_line"],
        "replicate": data["replicate"],
        "eligible": eligible,
        "drawn_order": drawn,
        "selected": rbps,
    }

    loaded = {
        split: load_sequence_set(paths[f"{split}_windows"], reports[split], rbps=rbps)
        for split in splits
    }
    sources = pd.concat(
        [
            check_sources(
                summaries[split],
                loaded[split].sources,
                rbps,
                data["cell_line"],
                data["replicate"],
                paths["clip_dir"],
            ).assign(split=split)
            for split in splits
        ],
        ignore_index=True,
    )
    for column in ("in_clip_dir", "size_ok", "sha256_ok"):
        checks[f"source files: {column} for all"] = bool(sources[column].all())
    require_checks(checks)

    inputs = {}
    for split in splits:
        for name in ("summary.csv", "sources.csv", "config.yaml"):
            inputs[str(reports[split] / name)] = sha256_file(reports[split] / name)
        for rbp in rbps:
            inputs[str(loaded[split].files[rbp])] = sha256_file(loaded[split].files[rbp])

    limits = cfg["balance"]
    parts, report, balance_rows, overlap_rows, flagged = [], [], [], [], []
    for rbp in rbps:
        frames, rows_in_file = _rbp_frames(loaded, rbp, data)
        overlaps = gene_overlaps(frames)
        overlap_rows.append({"rbp": rbp, **overlaps})
        if any(overlaps.values()):
            raise ValueError(f"{rbp}: splits share genes {overlaps}")
        kept = {
            split: frame[in_alphabet(frame["seq"], cfg["filters"]["alphabet"])]
            for split, frame in frames.items()
        }
        duplicates = cross_split_duplicates(kept)
        if not pd.concat([kept[split]["site_id"] for split in splits]).is_unique:
            raise ValueError(f"{rbp}: a site_id occurs in more than one split")
        for split in splits:
            frame, final, repeated = frames[split], kept[split], duplicates[split]
            seq_counts = final["seq"].map(final["seq"].value_counts())
            labels_per_seq = final.groupby("seq")["label"].transform("nunique")
            report.append(
                {
                    "rbp": rbp,
                    "split": split,
                    "window_file": str(loaded[split].files[rbp]),
                    "rows_in_file": rows_in_file[split],
                    "rows_selected": len(frame),
                    "dropped_alphabet": len(frame) - len(final),
                    "kept": len(final),
                    "positives": int(final["label"].sum()),
                    "negatives": int(len(final) - final["label"].sum()),
                    "shifted_windows": int(
                        (final["clip_index"] != (data["length"] - 1) // 2).sum()
                    ),
                    "identical_windows_rows": int((seq_counts > 1).sum()),
                    "identical_windows_conflicting_rows": int((labels_per_seq > 1).sum()),
                    "genes": final["gene_id"].nunique(),
                    "dup_in_earlier_split": int(repeated["in_earlier"].sum()),
                    "dup_in_earlier_split_positives": int(
                        final.loc[repeated["in_earlier"], "label"].sum()
                    ),
                    f"dup_in_{splits[0]}": int(repeated["in_first"].sum()),
                    f"dup_in_{splits[0]}_same_label": int(repeated["same_label_in_first"].sum()),
                }
            )
            before, after = balance(frame), balance(final)
            flag = disrupted(
                before, after, limits["share_range"], limits["max_unbalanced_increase"]
            )
            if flag:
                flagged.append(f"{rbp} {split}")
            balance_rows.append({"rbp": rbp, "split": split, "stage": "before", **before})
            balance_rows.append(
                {"rbp": rbp, "split": split, "stage": "after", **after, "disrupted": flag}
            )
            parts.append(final)

    sites = pd.concat(parts, ignore_index=True)
    return SiteTable(
        sites=sites,
        report=pd.DataFrame(report),
        balance=pd.DataFrame(balance_rows),
        sources=sources,
        overlaps=pd.DataFrame(overlap_rows),
        selection=selection,
        checks=checks,
        inputs=inputs,
        table_hash=table_hash(sites),
        disrupted=flagged,
    )


def _git_state() -> dict[str, Any]:
    """Commit of the repository and whether ``src/probing/`` differs from it."""

    def git(*args: str) -> str:
        result = subprocess.run(
            ["git", "-C", str(REPO), *args], capture_output=True, text=True, check=False
        )
        return result.stdout.strip()

    return {
        "commit": git("rev-parse", "HEAD") or None,
        "linear_probing_changed": bool(
            git("status", "--porcelain", "--", "src/probing", "conf/probing")
        ),
    }


def write_site_table(
    table: SiteTable, cfg: Mapping[str, Any], out_dir: str | Path, overwrite: bool = False
) -> Path:
    """Write the site table and its records to ``out_dir``, all at once.

    The files are written to a staging folder beside ``out_dir`` and moved in together, so
    ``out_dir`` is either complete or absent.

    Files: ``sites.parquet`` (all columns), ``sites.csv.gz`` (``CSV_COLUMNS``, for
    environments without pyarrow), ``sites_report.csv``, ``sites_balance.csv``,
    ``sources.csv``, ``gene_overlaps.csv``, ``selection.json``, ``selected_rbps.txt`` (the
    selected RBPs, one per line, in table order) and ``manifest.json``.

    Parameters
    ----------
    table : SiteTable
    cfg : dict
        The config, recorded in the manifest.
    out_dir : str or Path
    overwrite : bool, default False
        Replace an existing ``out_dir``; otherwise an existing one is an error.

    Returns
    -------
    Path
        ``out_dir``.
    """
    out_dir = Path(out_dir)
    if out_dir.exists() and not overwrite:
        raise FileExistsError(f"{out_dir} exists; pass overwrite=True to replace it")
    out_dir.parent.mkdir(parents=True, exist_ok=True)
    staging = out_dir.with_name(f".{out_dir.name}.staging-{os.getpid()}")
    staging.mkdir()
    try:
        table.sites.to_parquet(staging / "sites.parquet", index=False)
        table.sites[CSV_COLUMNS].to_csv(staging / "sites.csv.gz", index=False)
        table.report.to_csv(staging / "sites_report.csv", index=False)
        table.balance.to_csv(staging / "sites_balance.csv", index=False)
        table.sources.to_csv(staging / "sources.csv", index=False)
        table.overlaps.to_csv(staging / "gene_overlaps.csv", index=False)
        (staging / "selection.json").write_text(json.dumps(table.selection, indent=2) + "\n")
        (staging / "selected_rbps.txt").write_text("\n".join(table.selection["selected"]) + "\n")
        manifest = {
            "created": datetime.now().astimezone().isoformat(timespec="seconds"),
            **_git_state(),
            "table_hash": table.table_hash,
            "hash_columns": HASH_COLUMNS,
            "sites": len(table.sites),
            "sites_per_split": table.sites["split"].value_counts().to_dict(),
            "rbps": table.selection["selected"],
            "disrupted": table.disrupted,
            "checks": table.checks,
            "inputs": table.inputs,
            "config": dict(cfg),
            "versions": {"pandas": pd.__version__, "numpy": np.__version__},
        }
        (staging / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        if out_dir.exists():
            shutil.rmtree(out_dir)
        staging.rename(out_dir)
    except BaseException:
        shutil.rmtree(staging, ignore_errors=True)
        raise
    return out_dir
