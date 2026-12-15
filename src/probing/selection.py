"""Step 1: draw the RBPs and check their splits (``results/probing/selection.yaml``).

Candidates are the RBPs with a dataset folder of the configured cell line,
``<clip_dir>/<protocol>_<cell_line>/<RBP>/``. An RBP is eligible when, for every split, both
its rbpkit split file (``rep<N>_<split>.parquet``, one row per gene with lists of sites) and its
201-nt windows (rows of the cell line and replicate) exist and hold at least ``min_positives``
positives and ``min_negatives`` negatives. The eligible names are sorted and 15 are drawn with
``numpy.random.default_rng(42)`` without replacement (:func:`src.probing.sites.draw_rbps`).

For every candidate the module counts genes, positives and negatives per split in both sources
and compares the rbpkit counts with the split's ``rep<N>_report.json``. Per pair of splits it
counts:

- gene ids shared by the two splits, with and without the version suffix, in both sources
  (all genes of the rbpkit split, with or without sites; must be 0);
- pairs of genes with sites whose intervals overlap on the same or on the opposite strand;
- windows of the later split centred on the same position as a window of the earlier split,
  or close enough that the two windows share sequence (fewer than ``length`` nt apart);
- rbpkit's homology count: genes of val and test with a homologue in train.

Only the gene-id count is a pass/fail check. The others measure how far the gene-level split
lets sequence cross between splits.
"""

from __future__ import annotations

import json
import os
import re
import subprocess
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import yaml

from src.probing.sites import SELECTION_METHOD, draw_rbps

SELECTION_CONFIG_FILE = Path(__file__).resolve().parents[2] / "conf" / "probing" / "selection.yaml"
REPO = Path(__file__).resolve().parents[2]
RBPKIT_COLUMNS = ["gene_id", "is_crosslinked", "full_coordinates"]
WINDOW_COLUMNS = [
    "gene_id",
    "label",
    "cell_line",
    "replicate",
    "chrom_col",
    "start_col",
    "strand_col",
]
VERSION = re.compile(r"\.\d+")


@dataclass
class Selection:
    """The draw and the per-split tables of step 1.

    Attributes
    ----------
    counts : pandas.DataFrame
        One row per candidate RBP and split: genes, positives and negatives in the rbpkit file
        (``rbpkit_*``) and in the windows (``window_*``), agreement with rbpkit's report,
        ``split_ok`` and the RBP-level ``eligible``, ``selected`` and ``draw_rank``.
    overlaps : pandas.DataFrame
        One row per candidate RBP and pair of splits (earlier, later): see :func:`pair_checks`.
    selection : dict
        Seed, method, criteria, eligible RBPs, draw order and the selected RBPs (sorted).
    checks : dict of str to bool
        Pass/fail checks on the selected RBPs.
    inputs : list of dict
        Path, size and modification time of every file read.
    """

    counts: pd.DataFrame
    overlaps: pd.DataFrame
    selection: dict[str, Any]
    checks: dict[str, bool]
    inputs: list[dict[str, Any]]


def load_selection_config(path: str | Path = SELECTION_CONFIG_FILE) -> dict[str, Any]:
    """Read step 1's settings.

    Parameters
    ----------
    path : str or Path, default ``results/probing/selection.yaml``

    Returns
    -------
    dict
    """
    with open(path, encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def rbpkit_file(dataset_dir: str | Path, rbp: str, replicate: int, split: str) -> Path:
    """Path of one rbpkit split file."""
    return Path(dataset_dir) / rbp / f"rep{replicate}_{split}.parquet"


def window_file(window_dir: str | Path, rbp: str, split: str) -> Path:
    """Path of one RBP's windows of one split (all cell lines and replicates)."""
    return Path(window_dir) / rbp / f"{split}.parquet"


def candidate_rbps(dataset_dir: str | Path) -> list[str]:
    """RBPs with a folder in the dataset directory, sorted by name."""
    return sorted(entry.name for entry in Path(dataset_dir).iterdir() if entry.is_dir())


def count_sites(genes: pd.DataFrame) -> dict[str, int]:
    """Genes and sites of one rbpkit split.

    Parameters
    ----------
    genes : pandas.DataFrame
        rbpkit rows: ``gene_id`` and ``is_crosslinked`` (a list of bools per row). rbpkit
        writes each gene twice, one row with its positives and one with its negatives, so
        genes are counted by distinct ``gene_id``.

    Returns
    -------
    dict of str to int
        ``rows``, ``genes`` (distinct ids), ``genes_with_sites`` (distinct ids with at least
        one site), ``positives``, ``negatives``.
    """
    lengths = genes["is_crosslinked"].map(len)
    flags = genes["is_crosslinked"][lengths > 0]
    values = np.concatenate([np.asarray(v, dtype=bool) for v in flags]) if len(flags) else []
    positives = int(np.sum(values))
    return {
        "rows": len(genes),
        "genes": int(genes["gene_id"].nunique()),
        "genes_with_sites": int(genes.loc[lengths > 0, "gene_id"].nunique()),
        "positives": positives,
        "negatives": int(len(values) - positives),
    }


def count_windows(windows: pd.DataFrame) -> dict[str, int]:
    """Genes, positives and negatives of one split's windows (``label`` 1 or 0)."""
    positives = int((windows["label"] == 1).sum())
    return {
        "genes": int(windows["gene_id"].nunique()),
        "positives": positives,
        "negatives": int((windows["label"] == 0).sum()),
    }


def split_ok(row: Mapping[str, Any], min_positives: int, min_negatives: int) -> bool:
    """Whether a split meets the criterion in both sources (missing counts fail)."""
    for source in ("rbpkit", "window"):
        if not row[f"{source}_file_exists"]:
            return False
        if not (
            row[f"{source}_positives"] >= min_positives
            and row[f"{source}_negatives"] >= min_negatives
        ):
            return False
    return True


def eligible_rbps(counts: pd.DataFrame, splits: Sequence[str]) -> list[str]:
    """RBPs whose every split passes :func:`split_ok`, sorted by name.

    Parameters
    ----------
    counts : pandas.DataFrame
        Columns ``RBP``, ``split``, ``split_ok``.
    splits : sequence of str
        The splits that must all be present and pass.

    Returns
    -------
    list of str
    """
    passed = counts[counts["split_ok"]].groupby("RBP")["split"].agg(set)
    return sorted(rbp for rbp, have in passed.items() if set(splits) <= have)


def strip_version(gene_ids: Iterable[str]) -> set[str]:
    """Gene ids without their ``.N`` version, e.g. ``ENSG00000131591.18`` -> ``ENSG00000131591``."""
    return {VERSION.sub("", gene_id, count=1) for gene_id in gene_ids}


def shared_gene_ids(first: Iterable[str], second: Iterable[str], versioned: bool = True) -> int:
    """Number of gene ids in both collections (as given, or without versions)."""
    a, b = (set(first), set(second)) if versioned else (strip_version(first), strip_version(second))
    return len(a & b)


def parse_coordinates(full_coordinates: pd.Series) -> pd.DataFrame:
    """Split ``chrom:start:end:strand`` strings (half-open, as rbpkit writes them).

    Returns
    -------
    pandas.DataFrame
        Columns ``chrom``, ``start``, ``end`` (int64), ``strand``, on the input's index.
    """
    parts = full_coordinates.str.rsplit(":", n=3, expand=True)
    parts.columns = ["chrom", "start", "end", "strand"]
    return parts.astype({"start": "int64", "end": "int64"})


def overlapping_gene_pairs(first: pd.DataFrame, second: pd.DataFrame) -> dict[str, int]:
    """Pairs of genes, one from each split, whose intervals overlap.

    Parameters
    ----------
    first, second : pandas.DataFrame
        Gene intervals: ``chrom``, ``start``, ``end`` (half-open), ``strand``.

    Returns
    -------
    dict of str to int
        ``same_strand`` and ``opposite_strand`` pair counts, and ``genes_same_strand``: genes
        of ``second`` that overlap a gene of ``first`` on the same strand.
    """
    same = opposite = 0
    second_hit = 0
    for chrom, left in first.groupby("chrom", sort=False):
        right = second[second["chrom"] == chrom]
        if right.empty:
            continue
        hit = (left["start"].to_numpy()[:, None] < right["end"].to_numpy()[None, :]) & (
            right["start"].to_numpy()[None, :] < left["end"].to_numpy()[:, None]
        )
        strand = left["strand"].to_numpy()[:, None] == right["strand"].to_numpy()[None, :]
        same += int((hit & strand).sum())
        opposite += int((hit & ~strand).sum())
        second_hit += int((hit & strand).any(axis=0).sum())
    return {"same_strand": same, "opposite_strand": opposite, "genes_same_strand": second_hit}


def nearby_sites(first: pd.DataFrame, second: pd.DataFrame, length: int) -> dict[str, int]:
    """Windows of ``second`` at, or near, a window of ``first`` on the same strand.

    Parameters
    ----------
    first, second : pandas.DataFrame
        Windows: ``chrom_col``, ``start_col`` (the site), ``strand_col``; ``second`` also
        ``label``.
    length : int
        Window length. Two windows centred on sites ``d`` nt apart share ``length - d`` nt, so
        they overlap when ``d < length``.

    Returns
    -------
    dict of str to int
        ``same_position`` and ``same_position_positives``: windows of ``second`` centred on a
        site of ``first``; ``shared_sequence`` and ``shared_sequence_positives``: windows of
        ``second`` that overlap a window of ``first``.
    """
    distance = np.full(len(second), np.iinfo(np.int64).max, dtype=np.int64)
    keys = ["chrom_col", "strand_col"]
    reference = {key: frame["start_col"].to_numpy() for key, frame in first.groupby(keys)}
    for key, rows in second.groupby(keys).indices.items():
        sites = reference.get(key)
        if sites is None:
            continue
        sites = np.sort(sites)
        query = second["start_col"].to_numpy()[rows]
        right = np.searchsorted(sites, query).clip(0, len(sites) - 1)
        left = (right - 1).clip(0, len(sites) - 1)
        distance[rows] = np.minimum(np.abs(sites[right] - query), np.abs(sites[left] - query))
    positive = second["label"].to_numpy() == 1
    same, near = distance == 0, distance < length
    return {
        "same_position": int(same.sum()),
        "same_position_positives": int((same & positive).sum()),
        "shared_sequence": int(near.sum()),
        "shared_sequence_positives": int((near & positive).sum()),
    }


def pair_checks(
    genes: Mapping[str, pd.DataFrame],
    windows: Mapping[str, pd.DataFrame],
    report: Mapping[str, Any] | None,
    splits: Sequence[str],
    length: int,
) -> list[dict[str, Any]]:
    """The overlap counts of one RBP, for every pair of splits in split order.

    Parameters
    ----------
    genes : mapping of str to pandas.DataFrame
        rbpkit genes per split, once each: ``gene_id``, the columns of
        :func:`parse_coordinates` and ``has_sites``. Shared ids are counted over all genes of
        the split, overlapping intervals over the genes with sites.
    windows : mapping of str to pandas.DataFrame
        Windows per split (cell line and replicate only): ``gene_id``, ``label``,
        ``chrom_col``, ``start_col``, ``strand_col``.
    report : dict or None
        rbpkit's ``rep<N>_report.json``, for ``split_leakage`` (homologues in train).
    splits : sequence of str
        Split order; the first is the training split.
    length : int
        Window length.

    Returns
    -------
    list of dict
        One per pair (``earlier``, ``later``): ``rbpkit_shared_genes``,
        ``rbpkit_shared_genes_unversioned``, ``window_shared_genes``,
        ``window_shared_genes_unversioned``, ``gene_pairs_same_strand``,
        ``gene_pairs_opposite_strand``, ``later_genes_overlapping_same_strand``, the counts of
        :func:`nearby_sites` (prefixed ``later_windows_``), ``later_windows``, and
        ``later_genes_with_homolog_in_train`` / ``later_genes_of`` when ``earlier`` is the
        training split.
    """
    leakage = (report or {}).get("split_leakage", {}).get("genes_with_homolog_in_train", {})
    rows = []
    for i, earlier in enumerate(splits):
        for later in splits[i + 1 :]:
            row: dict[str, Any] = {"earlier": earlier, "later": later}
            if earlier in genes and later in genes:
                a, b = genes[earlier]["gene_id"], genes[later]["gene_id"]
                row["rbpkit_shared_genes"] = shared_gene_ids(a, b)
                row["rbpkit_shared_genes_unversioned"] = shared_gene_ids(a, b, versioned=False)
                pairs = overlapping_gene_pairs(
                    genes[earlier][genes[earlier]["has_sites"]],
                    genes[later][genes[later]["has_sites"]],
                )
                row["gene_pairs_same_strand"] = pairs["same_strand"]
                row["gene_pairs_opposite_strand"] = pairs["opposite_strand"]
                row["later_genes_overlapping_same_strand"] = pairs["genes_same_strand"]
            if earlier in windows and later in windows:
                a, b = windows[earlier]["gene_id"], windows[later]["gene_id"]
                row["window_shared_genes"] = shared_gene_ids(a, b)
                row["window_shared_genes_unversioned"] = shared_gene_ids(a, b, versioned=False)
                row["later_windows"] = len(windows[later])
                near = nearby_sites(windows[earlier], windows[later], length)
                row.update({f"later_windows_{key}": value for key, value in near.items()})
            if earlier == splits[0] and later in leakage:
                row["later_genes_with_homolog_in_train"] = leakage[later]["n"]
                row["later_genes_of"] = leakage[later]["of"]
            rows.append(row)
    return rows


def _file_record(path: Path) -> dict[str, Any]:
    """Path, size and modification time of an input file."""
    stat = path.stat()
    mtime = datetime.fromtimestamp(stat.st_mtime).isoformat(timespec="seconds")
    return {"path": str(path), "size_bytes": stat.st_size, "mtime": mtime}


def scan_rbp(
    rbp: str, cfg: Mapping[str, Any], sel: Mapping[str, Any]
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]]]:
    """Counts, overlap checks and input records of one candidate RBP.

    Parameters
    ----------
    rbp : str
    cfg : dict
        :func:`src.probing.config.load_config`.
    sel : dict
        :func:`load_selection_config`.

    Returns
    -------
    counts : list of dict
        One per split (see :class:`Selection`), without the RBP-level columns.
    overlaps : list of dict
        :func:`pair_checks`, each with ``RBP``.
    inputs : list of dict
        The files read.
    """
    paths, data = cfg["paths"], cfg["data"]
    cell_line, replicate, splits = data["cell_line"], data["replicate"], list(data["splits"])
    dataset_dir = Path(paths["clip_dir"]) / f"{sel['protocol']}_{cell_line}"
    report_path = dataset_dir / rbp / f"rep{replicate}_report.json"
    report = json.loads(report_path.read_text()) if report_path.exists() else None
    inputs = [_file_record(report_path)] if report is not None else []

    counts, genes, windows = [], {}, {}
    for split in splits:
        row: dict[str, Any] = {"RBP": rbp, "split": split}
        source = rbpkit_file(dataset_dir, rbp, replicate, split)
        row["rbpkit_file_exists"] = source.exists()
        if source.exists():
            frame = pq.read_table(source, columns=RBPKIT_COLUMNS).to_pandas()
            row.update({f"rbpkit_{k}": v for k, v in count_sites(frame).items()})
            # Each gene once (rbpkit has a row for each class), marked if it has sites.
            has_sites = frame["is_crosslinked"].map(len) > 0
            with_sites = set(frame.loc[has_sites, "gene_id"])
            unique = frame.drop_duplicates("gene_id").reset_index(drop=True)
            genes[split] = pd.concat(
                [unique[["gene_id"]], parse_coordinates(unique["full_coordinates"])], axis=1
            ).assign(has_sites=unique["gene_id"].isin(with_sites))
            inputs.append(_file_record(source))
            recorded = (report or {}).get("splits", {}).get(split)
            if recorded is not None:
                row["matches_report"] = (
                    recorded["n_genes"] == row["rbpkit_genes"]
                    and recorded["n_positives"] == row["rbpkit_positives"]
                    and recorded["n_negatives"] == row["rbpkit_negatives"]
                )
        target = window_file(paths[f"{split}_windows"], rbp, split)
        row["window_file_exists"] = target.exists()
        if target.exists():
            frame = pq.read_table(target, columns=WINDOW_COLUMNS).to_pandas()
            frame = frame[(frame["cell_line"] == cell_line) & (frame["replicate"] == replicate)]
            frame = frame.reset_index(drop=True)
            row.update({f"window_{k}": v for k, v in count_windows(frame).items()})
            total = row["window_positives"] + row["window_negatives"]
            row["window_positive_share"] = row["window_positives"] / total if total else np.nan
            windows[split] = frame
            inputs.append(_file_record(target))
        row["split_ok"] = split_ok(row, sel["min_positives"], sel["min_negatives"])
        counts.append(row)

    overlaps = [
        {"RBP": rbp, **pair} for pair in pair_checks(genes, windows, report, splits, data["length"])
    ]
    return counts, overlaps, inputs


def run_selection(cfg: Mapping[str, Any], sel: Mapping[str, Any]) -> Selection:
    """Scan every candidate RBP, draw the selection and run the checks.

    Parameters
    ----------
    cfg : dict
        :func:`src.probing.config.load_config`.
    sel : dict
        :func:`load_selection_config`.

    Returns
    -------
    Selection
    """
    data, n, seed = cfg["data"], cfg["selection"]["n_rbps"], cfg["selection"]["seed"]
    splits = list(data["splits"])
    dataset_dir = Path(cfg["paths"]["clip_dir"]) / f"{sel['protocol']}_{data['cell_line']}"
    count_rows, overlap_rows, inputs = [], [], []
    for rbp in candidate_rbps(dataset_dir):
        counts, overlaps, files = scan_rbp(rbp, cfg, sel)
        count_rows += counts
        overlap_rows += overlaps
        inputs += files
    counts = pd.DataFrame(count_rows)
    overlaps = pd.DataFrame(overlap_rows)

    eligible = eligible_rbps(counts, splits)
    drawn = draw_rbps(eligible, n, seed)
    selected = sorted(drawn)
    rank = {rbp: i + 1 for i, rbp in enumerate(drawn)}
    counts["eligible"] = counts["RBP"].isin(eligible)
    counts["selected"] = counts["RBP"].isin(selected)
    counts["draw_rank"] = counts["RBP"].map(rank).astype("Int64")
    overlaps["selected"] = overlaps["RBP"].isin(selected)

    chosen = counts[counts["selected"]]
    chosen_pairs = overlaps[overlaps["selected"]]
    gene_columns = [
        "rbpkit_shared_genes",
        "rbpkit_shared_genes_unversioned",
        "window_shared_genes",
        "window_shared_genes_unversioned",
    ]
    checks = {
        "selected: every split has positives and negatives in both sources": bool(
            chosen["split_ok"].all() and len(chosen) == n * len(splits)
        ),
        "selected: rbpkit counts equal rbpkit's report": bool(
            "matches_report" in chosen and chosen["matches_report"].eq(True).all()
        ),
        "selected: no gene id shared by two splits": bool(
            chosen_pairs[gene_columns].notna().all().all()
            and (chosen_pairs[gene_columns] == 0).all().all()
        ),
    }
    selection = {
        "method": SELECTION_METHOD,
        "seed": seed,
        "n": n,
        "numpy": np.__version__,
        "protocol": sel["protocol"],
        "cell_line": data["cell_line"],
        "replicate": data["replicate"],
        "splits": splits,
        "criterion": (
            f"every split has >= {sel['min_positives']} positives and >= "
            f"{sel['min_negatives']} negatives in the rbpkit file and in the windows"
        ),
        "candidates": sorted(counts["RBP"].unique().tolist()),
        "eligible": eligible,
        "drawn_order": drawn,
        "selected": selected,
    }
    return Selection(counts, overlaps, selection, checks, inputs)


def _git_state() -> dict[str, Any]:
    """Commit and whether ``src/probing/`` has changes (None outside a git checkout)."""
    try:
        commit = subprocess.run(
            ["git", "-C", str(REPO), "rev-parse", "HEAD"],
            check=False,
            capture_output=True,
            text=True,
        ).stdout.strip()
        status = subprocess.run(
            ["git", "-C", str(REPO), "status", "--porcelain", "--", "src/probing", "conf/probing"],
            check=False,
            capture_output=True,
            text=True,
        ).stdout.strip()
    except OSError:
        return {"commit": None, "linear_probing_changed": None}
    return {"commit": commit or None, "linear_probing_changed": bool(status)}


def write_selection(
    result: Selection,
    cfg: Mapping[str, Any],
    sel: Mapping[str, Any],
    repo: str | Path = REPO,
    overwrite: bool = False,
) -> dict[str, Path]:
    """Write the selection and the tables.

    Parameters
    ----------
    result : Selection
    cfg, sel : dict
        The configs it was made with (recorded in ``selection.json``).
    repo : str or Path, default the repository root
        Base of the relative output paths in ``sel``.
    overwrite : bool, default False
        Replace existing outputs.

    Returns
    -------
    dict of str to Path
        ``selected`` (``selected_rbps.txt``, one RBP per line, sorted), ``selection``
        (``selection.json``), ``counts`` (``split_counts.csv``), ``overlaps``
        (``split_overlaps.csv``).

    Raises
    ------
    FileExistsError
        If an output exists and ``overwrite`` is False.
    """
    out_dir = Path(repo) / sel["output_dir"]
    files = {
        "selected": Path(repo) / sel["selected_file"],
        "selection": out_dir / "selection.json",
        "counts": out_dir / "split_counts.csv",
        "overlaps": out_dir / "split_overlaps.csv",
    }
    existing = [str(path) for path in files.values() if path.exists()]
    if existing and not overwrite:
        raise FileExistsError(f"outputs exist (use overwrite): {existing}")
    out_dir.mkdir(parents=True, exist_ok=True)

    files["selected"].write_text("\n".join(result.selection["selected"]) + "\n")
    result.counts.to_csv(files["counts"], index=False)
    result.overlaps.to_csv(files["overlaps"], index=False)
    record = {
        **result.selection,
        "checks": result.checks,
        "created": datetime.now().isoformat(timespec="seconds"),
        "user": os.environ.get("USER"),
        "git": _git_state(),
        "config": {"shared": dict(cfg), "step": dict(sel)},
        "inputs": result.inputs,
    }
    files["selection"].write_text(json.dumps(record, indent=2, default=str) + "\n")
    return files
