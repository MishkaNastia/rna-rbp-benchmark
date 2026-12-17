"""Stage 1 of the failure-mode analysis: the scores of every CORAL run on the same sites.

A *run* is one arm of ``unify.arms`` (a CORAL variant) scored on the prepared windows of one
length; its id is ``"<arm>_l<length>"``, e.g. ``frozen_rna_fm_l1001``. Everything is joined by
``site_id`` (:mod:`src.data.identifiers`: a hash of the observation, not of its window), never by
row order.

Per RBP (:func:`unify_rbp`, one array task each), into ``<paths.failure_analysis_dir>/unify/
rbps/<RBP>/``:

- **sites**: the union of the sites of the prepared sets of ``unify.lengths``, one row each.
  Their label, region and centre base (``seq[clip_index]``) must agree across lengths.
- **windows**: one row per site and prepared length: ``clip_index``, whether the window was
  shifted inwards at a gene end (``shifted``), and its count of ``N`` (``n_bases``: assembly
  gaps, which a tokenizer may refuse).
- **predictions**: one row per run and site it scored: probability of class 1, margin (logit 1
  minus logit 0; for an arm that saved only the probability, ``log(p / (1 - p))``, the same
  number), prediction, and whether the score is ``valid``.
- each site's **status** in each run, the column ``status_<run>`` of sites: the first of

  ``not_prepared``       the site is not in the prepared set of the run's length;
  ``missing``            the run did not score it;
  ``label_mismatch``     the run's label (or ``is_crosslinked``) differs from the prepared one;
  ``sequence_mismatch``  the run's window differs from the prepared one;
  ``metadata_mismatch``  a site column the run saved (gene, coordinates, region, cell line,
                         replicate, split, window position) differs;
  ``nonfinite``          the probability or margin is not finite, or the probability is
                         outside [0, 1];

  else ``valid``.
- **match cells**: rbpkit drew negatives per cell (cell line, RBP, replicate, gene, region,
  centre base), as many as the cell has positives, not per positive (rbpkit ``kit.py``), so no
  positive has a negative of its own. ``match_cell`` names a site's cell; a balanced cell of two
  sites is the only unambiguous pair (``unambiguous_pair``).
- ``in_<subset>``: the site is valid in every run of ``unify.subsets.<subset>``.

An RBP stops (:class:`UnifyError`) if a run's files are missing, a run or prepared set holds a
``site_id`` twice, or the prepared sets disagree; any other problem is a status, counted in
``coverage.csv``. A finished RBP (``complete.json``) is skipped while its settings and the size
and modification time of its input files are unchanged.

:func:`combine` concatenates the RBPs, adds gene names and types (``paths.gencode_gtf``) and
writes the tables, the run manifest (encoder, training set, checkpoint and its SHA-256, epoch,
validation metrics), coverage, checks, subsets, exclusions and ``report.md``. It stops if an
arm's RBPs were scored with different checkpoints or inputs, or a frozen arm's
``arguments.txt`` contradicts ``unify.arms.<arm>.training``. Runs without PyTorch.
"""

from __future__ import annotations

import gzip
import json
import logging
import multiprocessing
import os
import re
import shutil
import subprocess
from collections.abc import Iterable, Sequence
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pyarrow.dataset as ds
import pyarrow.parquet as pq
from omegaconf import DictConfig, OmegaConf

from src.data.pipeline import file_fingerprints

log = logging.getLogger(__name__)

#: Changes whenever the per-RBP outputs change, so finished RBPs of an older version are redone.
SCHEMA = "unify/v2"  # v2: windows.n_bases
#: Status of a site in a run, in order of precedence (the first that applies), then ``valid``.
STATUSES = (
    "valid",
    "not_prepared",
    "missing",
    "label_mismatch",
    "sequence_mismatch",
    "metadata_mismatch",
    "nonfinite",
)
#: Site columns of the prepared sets (one value per site, whatever the length).
SITE_COLUMNS = (
    "site_id",
    "gene_id",
    "pos_col",
    "chrom_col",
    "start_col",
    "end_col",
    "strand_col",
    "region_col",
    "RBP",
    "cell_line",
    "replicate",
    "split",
    "label",
)
#: Site columns that are not hashed into ``site_id``, so they are checked across lengths.
CROSS_LENGTH = ("label", "region_col", "centre_base")
#: Window columns of the prepared sets (one value per site and length).
WINDOW_COLUMNS = ("seq", "clip_index", "window", "length")
#: Columns compared between a run and the prepared set, where the run saved them.
CHECKED = (
    "gene_id",
    "pos_col",
    "chrom_col",
    "start_col",
    "end_col",
    "strand_col",
    "region_col",
    "RBP",
    "cell_line",
    "replicate",
    "split",
    "clip_index",
    "window",
    "length",
)
#: The cell rbpkit drew negatives in (match_per_gene_region and match_center_base).
CELL = ("cell_line", "RBP", "replicate", "gene_id", "region_col", "centre_base")
#: Run metadata that must be the same for every RBP of a run.
CONSTANT_METADATA = (
    "weights",
    "rna_encoder",
    "rna_backbone",
    "protein_encoder",
    "protein_embedding_cache",
    "window_length",
    "window_stride",
)
STEPS = ("all", "rbps", "combine")


class UnifyError(RuntimeError):
    """The inputs cannot be joined safely (duplicate ids, missing files, inconsistent sets)."""


@dataclass(frozen=True)
class Run:
    """One arm scored on the prepared windows of one length."""

    arm: str
    length: int

    @property
    def id(self) -> str:
        """``"<arm>_l<length>"``."""
        return f"{self.arm}_l{self.length}"


# ---------------------------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------------------------


def runs(cfg: DictConfig) -> list[Run]:
    """Every run of ``unify.arms``, in config order.

    Parameters
    ----------
    cfg : DictConfig
        Config of the ``failure_analysis`` task.

    Returns
    -------
    list of Run
        One per arm and length.

    Raises
    ------
    ValueError
        If a run's length has no prepared set in ``unify.lengths``.
    """
    lengths = {int(length) for length in cfg.unify.lengths}
    found = []
    for arm, spec in cfg.unify.arms.items():
        for length in spec.lengths:
            if int(length) not in lengths:
                raise ValueError(f"arm {arm}: length {length} is not in unify.lengths")
            found.append(Run(str(arm), int(length)))
    return found


def subsets(cfg: DictConfig) -> dict[str, list[str]]:
    """The runs of each common evaluation subset (``unify.subsets``; null = every run).

    Parameters
    ----------
    cfg : DictConfig
        Config of the ``failure_analysis`` task.

    Returns
    -------
    dict of str to list of str
        Run ids per subset name.

    Raises
    ------
    ValueError
        If a subset names an unknown run, or its name cannot be a column name.
    """
    known = [run.id for run in runs(cfg)]
    resolved = {}
    for name, members in cfg.unify.subsets.items():
        if not re.fullmatch(r"[a-z][a-z0-9_]*", str(name)):
            raise ValueError(f"subset name {name!r}: use lower case, digits and _")
        members = known if members is None else [str(member) for member in members]
        unknown = sorted(set(members) - set(known))
        if unknown:
            raise ValueError(f"subset {name}: unknown runs {unknown}; runs are {known}")
        resolved[str(name)] = members
    return resolved


def prepared_dir(cfg: DictConfig, length: int) -> Path:
    """``paths.rbp_sequences_dir`` of the prepared windows of ``length`` nt.

    Parameters
    ----------
    cfg : DictConfig
        Config of the ``failure_analysis`` task.
    length : int
        Window length in nt.

    Returns
    -------
    Path
        The folder of the per-RBP files of that length.
    """
    return Path(OmegaConf.merge(cfg, {"data": {"length": length}}).paths.rbp_sequences_dir)


def prepared_file(cfg: DictConfig, length: int, rbp: str) -> Path:
    """The prepared site file of one RBP and length (``<dir>/<RBP>/<split>.parquet``)."""
    return prepared_dir(cfg, length) / rbp / f"{cfg.data.split}.parquet"


def rbp_names(cfg: DictConfig) -> list[str]:
    """The RBPs of the prepared set at ``unify.lengths[0]``, sorted (``rbp_index`` counts these).

    Parameters
    ----------
    cfg : DictConfig
        Config of the ``failure_analysis`` task.

    Returns
    -------
    list of str
        RBP folder names that hold a ``<split>.parquet``.
    """
    folder = prepared_dir(cfg, int(cfg.unify.lengths[0]))
    names = sorted(p.parent.name for p in folder.glob(f"*/{cfg.data.split}.parquet"))
    if not names:
        raise UnifyError(f"no prepared {cfg.data.split} files in {folder}")
    return names


def unify_dir(cfg: DictConfig) -> Path:
    """Output folder of this stage, ``<paths.failure_analysis_dir>/unify``."""
    return Path(cfg.paths.failure_analysis_dir) / "unify"


def _fill(template: str, **values: object) -> str:
    """Replace ``{name}`` placeholders without touching other braces."""
    for name, value in values.items():
        template = template.replace("{" + name + "}", str(value))
    return template


def run_files(cfg: DictConfig, run: Run, rbp: str) -> list[Path]:
    """The score files of one run and RBP (``unify.arms.<arm>.dir`` and ``files``)."""
    arm = cfg.unify.arms[run.arm]
    folder = Path(_fill(str(arm.dir), length=run.length))
    return sorted(folder.glob(_fill(str(arm.files), rbp=rbp)))


def run_metadata_file(cfg: DictConfig, run: Run, rbp: str) -> Path | None:
    """The run metadata of one RBP (``run_metadata``), or None if the arm names none."""
    arm = cfg.unify.arms[run.arm]
    if not arm.get("run_metadata"):
        return None
    return Path(_fill(str(arm.dir), length=run.length)) / _fill(str(arm.run_metadata), rbp=rbp)


#: Arm settings that decide the per-RBP outputs; the others (label, training, ...) only
#: describe the arm in the combined manifest, so changing them redoes no RBP.
RBP_ARM_KEYS = ("lengths", "dir", "files", "run_metadata", "probability", "margin", "prediction")


def rbp_settings(cfg: DictConfig) -> dict[str, Any]:
    """Everything in the config that decides the per-RBP outputs (compared on resume)."""
    arms = OmegaConf.to_container(cfg.unify.arms, resolve=True)
    return {
        "schema": SCHEMA,
        "split": str(cfg.data.split),
        "lengths": [int(length) for length in cfg.unify.lengths],
        "prepared_dirs": {str(L): str(prepared_dir(cfg, int(L))) for L in cfg.unify.lengths},
        "arms": {arm: {k: spec.get(k) for k in RBP_ARM_KEYS} for arm, spec in arms.items()},
        "subsets": subsets(cfg),
    }


def input_fingerprint(cfg: DictConfig, rbp: str) -> list[list[Any]]:
    """Path, size and modification time of every input file of one RBP (compared on resume).

    Parameters
    ----------
    cfg : DictConfig
        Config of the ``failure_analysis`` task.
    rbp : str
        RBP folder name.

    Returns
    -------
    list of [str, int, int]
        Sorted by path. Content hashes would mean reading the attention profiles too (about
        1.5 GB per RBP), so size and modification time stand in for them.
    """
    paths = [prepared_file(cfg, int(L), rbp) for L in cfg.unify.lengths]
    for run in runs(cfg):
        paths += run_files(cfg, run, rbp)
        metadata = run_metadata_file(cfg, run, rbp)
        if metadata is not None and metadata.exists():
            paths.append(metadata)
    rows = []
    for path in sorted(set(paths)):
        stat = path.stat()
        rows.append([str(path), stat.st_size, stat.st_mtime_ns])
    return rows


# ---------------------------------------------------------------------------------------------
# One RBP
# ---------------------------------------------------------------------------------------------


def logit(probability: np.ndarray) -> np.ndarray:
    """``log(p / (1 - p))`` in float64: the margin of a two-class softmax with probability p."""
    p = np.asarray(probability, dtype=np.float64)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.log(p) - np.log1p(-p)


def read_prepared(cfg: DictConfig, rbp: str) -> dict[int, pd.DataFrame]:
    """The prepared sites of one RBP at every length of ``unify.lengths``, indexed by site_id.

    Parameters
    ----------
    cfg : DictConfig
        Config of the ``failure_analysis`` task.
    rbp : str
        RBP folder name.

    Returns
    -------
    dict of int to pandas.DataFrame
        Site and window columns plus ``centre_base`` (``seq[clip_index]``) per length.

    Raises
    ------
    UnifyError
        If a file is missing, holds a site_id twice, or its labels differ from
        ``is_crosslinked``.
    """
    prepared = {}
    for length in (int(L) for L in cfg.unify.lengths):
        path = prepared_file(cfg, length, rbp)
        if not path.exists():
            raise UnifyError(f"{rbp}: no prepared set of length {length} ({path})")
        table = pd.read_parquet(path, columns=[*SITE_COLUMNS, *WINDOW_COLUMNS, "is_crosslinked"])
        if table["site_id"].duplicated().any():
            raise UnifyError(f"{path}: a site_id occurs twice")
        if (table["is_crosslinked"].astype(int) != table["label"]).any():
            raise UnifyError(f"{path}: label differs from is_crosslinked")
        if (table["length"] != length).any():
            raise UnifyError(f"{path}: windows of another length")
        table["centre_base"] = [
            seq[index] for seq, index in zip(table["seq"], table["clip_index"], strict=True)
        ]
        prepared[length] = table.drop(columns="is_crosslinked").set_index("site_id")
    return prepared


def build_sites(prepared: dict[int, pd.DataFrame]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """One row per site of any length, and one per site and length.

    Parameters
    ----------
    prepared : dict of int to pandas.DataFrame
        :func:`read_prepared`.

    Returns
    -------
    sites, windows
        ``sites``: :data:`SITE_COLUMNS` and ``centre_base``, from the first length that holds
        the site. ``windows``: ``site_id``, ``length``, ``clip_index``, ``window`` (the radius
        W), ``shifted`` (``clip_index != window``) and ``n_bases`` (count of ``N``).

    Raises
    ------
    UnifyError
        If a site's label, region or centre base differs between lengths.
    """
    columns = [c for c in SITE_COLUMNS if c != "site_id"] + ["centre_base"]
    stacked = pd.concat([table[columns] for table in prepared.values()])
    varying = stacked.groupby(level=0)[list(CROSS_LENGTH)].nunique()
    bad = varying.gt(1).any(axis=1)
    if bad.any():
        raise UnifyError(
            f"{int(bad.sum())} sites differ between lengths in {list(CROSS_LENGTH)}, e.g. "
            f"{list(varying.index[bad][:3])}"
        )
    sites = stacked[~stacked.index.duplicated(keep="first")].rename_axis("site_id").reset_index()
    windows = pd.concat(
        [
            pd.DataFrame(
                {
                    "site_id": table.index,
                    "length": np.int32(length),
                    "clip_index": table["clip_index"].to_numpy(np.int32),
                    "window": table["window"].to_numpy(np.int32),
                    "shifted": (table["clip_index"] != table["window"]).to_numpy(),
                    "n_bases": table["seq"].str.count("N").to_numpy(np.int16),
                }
            )
            for length, table in prepared.items()
        ],
        ignore_index=True,
    )
    return sites, windows


def read_run(cfg: DictConfig, run: Run, rbp: str) -> tuple[pd.DataFrame, dict[str, Any]]:
    """One run's scores of one RBP, with standard column names, and its run metadata.

    Parameters
    ----------
    cfg : DictConfig
        Config of the ``failure_analysis`` task.
    run : Run
        The run.
    rbp : str
        RBP folder name.

    Returns
    -------
    scores, metadata
        ``scores``: ``site_id``, ``probability``, ``margin``, ``prediction`` and whichever of
        ``label``, ``is_crosslinked``, ``seq`` and :data:`CHECKED` the files hold. A missing
        margin is ``log(p / (1 - p))`` and a missing probability ``1 / (1 + exp(-margin))``; a
        missing prediction is ``margin >= 0``. ``metadata``: the scalar entries of the run
        metadata file, plus ``files`` and which scores were ``derived``.

    Raises
    ------
    UnifyError
        If the run has no files for the RBP, or they lack ``site_id`` or a named score column.
    """
    arm = cfg.unify.arms[run.arm]
    files = run_files(cfg, run, rbp)
    if not files:
        raise UnifyError(f"{run.id}: no files for {rbp} ({arm.dir}, {arm.files})")
    names = set(pq.read_schema(files[0]).names)
    scores = {key: str(arm[key]) for key in ("probability", "margin", "prediction") if arm[key]}
    if "probability" not in scores and "margin" not in scores:
        raise UnifyError(f"arm {run.arm}: name a probability or a margin column")
    absent = sorted({"site_id", *scores.values()} - names)
    if absent:
        raise UnifyError(f"{run.id} {rbp}: columns {absent} not in {files[0]}")
    extra = [c for c in ("label", "is_crosslinked", "seq", *CHECKED) if c in names]
    table = (
        ds.dataset([str(path) for path in files], format="parquet")
        .to_table(columns=["site_id", *scores.values(), *extra])
        .to_pandas()
    )
    table = table.rename(columns={column: key for key, column in scores.items()})
    derived = []
    if "margin" not in scores:
        table["margin"] = logit(table["probability"].to_numpy())
        derived.append("margin")
    if "probability" not in scores:
        table["probability"] = 1.0 / (1.0 + np.exp(-table["margin"].to_numpy(np.float64)))
        derived.append("probability")
    if "prediction" not in scores:
        table["prediction"] = (table["margin"] >= 0).astype(np.int8)
        derived.append("prediction")
    metadata: dict[str, Any] = {}
    path = run_metadata_file(cfg, run, rbp)
    if path is not None and path.exists():
        found = json.loads(path.read_text(encoding="utf-8"))
        metadata = {k: v for k, v in found.items() if not isinstance(v, (list, dict))}
    metadata.update({"files": len(files), "derived": derived})
    return table, metadata


def run_status(
    sites: pd.DataFrame, prepared: pd.DataFrame, scores: pd.DataFrame
) -> tuple[pd.Series, pd.DataFrame, dict[str, Any]]:
    """Each site's status in one run, the run's scores of the prepared sites, and counts.

    Parameters
    ----------
    sites : pandas.DataFrame
        :func:`build_sites` ``sites`` (column ``site_id``).
    prepared : pandas.DataFrame
        The prepared set of the run's length, indexed by site_id (:func:`read_prepared`).
    scores : pandas.DataFrame
        :func:`read_run` ``scores``.

    Returns
    -------
    status, predictions, counts
        ``status``: one of :data:`STATUSES` per site of ``sites``, indexed by site_id.
        ``predictions``: ``site_id``, ``probability``, ``margin``, ``prediction``, ``valid`` and
        ``rule_mismatch`` (valid, but prediction is not ``margin >= 0``) for every scored site of
        the prepared set. ``counts``: ``extra`` (scored sites not in
        the prepared set), ``checked`` (columns compared), ``row_order_aligned`` (the files'
        row order equals the prepared set's, for information only) and
        ``prediction_rule_mismatch`` (valid sites whose prediction is not ``margin >= 0``).

    Raises
    ------
    UnifyError
        If the run holds a site_id twice.
    """
    if scores["site_id"].duplicated().any():
        raise UnifyError("a run holds a site_id twice")
    ids = pd.Index(sites["site_id"])
    status = pd.Series("valid", index=ids, dtype=object)
    status[~ids.isin(prepared.index)] = "not_prepared"
    indexed = scores.set_index("site_id")
    common = indexed.index[indexed.index.isin(prepared.index)]
    status[prepared.index.difference(indexed.index)] = "missing"
    run, ref = indexed.loc[common], prepared.loc[common]
    label_bad = np.zeros(len(common), dtype=bool)
    if "label" in run:
        label_bad |= run["label"].to_numpy() != ref["label"].to_numpy()
    if "is_crosslinked" in run:
        label_bad |= run["is_crosslinked"].astype(int).to_numpy() != ref["label"].to_numpy()
    seq_bad = np.zeros(len(common), dtype=bool)
    if "seq" in run:
        seq_bad = run["seq"].to_numpy() != ref["seq"].to_numpy()
    checked = [c for c in CHECKED if c in run and c in ref]
    meta_bad = np.zeros(len(common), dtype=bool)
    for column in checked:
        meta_bad |= run[column].to_numpy() != ref[column].to_numpy()
    probability = run["probability"].to_numpy(np.float64)
    margin = run["margin"].to_numpy(np.float64)
    nonfinite = (
        ~np.isfinite(probability) | ~np.isfinite(margin) | (probability < 0) | (probability > 1)
    )
    verdict = np.select(
        [label_bad, seq_bad, meta_bad, nonfinite],
        ["label_mismatch", "sequence_mismatch", "metadata_mismatch", "nonfinite"],
        default="valid",
    )
    status[common] = verdict
    valid = verdict == "valid"
    prediction = run["prediction"].to_numpy().astype(np.int8)
    rule_bad = valid & (prediction != (margin >= 0))
    predictions = pd.DataFrame(
        {
            "site_id": common,
            "probability": probability.astype(np.float32),
            "margin": margin.astype(np.float32),
            "prediction": prediction,
            "valid": valid,
            "rule_mismatch": rule_bad,
        }
    )
    shared = scores["site_id"][scores["site_id"].isin(prepared.index)]
    counts = {
        "extra": int((~indexed.index.isin(prepared.index)).sum()),
        "checked": ["label" if "label" in run else None, "seq" if "seq" in run else None] + checked,
        "row_order_aligned": bool(
            len(shared) == len(prepared) and (shared.to_numpy() == prepared.index.to_numpy()).all()
        ),
        "prediction_rule_mismatch": int(rule_bad.sum()),
    }
    counts["checked"] = [c for c in counts["checked"] if c]
    return status, predictions, counts


def match_cells(sites: pd.DataFrame) -> pd.DataFrame:
    """Add each site's rbpkit matching cell and the cell's composition.

    Parameters
    ----------
    sites : pandas.DataFrame
        Columns :data:`CELL` and ``label``.

    Returns
    -------
    pandas.DataFrame
        ``sites`` plus ``match_cell`` (``"cell_line|RBP|replicate|gene_id|region|base"``),
        ``match_cell_size``, ``match_cell_positives``, ``match_cell_balanced`` (as many
        positives as negatives) and ``unambiguous_pair`` (a balanced cell of two sites).
    """
    key = sites[CELL[0]].astype(str)
    for column in CELL[1:]:
        key = key + "|" + sites[column].astype(str)
    out = sites.assign(match_cell=key.to_numpy())
    grouped = out.groupby("match_cell")["label"]
    out["match_cell_size"] = grouped.transform("size").astype(np.int32)
    out["match_cell_positives"] = grouped.transform("sum").astype(np.int32)
    out["match_cell_balanced"] = 2 * out["match_cell_positives"] == out["match_cell_size"]
    out["unambiguous_pair"] = out["match_cell_balanced"] & (out["match_cell_size"] == 2)
    return out


def git_commit() -> str:
    """Short commit of the repository, ``+dirty`` if it has changes, or ``unknown``."""
    root = Path(__file__).resolve().parents[2]
    try:
        commit = subprocess.run(
            ["git", "rev-parse", "--short", "HEAD"],
            cwd=root,
            capture_output=True,
            text=True,
            check=True,
        ).stdout.strip()
        dirty = subprocess.run(
            ["git", "status", "--porcelain"],
            cwd=root,
            capture_output=True,
            text=True,
            check=True,
        ).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"
    return commit + ("+dirty" if dirty else "")


def unify_rbp(cfg: DictConfig, rbp: str, overwrite: bool = False) -> Path:
    """Join every run's scores of one RBP to its prepared sites and write the RBP's tables.

    Parameters
    ----------
    cfg : DictConfig
        Config of the ``failure_analysis`` task.
    rbp : str
        RBP folder name.
    overwrite : bool
        Redo the RBP even if it is finished with the same settings and inputs.

    Returns
    -------
    Path
        ``<unify dir>/rbps/<RBP>``: ``sites.parquet``, ``windows.parquet``,
        ``predictions.parquet``, ``coverage.csv``, ``runs.json`` and, written last,
        ``complete.json``.

    Raises
    ------
    UnifyError
        See :func:`read_prepared`, :func:`build_sites`, :func:`read_run`, :func:`run_status`.
    """
    target = unify_dir(cfg) / "rbps" / rbp
    settings, inputs = rbp_settings(cfg), input_fingerprint(cfg, rbp)
    marker = target / "complete.json"
    if marker.exists() and not overwrite:
        done = json.loads(marker.read_text(encoding="utf-8"))
        if done.get("settings") == settings and done.get("inputs") == inputs:
            log.info("%s: finished, skipped", rbp)
            return target
        log.info("%s: settings or inputs changed since it was written, redone", rbp)
    started = datetime.now()
    prepared = read_prepared(cfg, rbp)
    sites, windows = build_sites(prepared)
    statuses, predictions, coverage, metadata = {}, [], [], {}
    for run in runs(cfg):
        scores, metadata[run.id] = read_run(cfg, run, rbp)
        status, scored, counts = run_status(sites, prepared[run.length], scores)
        statuses[run.id] = status
        predictions.append(
            scored.drop(columns="rule_mismatch").assign(
                run=run.id, arm=run.arm, length=np.int32(run.length)
            )
        )
        metadata[run.id].update(
            {
                "row_order_aligned": counts["row_order_aligned"],
                "checked": counts["checked"],
                "source_matches_prepared": metadata[run.id].get("source_parquet")
                == str(prepared_file(cfg, run.length, rbp))
                if "source_parquet" in metadata[run.id]
                else None,
                "rows_match_prepared": metadata[run.id].get("rows") == len(prepared[run.length])
                if "rows" in metadata[run.id]
                else None,
            }
        )
        cell = sites["cell_line"].to_numpy()
        extra_by_cell = (
            scores.loc[~scores["site_id"].isin(prepared[run.length].index), "cell_line"]
            .value_counts()
            .to_dict()
            if "cell_line" in scores
            else {}
        )
        valid_rows, rule_rows = scored["valid"].to_numpy(), scored["rule_mismatch"].to_numpy()
        scored_cell = cell[pd.Index(sites["site_id"]).get_indexer(scored["site_id"])]
        for cell_line in sorted(set(cell)):
            in_cell = cell == cell_line
            row = {"rbp": rbp, "cell_line": cell_line, "run": run.id, "arm": run.arm}
            row["length"] = run.length
            row["sites"] = int(in_cell.sum())
            row.update({s: int((status.to_numpy()[in_cell] == s).sum()) for s in STATUSES})
            row["extra"] = int(extra_by_cell.get(cell_line, 0))
            keep = valid_rows & (scored_cell == cell_line)
            row["predicted_positive"] = int(scored["prediction"].to_numpy()[keep].sum())
            row["prediction_rule_mismatch"] = int((rule_rows & (scored_cell == cell_line)).sum())
            coverage.append(row)
    for run_id, status in statuses.items():
        sites[f"status_{run_id}"] = pd.Categorical(
            status.reindex(sites["site_id"]).to_numpy(), categories=STATUSES
        )
    for name, members in subsets(cfg).items():
        sites[f"in_{name}"] = np.logical_and.reduce(
            [sites[f"status_{member}"].to_numpy() == "valid" for member in members]
        )
    sites = match_cells(sites).sort_values(["cell_line", "gene_id", "pos_col", "site_id"])
    predictions = pd.concat(predictions, ignore_index=True)[
        ["site_id", "run", "arm", "length", "probability", "margin", "prediction", "valid"]
    ].sort_values(["run", "site_id"])
    windows = windows.sort_values(["length", "site_id"])
    staging = target.parent / f".{rbp}.staging-{os.getpid()}"
    shutil.rmtree(staging, ignore_errors=True)
    staging.mkdir(parents=True)
    sites.to_parquet(staging / "sites.parquet", index=False)
    windows.to_parquet(staging / "windows.parquet", index=False)
    predictions.to_parquet(staging / "predictions.parquet", index=False)
    pd.DataFrame(coverage).to_csv(staging / "coverage.csv", index=False)
    (staging / "runs.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    summary = {
        "rbp": rbp,
        "sites": len(sites),
        "predictions": len(predictions),
        "seconds": round((datetime.now() - started).total_seconds(), 1),
        "commit": git_commit(),
        "settings": settings,
        "inputs": inputs,
    }
    (staging / "complete.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    if target.exists():
        shutil.rmtree(target)
    os.replace(staging, target)
    log.info(
        "%s: %d sites, %d predictions in %.1f s",
        rbp,
        len(sites),
        len(predictions),
        summary["seconds"],
    )
    return target


def _unify_rbp_task(args: tuple[dict, str, bool]) -> str:
    """:func:`unify_rbp` in a worker process (the config travels as a plain container)."""
    container, rbp, overwrite = args
    unify_rbp(OmegaConf.create(container), rbp, overwrite)
    return rbp


# ---------------------------------------------------------------------------------------------
# All RBPs
# ---------------------------------------------------------------------------------------------


def gene_annotation(gtf: str | Path) -> pd.DataFrame:
    """Gene name and type of every gene of a GENCODE GTF.

    Parameters
    ----------
    gtf : str or Path
        GENCODE annotation, plain or gzipped.

    Returns
    -------
    pandas.DataFrame
        ``gene_id`` (with version, as in the GTF), ``gene_name``, ``gene_type``.
    """
    pattern = re.compile(r'(gene_id|gene_name|gene_type) "([^"]+)"')
    opener = gzip.open if str(gtf).endswith(".gz") else open
    rows = []
    with opener(gtf, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.split("\t", 8)
            if len(fields) < 9 or fields[2] != "gene":
                continue
            rows.append(dict(pattern.findall(fields[8])))
    genes = pd.DataFrame(rows, columns=["gene_id", "gene_name", "gene_type"])
    return genes.drop_duplicates("gene_id")


def read_arguments(path: Path) -> dict[str, str]:
    """``key=value`` lines of a training ``arguments.txt`` (empty if absent)."""
    if not path.exists():
        return {}
    found = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if "=" in line:
            key, value = line.split("=", 1)
            found[key.strip()] = value.strip()
    return found


def checkpoint_file(weights: str | Path) -> Path:
    """The weights file of a checkpoint: the file itself, or a PEFT folder's adapter."""
    weights = Path(weights)
    return weights / "adapter_model.safetensors" if weights.is_dir() else weights


def checkpoint_epoch(weights: str | Path) -> int | None:
    """Epoch in a checkpoint name (``epoch-4.pt``, ``coral-epoch-9``), or None."""
    found = re.search(r"epoch-(\d+)", Path(weights).name)
    return int(found.group(1)) if found else None


def validation_metrics(weights: str | Path, epoch: int | None) -> dict[str, float]:
    """Validation row of ``metrics.csv`` beside the weights for that epoch (empty if none)."""
    path = Path(weights).parent / "metrics.csv"
    if epoch is None or not path.exists():
        return {}
    metrics = pd.read_csv(path)
    row = metrics[(metrics["epoch"] == epoch) & (metrics["phase"] == "validation")]
    if len(row) != 1:
        return {}
    return {
        f"val_{k}": float(row.iloc[0][k]) for k in ("loss", "accuracy", "f1", "mcc") if k in row
    }


def run_manifest(
    cfg: DictConfig, metadata: dict[str, dict[str, dict]], coverage: pd.DataFrame
) -> pd.DataFrame:
    """One row per run: what scored it, what it was trained on, and how much it covers.

    Parameters
    ----------
    cfg : DictConfig
        Config of the ``failure_analysis`` task.
    metadata : dict
        ``runs.json`` of every RBP: ``{rbp: {run_id: {...}}}``.
    coverage : pandas.DataFrame
        ``coverage.csv`` of every RBP.

    Returns
    -------
    pandas.DataFrame
        Encoder, tuning, training split, fold, files and epoch selection, checkpoint path,
        size, SHA-256 and epoch, validation metrics of that epoch, the reference checkpoint
        comparison (``reference_checkpoint``), RBPs, sites by status and predicted positives.

    Raises
    ------
    UnifyError
        If a run's RBPs differ in any of :data:`CONSTANT_METADATA`, or a checkpoint's
        ``arguments.txt`` names another split or fold than ``training``.
    """
    rows, hashes = [], {}
    datasets = Path(cfg.paths.models.coral.datasets)
    for run in runs(cfg):
        arm = cfg.unify.arms[run.arm]
        values = {
            key: sorted({str(m[run.id].get(key)) for m in metadata.values()})
            for key in CONSTANT_METADATA
        }
        mixed = {k: v for k, v in values.items() if len(v) > 1}
        if mixed:
            raise UnifyError(f"{run.id}: RBPs scored with different settings: {mixed}")
        weights = values["weights"][0]
        row: dict[str, Any] = {
            "run": run.id,
            "arm": run.arm,
            "length": run.length,
            "label": str(arm.label),
            "encoder": str(arm.encoder),
            "tuning": str(arm.tuning),
            "training_split": str(arm.training.split),
            "training_fold": int(arm.training.fold),
            "training_files": ";".join(
                str(datasets / str(arm.training.split) / f"fold_{arm.training.fold}" / name)
                for name in arm.training.files
            ),
            "epoch_selection": str(arm.training.epoch_selection),
            "weights": weights,
            "margin_derived": "margin" in next(iter(metadata.values()))[run.id]["derived"],
        }
        for key in CONSTANT_METADATA[1:]:
            row[key] = values[key][0]
        if weights != "None":
            file = checkpoint_file(weights)
            if file not in hashes:
                found = file_fingerprints([file]).iloc[0] if file.exists() else None
                hashes[file] = (
                    (int(found["size"]), str(found["sha256"]))
                    if found is not None
                    else (None, None)
                )
            row["checkpoint_size"], row["checkpoint_sha256"] = hashes[file]
            row["epoch"] = checkpoint_epoch(weights)
            row.update(validation_metrics(weights, row["epoch"]))
            recorded = read_arguments(Path(weights).parent / "arguments.txt")
            if recorded:
                if (recorded.get("split"), recorded.get("fold")) != (
                    str(arm.training.split),
                    str(arm.training.fold),
                ):
                    raise UnifyError(
                        f"{run.id}: arguments.txt says split {recorded.get('split')}, fold "
                        f"{recorded.get('fold')}; the config says {arm.training.split}, "
                        f"{arm.training.fold}"
                    )
                row["training_recorded"] = "arguments.txt agrees"
            else:
                row["training_recorded"] = "not recorded"
        reference = arm.get("reference_checkpoint")
        if reference:
            file = checkpoint_file(reference)
            if file not in hashes:
                found = file_fingerprints([file]).iloc[0]
                hashes[file] = (int(found["size"]), str(found["sha256"]))
            row["matches_reference_checkpoint"] = hashes[file][1] == row.get("checkpoint_sha256")
        part = coverage[coverage["run"] == run.id]
        row["rbps"] = int(part["rbp"].nunique())
        for key in ("sites", *STATUSES, "extra", "predicted_positive", "prediction_rule_mismatch"):
            row[key] = int(part[key].sum())
        row["predicted_positive_fraction"] = row["predicted_positive"] / max(row["valid"], 1)
        rows.append(row)
    return pd.DataFrame(rows)


def subset_tables(
    sites: pd.DataFrame, members: dict[str, list[str]]
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Sites in each common subset, and why the others are excluded.

    Parameters
    ----------
    sites : pandas.DataFrame
        Combined sites (``cell_line``, ``label``, ``status_<run>``, ``in_<subset>``).
    members : dict of str to list of str
        :func:`subsets`.

    Returns
    -------
    sizes, exclusions
        ``sizes``: per subset, cell line and label, the sites and those in the subset.
        ``exclusions``: per subset, run and status other than valid, the sites with that status
        in that run (a site can count under several runs).
    """
    sizes, exclusions = [], []
    for name, runs_in in members.items():
        flag = sites[f"in_{name}"]
        grouped = sites.assign(_in=flag).groupby(["cell_line", "label"])["_in"]
        for (cell_line, label), part in grouped:
            sizes.append(
                {
                    "subset": name,
                    "cell_line": cell_line,
                    "label": int(label),
                    "sites": len(part),
                    "in_subset": int(part.sum()),
                }
            )
        for run_id in runs_in:
            counts = sites[f"status_{run_id}"].value_counts()
            for status in STATUSES[1:]:
                if counts.get(status, 0):
                    exclusions.append(
                        {
                            "subset": name,
                            "run": run_id,
                            "status": status,
                            "sites": int(counts[status]),
                        }
                    )
    sizes = pd.DataFrame(sizes)
    sizes["excluded"] = sizes["sites"] - sizes["in_subset"]
    return sizes, pd.DataFrame(exclusions, columns=["subset", "run", "status", "sites"])


def n_content(windows: pd.DataFrame) -> pd.DataFrame:
    """Prepared windows per length, and how many hold ``N`` (any, at least 10 %, at least 50 %).

    Parameters
    ----------
    windows : pandas.DataFrame
        Columns ``length`` and ``n_bases``.

    Returns
    -------
    pandas.DataFrame
        ``length``, ``prepared_sites``, ``with_n``, ``n_at_least_10pct``, ``n_at_least_50pct``.
    """
    share = windows["n_bases"] / windows["length"]
    flagged = windows.assign(with_n=windows["n_bases"] > 0, n10=share >= 0.1, n50=share >= 0.5)
    out = flagged.groupby("length").agg(
        prepared_sites=("n_bases", "size"),
        with_n=("with_n", "sum"),
        n_at_least_10pct=("n10", "sum"),
        n_at_least_50pct=("n50", "sum"),
    )
    return out.reset_index()


def invalid_windows(
    sites: pd.DataFrame, windows: pd.DataFrame, run_list: list[Run]
) -> pd.DataFrame:
    """Sites that are not valid in a run, by run and status, with the ``N`` of the run's window.

    Parameters
    ----------
    sites : pandas.DataFrame
        Combined sites with ``site_id`` and ``status_<run>``.
    windows : pandas.DataFrame
        ``site_id``, ``length`` and ``n_bases`` of (at least) those sites.
    run_list : list of Run
        :func:`runs`.

    Returns
    -------
    pandas.DataFrame
        ``run``, ``status``, ``sites``, ``with_n`` (window holds an ``N``) and
        ``median_n_share``; both nan for ``not_prepared``, which has no window of that length.
    """
    n_by = windows.set_index(["site_id", "length"])["n_bases"]
    rows = []
    for run in run_list:
        status = sites[f"status_{run.id}"]
        bad = sites.loc[status != "valid", "site_id"].to_numpy()
        if not len(bad):
            continue
        key = pd.MultiIndex.from_arrays([bad, np.full(len(bad), run.length, np.int32)])
        n = n_by.reindex(key).to_numpy(np.float64)
        part = pd.DataFrame({"status": status[status != "valid"].to_numpy(), "n": n})
        for name, group in part.groupby("status"):
            known = group["n"].dropna()
            rows.append(
                {
                    "run": run.id,
                    "status": name,
                    "sites": len(group),
                    "with_n": int((known > 0).sum()) if len(known) else np.nan,
                    "median_n_share": float((known / run.length).median())
                    if len(known)
                    else np.nan,
                }
            )
    return pd.DataFrame(rows, columns=["run", "status", "sites", "with_n", "median_n_share"])


def check_rows(
    sites: pd.DataFrame,
    manifest: pd.DataFrame,
    rbps_metadata: dict[str, dict[str, dict]],
    windows_counts: pd.DataFrame,
) -> pd.DataFrame:
    """The integrity checks of the combined set: name, passed (or None: information), value.

    Parameters
    ----------
    sites : pandas.DataFrame
        Combined sites.
    manifest : pandas.DataFrame
        :func:`run_manifest`.
    rbps_metadata : dict
        ``runs.json`` of every RBP.
    windows_counts : pandas.DataFrame
        :func:`n_content`.

    Returns
    -------
    pandas.DataFrame
        Columns ``check``, ``passed``, ``value``.
    """
    rows = [
        ("site_id unique over all RBPs", not sites["site_id"].duplicated().any(), len(sites)),
        (
            "gene ids found in GENCODE",
            bool(sites["gene_name"].notna().all()),
            f"{int(sites['gene_name'].isna().sum())} without a name",
        ),
        (
            "match cells balanced (positives = negatives)",
            bool(sites["match_cell_balanced"].all()),
            f"{float(sites['match_cell_balanced'].mean()):.4%} of sites",
        ),
    ]
    genomic = sites.duplicated(
        ["chrom_col", "start_col", "strand_col", "RBP", "cell_line", "replicate"], keep=False
    )
    rows.append(("same genomic site in several genes (information)", None, int(genomic.sum())))
    for _, row in windows_counts.iterrows():
        rows.append(
            (
                f"windows of {row['length']} nt with N, of them >= 10 % N (information)",
                None,
                f"{row['with_n']}, {row['n_at_least_10pct']}",
            )
        )
    for _, run in manifest.iterrows():
        rid = run["run"]
        for status in STATUSES[1:]:
            expected_zero = status != "not_prepared"
            rows.append(
                (f"{rid}: sites {status}", run[status] == 0 if expected_zero else None, run[status])
            )
        rows.append(
            (f"{rid}: scored sites not in the prepared set", run["extra"] == 0, run["extra"])
        )
        rows.append(
            (
                f"{rid}: valid predictions with prediction != (margin >= 0)",
                run["prediction_rule_mismatch"] == 0,
                run["prediction_rule_mismatch"],
            )
        )
        flags = [m[rid] for m in rbps_metadata.values()]
        for key, label in (
            ("source_matches_prepared", "metadata source_parquet is the prepared file"),
            ("rows_match_prepared", "metadata rows = prepared sites"),
        ):
            known = [f[key] for f in flags if f.get(key) is not None]
            rows.append(
                (
                    f"{rid}: {label}",
                    all(known) if known else None,
                    f"{sum(known)}/{len(known)} RBPs" if known else "not recorded",
                )
            )
        aligned = sum(bool(f["row_order_aligned"]) for f in flags)
        rows.append(
            (
                f"{rid}: row order equals the prepared set (information)",
                None,
                f"{aligned}/{len(flags)} RBPs",
            )
        )
        if "matches_reference_checkpoint" in run and pd.notna(run["matches_reference_checkpoint"]):
            rows.append(
                (
                    f"{rid}: checkpoint SHA-256 equals reference_checkpoint",
                    bool(run["matches_reference_checkpoint"]),
                    str(run["checkpoint_sha256"])[:16],
                )
            )
    return pd.DataFrame(rows, columns=["check", "passed", "value"])


def _markdown(table: pd.DataFrame) -> str:
    """A pandas table as a Markdown table (no extra dependency)."""

    def cell(value: Any) -> str:
        if isinstance(value, float):
            return f"{value:.4g}"
        return str(value).replace("|", "\\|")

    header = "| " + " | ".join(map(str, table.columns)) + " |"
    rule = "| " + " | ".join("---" for _ in table.columns) + " |"
    body = ["| " + " | ".join(cell(v) for v in row) + " |" for row in table.itertuples(index=False)]
    return "\n".join([header, rule, *body])


def write_report(
    path: Path,
    sites: pd.DataFrame,
    windows_counts: pd.DataFrame,
    manifest: pd.DataFrame,
    checks: pd.DataFrame,
    sizes: pd.DataFrame,
    exclusions: pd.DataFrame,
    invalid: pd.DataFrame,
    metadata: dict[str, Any],
) -> None:
    """Write ``report.md``: sites, runs, checks, subsets, exclusions and match cells.

    Parameters
    ----------
    path : Path
        File to write.
    sites, windows_counts, manifest, checks, sizes, exclusions, invalid
        Combined sites, :func:`n_content`, :func:`run_manifest`, :func:`check_rows`,
        :func:`subset_tables` and :func:`invalid_windows`.
    metadata : dict
        ``metadata.json`` of the stage (commit, time, counts).
    """
    failed = checks[checks["passed"].eq(False)]  # None means information
    by_class = sites.groupby(["cell_line", "label"]).size().unstack("label")
    runs_table = manifest[
        [
            "run",
            "encoder",
            "training_split",
            "training_fold",
            "epoch",
            "val_mcc",
            "rbps",
            "sites",
            "valid",
            "not_prepared",
            "missing",
            "label_mismatch",
            "sequence_mismatch",
            "metadata_mismatch",
            "nonfinite",
            "extra",
            "predicted_positive_fraction",
        ]
    ].copy()
    runs_table["checkpoint_sha256"] = manifest["checkpoint_sha256"].astype(str).str[:12]
    subset_view = sizes.groupby("subset")[["sites", "in_subset", "excluded"]].sum().reset_index()
    subset_view["excluded_%"] = 100 * subset_view["excluded"] / subset_view["sites"]
    cells = sites.drop_duplicates("match_cell")
    bins = pd.cut(
        cells["match_cell_size"],
        [0, 2, 4, 6, 8, 10, 20, 50, 100, np.inf],
        labels=["1-2", "3-4", "5-6", "7-8", "9-10", "11-20", "21-50", "51-100", "> 100"],
    )
    size_counts = bins.value_counts(sort=False)
    pairs = sites.groupby("cell_line")["unambiguous_pair"].agg(["sum", "size"])
    pairs["%"] = 100 * pairs["sum"] / pairs["size"]
    lines = [
        "# Stage 1: CORAL predictions on the eCLIP test sites, unified",
        "",
        (
            f"Written {metadata['written']} by `appendix/failure_analysis/unify.py` (commit "
            f"`{metadata['commit']}`), {metadata['rbps']} RBPs. Tables in this folder: "
            "`sites.parquet`, `windows.parquet`, `predictions.parquet`, `runs.csv`, "
            "`coverage.csv`, `checks.csv`, `subsets.csv`, `exclusions.csv`; layout in "
            "`appendix/failure_analysis/README.md`."
        ),
        "",
        "## Integrity",
        "",
        (
            f"{int(checks['passed'].eq(True).sum())} checks passed, {len(failed)} failed, "
            f"{int(checks['passed'].isna().sum())} for information."
        ),
        "",
        _markdown(failed) if len(failed) else "No check failed.",
        "",
        "## Sites",
        "",
        (
            f"{len(sites):,} sites (the union of the prepared sets of every length), "
            f"{sites['gene_id'].nunique():,} genes, {sites['RBP'].nunique()} RBPs. "
            "By cell line and label:"
        ),
        "",
        _markdown(by_class.reset_index()),
        "",
        "Prepared sites per length, and windows holding `N` (`n_bases` in `windows.parquet`):",
        "",
        _markdown(windows_counts),
        "",
        "## Runs",
        "",
        (
            "One row per run. `val_mcc`: validation MCC of the checkpoint's epoch on its own "
            "fold (nan: no held-out set). Counts are sites by status (`appendix/failure_analysis/README.md`)."
        ),
        "",
        _markdown(runs_table),
        "",
        "## Common evaluation subsets",
        "",
        _markdown(subset_view),
        "",
        "Exclusions (a site counts once per run it fails in):",
        "",
        _markdown(exclusions) if len(exclusions) else "None.",
        "",
        (
            "Sites that are not valid, by run and status, with the `N` in the run's window "
            "(nan for `not_prepared`: no window of that length):"
        ),
        "",
        _markdown(invalid) if len(invalid) else "None.",
        "",
        "## Match cells",
        "",
        (
            "rbpkit drew negatives per cell (cell line, RBP, replicate, gene, region, centre "
            "base), as many as the cell's positives; it did not pair them with positives. "
            f"{len(cells):,} cells; {float(sites['match_cell_balanced'].mean()):.2%} of sites "
            "are in balanced cells. Cells by size:"
        ),
        "",
        _markdown(size_counts.rename_axis("size").reset_index(name="cells")),
        "",
        "Sites in unambiguous pairs (balanced cells of two sites):",
        "",
        _markdown(pairs.reset_index().rename(columns={"sum": "in_pairs", "size": "sites"})),
        "",
        "## Notes",
        "",
        (
            "- Arms that saved only the probability get the margin `log(p / (1 - p))`, which "
            "equals logit 1 - logit 0 of the two-class softmax; it ranks sites as the probability."
        ),
        (
            "- No transcript id: a site is defined on the gene span (rbpkit's `exon_coordinates` "
            "are the union over transcripts); transcripts are assigned in stage 4."
        ),
        (
            "- Window sequences are not copied: they are in the prepared sets "
            "(`paths.rbp_sequences_dir` at each length), found by `site_id`."
        ),
        "",
    ]
    path.write_text("\n".join(lines), encoding="utf-8")


def combine(cfg: DictConfig) -> Path:
    """Concatenate the finished RBPs, add gene names, and write the tables and the report.

    Parameters
    ----------
    cfg : DictConfig
        Config of the ``failure_analysis`` task.

    Returns
    -------
    Path
        The stage folder (:func:`unify_dir`).

    Raises
    ------
    UnifyError
        If an RBP is unfinished or its settings or inputs changed since it was written, a
        site_id occurs in two RBPs, or :func:`run_manifest` refuses the runs.
    """
    started = datetime.now()
    out, names = unify_dir(cfg), rbp_names(cfg)
    settings = rbp_settings(cfg)
    unfinished, changed = [], []
    for rbp in names:
        marker = out / "rbps" / rbp / "complete.json"
        if not marker.exists():
            unfinished.append(rbp)
            continue
        done = json.loads(marker.read_text(encoding="utf-8"))
        if done.get("settings") != settings or done.get("inputs") != input_fingerprint(cfg, rbp):
            changed.append(rbp)
    if unfinished or changed:
        raise UnifyError(
            f"run the rbps step first: {len(unfinished)} unfinished RBPs {unfinished[:5]}, "
            f"{len(changed)} with other settings or inputs {changed[:5]}"
        )
    folders = [out / "rbps" / rbp for rbp in names]
    sites = pd.concat([pd.read_parquet(f / "sites.parquet") for f in folders], ignore_index=True)
    if sites["site_id"].duplicated().any():
        raise UnifyError("a site_id occurs in two RBPs")
    coverage = pd.concat([pd.read_csv(f / "coverage.csv") for f in folders], ignore_index=True)
    metadata = {
        rbp: json.loads((f / "runs.json").read_text(encoding="utf-8"))
        for rbp, f in zip(names, folders, strict=True)
    }
    manifest = run_manifest(cfg, metadata, coverage)
    genes = gene_annotation(cfg.paths.gencode_gtf)
    sites = sites.merge(genes, on="gene_id", how="left", validate="many_to_one")
    first = ["site_id", "gene_id", "gene_name", "gene_type"]
    sites = sites[first + [c for c in sites.columns if c not in first]]
    members = subsets(cfg)
    sizes, exclusions = subset_tables(sites, members)
    windows = ds.dataset([str(f / "windows.parquet") for f in folders], format="parquet")
    predictions = ds.dataset([str(f / "predictions.parquet") for f in folders], format="parquet")
    windows_counts = n_content(windows.to_table(columns=["length", "n_bases"]).to_pandas())
    checks = check_rows(sites, manifest, metadata, windows_counts)
    run_list = runs(cfg)
    status_columns = [f"status_{run.id}" for run in run_list]
    bad_ids = sites.loc[sites[status_columns].ne("valid").any(axis=1), "site_id"].tolist()
    invalid = invalid_windows(
        sites,
        windows.to_table(
            columns=["site_id", "length", "n_bases"], filter=ds.field("site_id").isin(bad_ids)
        ).to_pandas(),
        run_list,
    )
    staging = out / f".combine.staging-{os.getpid()}"
    shutil.rmtree(staging, ignore_errors=True)
    staging.mkdir(parents=True)
    sites.to_parquet(staging / "sites.parquet", index=False)
    pq.write_table(windows.to_table(), staging / "windows.parquet")
    pq.write_table(predictions.to_table(), staging / "predictions.parquet")
    manifest.to_csv(staging / "runs.csv", index=False)
    coverage.to_csv(staging / "coverage.csv", index=False)
    checks.to_csv(staging / "checks.csv", index=False)
    sizes.to_csv(staging / "subsets.csv", index=False)
    exclusions.to_csv(staging / "exclusions.csv", index=False)
    summary = {
        "written": started.strftime("%Y-%m-%d %H:%M"),
        "commit": git_commit(),
        "rbps": len(names),
        "sites": len(sites),
        "predictions": predictions.count_rows(),
        "checks_failed": int(checks["passed"].eq(False).sum()),
        "seconds": None,
        "settings": settings,
        "gencode_gtf": str(cfg.paths.gencode_gtf),
    }
    write_report(
        staging / "report.md",
        sites,
        windows_counts,
        manifest,
        checks,
        sizes,
        exclusions,
        invalid,
        summary,
    )
    summary["seconds"] = round((datetime.now() - started).total_seconds(), 1)
    (staging / "metadata.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    for path in staging.iterdir():
        os.replace(path, out / path.name)
    staging.rmdir()
    log.info(
        "combined %d RBPs: %d sites, %d predictions, %d checks failed (%s)",
        len(names),
        len(sites),
        summary["predictions"],
        summary["checks_failed"],
        out,
    )
    return out


def unify(cfg: DictConfig) -> Path:
    """Run ``unify.step``: the per-RBP files (``rbps``), :func:`combine`, or both (``all``).

    Parameters
    ----------
    cfg : DictConfig
        Config of the ``failure_analysis`` task.

    Returns
    -------
    Path
        The stage folder, or the RBP's folder for one array task.

    Raises
    ------
    ValueError
        If ``unify.step`` is unknown, or ``rbp_index`` is set with ``step=all``.
    IndexError
        If ``rbp_index`` is out of range.
    """
    step, index = str(cfg.unify.step), cfg.unify.rbp_index
    if step not in STEPS:
        raise ValueError(f"unify.step={step}: use one of {STEPS}")
    if step == "all" and index is not None:
        raise ValueError("unify.rbp_index needs unify.step=rbps (combine needs every RBP)")
    overwrite = bool(cfg.unify.overwrite)
    if step in ("all", "rbps"):
        names = rbp_names(cfg)
        if index is not None:
            if not 0 <= int(index) < len(names):
                raise IndexError(f"unify.rbp_index={index}: {len(names)} RBPs (0-{len(names) - 1})")
            return unify_rbp(cfg, names[int(index)], overwrite)
        workers = int(cfg.unify.workers)
        if workers > 1:
            # spawn, not fork: pyarrow's threads make forking this process unsafe
            container = OmegaConf.to_container(cfg, resolve=False)
            context = multiprocessing.get_context("spawn")
            with ProcessPoolExecutor(workers, mp_context=context) as pool:
                for rbp in pool.map(_unify_rbp_task, [(container, n, overwrite) for n in names]):
                    log.debug("%s done", rbp)
        else:
            for rbp in names:
                unify_rbp(cfg, rbp, overwrite)
    if step in ("all", "combine"):
        return combine(cfg)
    return unify_dir(cfg) / "rbps"


# ---------------------------------------------------------------------------------------------
# Reading the unified set (later stages, notebooks)
# ---------------------------------------------------------------------------------------------


def load_sites(
    cfg: DictConfig, columns: Sequence[str] | None = None, subset: str | None = None
) -> pd.DataFrame:
    """The combined sites, optionally only some columns and only one subset's sites.

    Parameters
    ----------
    cfg : DictConfig
        Config of the ``failure_analysis`` task.
    columns : sequence of str, optional
        Columns to read (``site_id`` is always read).
    subset : str, optional
        Keep only the sites of ``unify.subsets.<subset>``.

    Returns
    -------
    pandas.DataFrame
        One row per site.
    """
    wanted = None
    if columns is not None:
        wanted = list(dict.fromkeys(["site_id", *columns, *([f"in_{subset}"] if subset else [])]))
    sites = pd.read_parquet(unify_dir(cfg) / "sites.parquet", columns=wanted)
    if subset is not None:
        sites = sites[sites[f"in_{subset}"]].reset_index(drop=True)
    return sites


def load_predictions(
    cfg: DictConfig,
    runs_wanted: Iterable[str] | None = None,
    subset: str | None = None,
    valid_only: bool = True,
    wide: str | None = None,
) -> pd.DataFrame:
    """The combined predictions, long (one row per run and site) or wide (one column per run).

    Parameters
    ----------
    cfg : DictConfig
        Config of the ``failure_analysis`` task.
    runs_wanted : iterable of str, optional
        Run ids to keep (default: all).
    subset : str, optional
        Keep only the sites of ``unify.subsets.<subset>``.
    valid_only : bool
        Drop predictions whose status is not ``valid``.
    wide : str, optional
        ``"margin"``, ``"probability"`` or ``"prediction"``: one row per site and one column
        per run holding that value (missing runs are NaN).

    Returns
    -------
    pandas.DataFrame
        Long: ``site_id``, ``run``, ``arm``, ``length``, ``probability``, ``margin``,
        ``prediction``, ``valid``. Wide: indexed by ``site_id``.
    """
    filters = [("run", "in", list(runs_wanted))] if runs_wanted is not None else None
    table = pq.read_table(unify_dir(cfg) / "predictions.parquet", filters=filters).to_pandas()
    if valid_only:
        table = table[table["valid"]]
    if subset is not None:
        keep = load_sites(cfg, columns=[], subset=subset)["site_id"]
        table = table[table["site_id"].isin(keep)]
    table = table.reset_index(drop=True)
    if wide is None:
        return table
    return table.pivot(index="site_id", columns="run", values=wide)
