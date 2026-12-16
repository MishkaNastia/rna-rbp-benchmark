"""P2 of the failure-mode analysis: how well, and how, every CORAL run ranks and classifies.

Stage 2 (baseline metrics with gene-clustered intervals), stage 3 (discrimination within
increasingly matched strata; the rbpkit cell is the primary level) and the class-specific stage
(true and false positives and negatives, per-class scores, errors by feature), on the sites of
one common subset of stage 1 (``baseline.subset``), so that every run is scored on the same
sites. Labels are the eCLIP annotation: a negative is an annotated negative (no crosslink
detected within rbpkit's exclusion distance), not a confirmed non-binding site.

Per RBP (:func:`baseline_rbp`, one array task each), into ``<paths.failure_analysis_dir>/
baseline/rbps/<RBP>/``, for every run and experiment (RBP and cell line):

- ``metrics.parquet``: point estimates (:data:`REPLICATED` and the counts and score summaries
  of :func:`experiment_extras`).
- ``replicates.npz``: the :data:`REPLICATED` metrics under ``baseline.resamples`` replicates of
  the gene-level Poisson bootstrap (one seeded matrix of gene weights shared by every RBP, run
  and level, so differences between runs are paired and shared genes stay correlated).
- ``distributions.parquet``: per class, quantiles of probability and margin.
- ``concordance.parquet``: strata, positives and pairs of each level of :data:`LEVELS`.
- ``site_outcomes.parquet``: per site and run, TP/FP/TN/FN at the original rule (margin >= 0,
  i.e. probability >= 0.5; a margin of exactly 0 counts as positive), the high-confidence
  error by the absolute rule (``baseline.high_confidence``), the site's membership in the
  rank rule's top or bottom set if it is of the other class (1, 0, or a fraction for a tie
  block cut by the set's edge) and the within-cell and within-gene concordance of the site
  (:func:`appendix.failure_analysis.metrics.site_concordance`).
- ``pairs.parquet``: per two-site cell (an unambiguous pair, both sites in the subset) and run,
  both margins, their difference, whether the pair is ranked right, and the pair's outcome.
- ``strata.parquet`` and ``strata_replicates.npz``: per feature stratum (:data:`FEATURES`),
  counts and :data:`STRATUM_METRICS`, with the first ``baseline.strata.resamples`` replicates.

Concordance at a level pairs a positive only with negatives of its stratum: ``global``
(experiment: the AUROC), ``region`` (experiment and region), ``gene``, ``gene_region``,
``cell`` (gene, region and centre base: rbpkit's sampling cell) and ``pair`` (cells of two
sites). The primary value counts every positive once: the mean over positives of the share of
its stratum's negatives scored below it (ties 1/2), i.e. the ranking accuracy of a positive
against a random negative of its stratum, which is the matched-pair ranking accuracy when
every stratum holds one positive and one negative. ``concordance_<level>_pairs`` pools every
positive-negative pair instead (a stratum weighs positives x negatives). Strata of the last
four levels lie within one gene, so under the bootstrap a drawn copy of a gene is its own
stratum (:func:`appendix.failure_analysis.metrics.nested_concordance`); ``region`` compares sites of
different genes and weights a pair by the product of its genes' weights.

Calibration: ``calibration_offset`` is the intercept of a logistic fit of the labels on the
margin with the slope held at 1, ``calibration_slope`` the slope of the free fit (both
warm-started from the unit-weight fit in each replicate). High confidence by rank: the top and
bottom ``baseline.high_confidence.quantile`` of an experiment's sites by margin, re-estimated
in every replicate, with a tie block that straddles the edge entering by the fraction that
fills the set (:func:`appendix.failure_analysis.metrics.top_share`). The frozen arms' margins are
bfloat16 values (a few hundred to two thousand distinct values per experiment), so ties are
common; every rank measure counts a tie 1/2.

With as many positives as negatives in every experiment, FNR - FPR = 1 - 2 f exactly
(f: fraction predicted positive), and TPR = BA + (f - 1/2), TNR = BA - (f - 1/2): which class
the errors fall in at the original rule is where that rule cuts the score distribution, not a
class-specific failure. P2 therefore reports discrimination (AUROC, BA) and threshold location
(f) separately.

:mod:`appendix.failure_analysis.baseline_combine` turns the per-RBP files into intervals, tests,
comparisons, summaries, figures and ``report.md``. Runs without PyTorch.
"""

from __future__ import annotations

import hashlib
import json
import logging
import multiprocessing
import os
import shutil
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from omegaconf import DictConfig, OmegaConf

from appendix.failure_analysis import BASELINE_CODE_FILES, BASELINE_CODE_HASH, hash_code_files
from appendix.failure_analysis import metrics as m
from appendix.failure_analysis.unify import git_commit, subsets, unify_dir
from appendix.failure_analysis.unify import runs as unify_runs

log = logging.getLogger(__name__)

SCHEMA = "baseline/v3"
# Modules whose code decides the per-RBP files: their hash is part of the resume settings.
CODE_FILES = BASELINE_CODE_FILES
LEVELS = ("global", "region", "gene", "gene_region", "cell", "pair")
NESTED = ("gene", "gene_region", "cell", "pair")  # strata within one gene
POOLED = ("region", "gene", "gene_region", "cell")  # levels with a pair-pooled variant too
OUTCOMES = ("TN", "FP", "FN", "TP")  # index 2 * label + prediction
PAIR_OUTCOMES = ("both_right", "positive_only", "negative_only", "both_wrong")
SITE_COLUMNS = [
    "site_id",
    "gene_id",
    "gene_type",
    "RBP",
    "cell_line",
    "region_col",
    "centre_base",
    "label",
    "match_cell",
    "unambiguous_pair",
    "pos_col",
    "chrom_col",
    "start_col",
    "strand_col",
]
RATES = (
    "tpr",
    "tnr",
    "fpr",
    "fnr",
    "ppv",
    "npv",
    "f1_pos",
    "f1_neg",
    "macro_f1",
    "balanced_accuracy",
    "mcc",
    "predicted_positive",
)
CLASS_QUANTILES = {"q25": 0.25, "median": 0.5, "q75": 0.75}
CLASS_STATS = tuple(
    f"{stat}_{score}_{group}"
    for score in ("margin", "probability")
    for group in ("pos", "neg")
    for stat in ("sd", *CLASS_QUANTILES)
)
# Metrics with bootstrap replicates (and so intervals, tests and paired differences).
REPLICATED = (
    "auroc",
    "auprc",
    "brier",
    *RATES,
    "high_conf_fp_rate",
    "high_conf_fn_rate",
    "top_scored_neg_rate",
    "bottom_scored_pos_rate",
    "top_decile_precision",
    "bottom_decile_npv",
    "calibration_offset",
    "calibration_slope",
    "mean_probability",
    "mean_probability_pos",
    "mean_probability_neg",
    "probability_gap",
    "mean_margin",
    "mean_margin_pos",
    "mean_margin_neg",
    "margin_gap",
    "sd_margin",
    "sd_probability",
    *CLASS_STATS,
    *(f"concordance_{level}" for level in LEVELS),
    *(f"concordance_{level}_pairs" for level in POOLED),
    *(f"cell_{outcome}" for outcome in PAIR_OUTCOMES),
    *(f"pair_{outcome}" for outcome in PAIR_OUTCOMES),
    "pair_tpr",
    "pair_tnr",
    "pair_both_right_excess",
    "pair_log_odds_ratio",
)
QUANTILES = {"q05": 0.05, "q25": 0.25, "median": 0.5, "q75": 0.75, "q95": 0.95}
# Features of the class-specific error analysis available from stage 1 (later stages add more).
# Length features are taken at the run's window length.
FEATURES = (
    "region",
    "centre_base",
    "gene_type",
    "cell_size",
    "gene_sites",
    "nearest_positive",
    "shifted",
    "n_content",
    "positives_in_window",
)
LENGTH_FEATURES = ("shifted", "n_content", "positives_in_window")
STRATUM_METRICS = (
    "tpr",
    "tnr",
    "predicted_positive",
    "auroc",
    "concordance_cell",
    "mean_margin_pos",
    "mean_margin_neg",
    "margin_gap",
    "mean_probability_pos",
    "mean_probability_neg",
)
_FAR = 10**9  # coordinate offset between chromosome-strand groups (longer than any chromosome)


class BaselineError(RuntimeError):
    """The inputs cannot be analysed as configured."""


# ---------------------------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------------------------


def baseline_dir(cfg: DictConfig) -> Path:
    """``<paths.failure_analysis_dir>/baseline``: the folder of P2's outputs."""
    return Path(cfg.paths.failure_analysis_dir) / "baseline"


def run_ids(cfg: DictConfig) -> list[str]:
    """The runs analysed: those of the common subset ``baseline.subset`` (stage 1)."""
    resolved = subsets(cfg)
    name = str(cfg.baseline.subset)
    if name not in resolved:
        raise BaselineError(f"baseline.subset {name!r} is not a subset of unify.subsets")
    return list(resolved[name])


def sensitivity_runs(cfg: DictConfig) -> list[str]:
    """Runs scored again on ``baseline.sensitivity_subset`` (point AUROC only); may be empty."""
    name = cfg.baseline.get("sensitivity_subset")
    if name is None:
        return []
    resolved = subsets(cfg)
    if str(name) not in resolved:
        raise BaselineError(f"baseline.sensitivity_subset {name!r} is not a subset")
    return [run for run in resolved[str(name)] if run in run_ids(cfg)]


def run_lengths(cfg: DictConfig) -> dict[str, int]:
    """Window length of every run of stage 1."""
    return {run.id: run.length for run in unify_runs(cfg)}


def strata_resamples(cfg: DictConfig) -> int:
    """Replicates of the per-stratum metrics: the first rows of the shared gene weights."""
    return min(int(cfg.baseline.strata.resamples), int(cfg.baseline.resamples))


def _hash_code_files() -> str:
    """SHA-256 of :data:`CODE_FILES` as they are on disk now."""
    return hash_code_files(CODE_FILES)


# Taken by the package __init__, before this module, metrics.py and unify.py were compiled: the
# code this process runs. Hashing later (here or at each call) could stamp code edited on disk
# during the import or the run on results of the code loaded before the edit.
_LOADED_CODE = BASELINE_CODE_HASH


def code_fingerprint() -> str:
    """SHA-256 of :data:`CODE_FILES` as imported: an RBP written by other code is redone, not
    reused (and the combine step refuses it)."""
    return _LOADED_CODE


def settings(cfg: DictConfig) -> dict[str, Any]:
    """The settings that decide the per-RBP files (compared on resume), with the code hash."""
    b = cfg.baseline
    return {
        "schema": SCHEMA,
        "code": code_fingerprint(),
        "subset": str(b.subset),
        "sensitivity_subset": None
        if b.get("sensitivity_subset") is None
        else str(b.sensitivity_subset),
        "runs": run_ids(cfg),
        "resamples": int(b.resamples),
        "seed": int(b.seed),
        "threshold": float(b.threshold),
        "high_confidence": OmegaConf.to_container(b.high_confidence),
        "strata": OmegaConf.to_container(b.strata),
    }


def unify_tables(cfg: DictConfig) -> dict[str, Path]:
    """The stage-1 tables P2 reads."""
    folder = unify_dir(cfg)
    return {name: folder / f"{name}.parquet" for name in ("sites", "predictions", "windows")}


def rbp_tables(cfg: DictConfig, rbp: str) -> dict[str, Path]:
    """The tables one RBP's task reads: the combined sites (gene names and types) and the
    RBP's own stage-1 scores and windows (the combined tables concatenate these unchanged)."""
    folder = unify_dir(cfg) / "rbps" / rbp
    return {
        "sites": unify_tables(cfg)["sites"],
        "predictions": folder / "predictions.parquet",
        "windows": folder / "windows.parquet",
    }


def input_fingerprint(cfg: DictConfig, rbp: str | None = None) -> list[list[Any]]:
    """Path, size and modification time of the stage-1 tables (compared on resume): those of
    one RBP's task (:func:`rbp_tables`), or the combined tables."""
    rows = []
    tables = unify_tables(cfg) if rbp is None else rbp_tables(cfg, rbp)
    for path in tables.values():
        if not path.exists():
            raise BaselineError(f"run stage 1 first: {path} is missing")
        stat = path.stat()
        rows.append([str(path), stat.st_size, stat.st_mtime_ns])
    return rows


def gene_universe(cfg: DictConfig) -> np.ndarray:
    """Every gene of the stage-1 sites, sorted: the columns of the bootstrap's gene weights."""
    genes = pd.read_parquet(unify_tables(cfg)["sites"], columns=["gene_id"])["gene_id"]
    return np.sort(genes.astype(str).unique())


def gene_weights(cfg: DictConfig, genes: int) -> np.ndarray:
    """The bootstrap's ``[resamples, genes]`` Poisson gene weights (same in every process)."""
    return m.poisson_weights(genes, int(cfg.baseline.resamples), int(cfg.baseline.seed))


def weights_fingerprint(universe: np.ndarray, weights: np.ndarray) -> str:
    """SHA-256 of the gene universe and the weight matrix: every RBP must use the same draw
    (NumPy does not promise the same random stream across versions)."""
    digest = hashlib.sha256()
    digest.update("\n".join(universe.astype(str)).encode())
    digest.update(np.ascontiguousarray(weights).tobytes())
    digest.update(str(weights.shape).encode())
    return digest.hexdigest()


# ---------------------------------------------------------------------------------------------
# Inputs of one RBP
# ---------------------------------------------------------------------------------------------


@dataclass
class Experiment:
    """The sites of one RBP and cell line, with the scores of every run.

    Attributes
    ----------
    rbp, cell_line : str
        The experiment.
    sites : pandas.DataFrame
        Site columns, in the population (``baseline.subset``) only.
    gene : numpy.ndarray
        Each site's column in the gene universe.
    margin, probability, prediction : dict of str to numpy.ndarray
        Per run, aligned with ``sites``.
    windows : dict of int to pandas.DataFrame
        Per window length of the runs: ``clip_index`` (the site's index in its window),
        ``shifted`` and ``n_bases``, aligned with ``sites``.
    extra_sites : pandas.DataFrame
        Sites of the sensitivity subset outside the population, with ``label``.
    extra_margin : dict of str to numpy.ndarray
        Their margins, for :func:`sensitivity_runs`.
    """

    rbp: str
    cell_line: str
    sites: pd.DataFrame
    gene: np.ndarray
    margin: dict[str, np.ndarray]
    probability: dict[str, np.ndarray]
    prediction: dict[str, np.ndarray]
    windows: dict[int, pd.DataFrame]
    extra_sites: pd.DataFrame
    extra_margin: dict[str, np.ndarray]


def load_experiments(cfg: DictConfig, rbp: str, universe: np.ndarray) -> list[Experiment]:
    """The experiments of one RBP, with every run's scores and windows joined by ``site_id``.

    Parameters
    ----------
    cfg : DictConfig
        Config of the ``failure_analysis`` task.
    rbp : str
        RBP name.
    universe : numpy.ndarray
        :func:`gene_universe`.

    Returns
    -------
    list of Experiment
        One per cell line, sorted.

    Raises
    ------
    BaselineError
        If a population site lacks a valid score of an analysed run or a window of a run's
        length, or a site_id repeats.
    """
    tables = rbp_tables(cfg, rbp)
    population = f"in_{cfg.baseline.subset}"
    extra_name = cfg.baseline.get("sensitivity_subset")
    columns = [*SITE_COLUMNS, population]
    if extra_name is not None:
        columns.append(f"in_{extra_name}")
    sites = pd.read_parquet(tables["sites"], columns=columns, filters=[("RBP", "==", rbp)])
    if sites["site_id"].duplicated().any():
        raise BaselineError(f"{rbp}: a site_id repeats in sites.parquet")
    in_population = sites[population].to_numpy(bool)
    extra = (
        sites[f"in_{extra_name}"].to_numpy(bool) & ~in_population
        if extra_name is not None
        else np.zeros(len(sites), bool)
    )
    wanted = sites.loc[in_population | extra, "site_id"].tolist()
    runs = run_ids(cfg)
    lengths = sorted({run_lengths(cfg)[run] for run in runs})
    scores = pd.read_parquet(
        tables["predictions"],
        columns=["site_id", "run", "probability", "margin", "prediction", "valid"],
        filters=[("run", "in", runs)],
    )
    scores = scores[scores["valid"] & scores["site_id"].isin(wanted)]
    if scores.duplicated(["site_id", "run"]).any():
        raise BaselineError(f"{rbp}: a site has two scores of one run")
    wide = {
        column: scores.pivot(index="site_id", columns="run", values=column)
        for column in ("probability", "margin", "prediction")
    }
    population_ids = sites.loc[in_population, "site_id"].tolist()
    windows = pd.read_parquet(
        tables["windows"],
        columns=["site_id", "length", "clip_index", "shifted", "n_bases"],
        filters=[("length", "in", lengths)],
    )
    windows = windows[windows["site_id"].isin(population_ids)]
    if windows.duplicated(["site_id", "length"]).any():
        raise BaselineError(f"{rbp}: a site has two windows of one length")
    by_length = {int(L): part.set_index("site_id") for L, part in windows.groupby("length")}
    experiments = []
    for cell_line in sorted(sites["cell_line"].unique()):
        here = sites["cell_line"].to_numpy() == cell_line
        part = sites[here & in_population].reset_index(drop=True)
        ids = part["site_id"]
        margin, probability, prediction = {}, {}, {}
        for run in runs:
            if run not in wide["margin"].columns:
                raise BaselineError(f"{rbp} {cell_line}: no valid scores of {run}")
            margin[run] = wide["margin"][run].reindex(ids).to_numpy(np.float64)
            probability[run] = wide["probability"][run].reindex(ids).to_numpy(np.float64)
            prediction[run] = wide["prediction"][run].reindex(ids).to_numpy()
            if np.isnan(margin[run]).any() or np.isnan(probability[run]).any():
                raise BaselineError(
                    f"{rbp} {cell_line}: {int(np.isnan(margin[run]).sum())} population sites "
                    f"lack a valid score of {run}"
                )
            prediction[run] = prediction[run].astype(np.int8)
        window_parts = {}
        for length in lengths:
            if length not in by_length:
                raise BaselineError(f"{rbp} {cell_line}: no windows of {length} nt")
            aligned = by_length[length].reindex(ids)
            if aligned["clip_index"].isna().any():
                raise BaselineError(
                    f"{rbp} {cell_line}: {int(aligned['clip_index'].isna().sum())} population "
                    f"sites lack a window of {length} nt"
                )
            window_parts[length] = aligned.reset_index(drop=True)
        extra_part = sites[here & extra].reset_index(drop=True)
        extra_margin = {}
        for run in sensitivity_runs(cfg):
            values = wide["margin"][run].reindex(extra_part["site_id"]).to_numpy(np.float64)
            if np.isnan(values).any():
                raise BaselineError(f"{rbp} {cell_line}: sensitivity sites lack {run} scores")
            extra_margin[run] = values
        gene = np.searchsorted(universe, part["gene_id"].astype(str).to_numpy())
        gene = np.minimum(gene, len(universe) - 1)
        if not (universe[gene] == part["gene_id"].astype(str).to_numpy()).all():
            raise BaselineError(f"{rbp} {cell_line}: a gene is not in the gene universe")
        experiments.append(
            Experiment(
                rbp=rbp,
                cell_line=str(cell_line),
                sites=part,
                gene=gene,
                margin=margin,
                probability=probability,
                prediction=prediction,
                windows=window_parts,
                extra_sites=extra_part,
                extra_margin=extra_margin,
            )
        )
    return experiments


# ---------------------------------------------------------------------------------------------
# Feature strata of the class-specific error analysis
# ---------------------------------------------------------------------------------------------


def bin_labels(bounds: list[int]) -> list[str]:
    """Labels of the bins of :func:`bin_codes` (upper bounds inclusive, last bin open)."""
    labels, previous = [], None
    for bound in bounds:
        if previous is None:
            labels.append("0" if bound == 0 else f"<={bound}")
        elif bound == previous + 1:
            labels.append(str(bound))
        else:
            labels.append(f"{previous + 1}-{bound}")
        previous = bound
    labels.append(f">{bounds[-1]}")
    return labels


def bin_codes(values: np.ndarray, bounds: list[int]) -> np.ndarray:
    """Bin of each value: ``0`` for values <= bounds[0], ..., ``len(bounds)`` above the last."""
    return np.searchsorted(np.asarray(bounds), values, side="left")


def nearest_other_positive(sites: pd.DataFrame) -> np.ndarray:
    """Genomic distance from each site to the nearest other positive on its chromosome strand.

    Parameters
    ----------
    sites : pandas.DataFrame
        One experiment's population: ``chrom_col``, ``strand_col``, ``start_col``, ``label``.

    Returns
    -------
    numpy.ndarray
        ``[sites]`` distances in nt; ``inf`` if no other positive lies on that strand.
    """
    group = pd.factorize(sites["chrom_col"].astype(str) + sites["strand_col"].astype(str))[0]
    key = group.astype(np.int64) * _FAR + sites["start_col"].to_numpy(np.int64)
    positive = sites["label"].to_numpy() == 1
    pos_keys = np.sort(key[positive])
    if not len(pos_keys):
        return np.full(len(sites), np.inf)
    at = np.searchsorted(pos_keys, key)
    best = np.full(len(sites), np.inf)
    for shift in (-2, -1, 0, 1):  # neighbours on both sides; a positive skips itself
        index = at + shift
        ok = (index >= 0) & (index < len(pos_keys))
        candidate = np.full(len(sites), np.inf)
        candidate[ok] = np.abs(pos_keys[index[ok]] - key[ok]).astype(np.float64)
        same = candidate == 0
        candidate[same & positive] = np.inf  # the site itself
        candidate[candidate >= _FAR / 2] = np.inf  # another chromosome strand
        best = np.minimum(best, candidate)
    return best


def positives_in_window(sites: pd.DataFrame, window: pd.DataFrame, length: int) -> np.ndarray:
    """Other positives of the experiment inside each site's window (same gene sequence).

    The window of a site spans ``pos_col - clip_index`` to ``pos_col - clip_index + length - 1``
    of its gene's sequence (``clip_index``: the site's index in the window, not centred when the
    window was shifted at a gene end).
    """
    gene = pd.factorize(sites["gene_id"])[0].astype(np.int64)
    position = sites["pos_col"].to_numpy(np.int64)
    positive = sites["label"].to_numpy() == 1
    start = position - window["clip_index"].to_numpy(np.int64)
    key = gene * _FAR + position
    pos_keys = np.sort(key[positive])
    low = np.searchsorted(pos_keys, gene * _FAR + start, side="left")
    high = np.searchsorted(pos_keys, gene * _FAR + start + length - 1, side="right")
    return high - low - positive.astype(np.int64)


def site_features(
    experiment: Experiment, length: int, bins: DictConfig
) -> dict[str, tuple[np.ndarray, list[str]]]:
    """Stratum code and stratum labels of every feature of :data:`FEATURES`, at one length.

    Parameters
    ----------
    experiment : Experiment
        Its sites and windows.
    length : int
        Window length of the run (for :data:`LENGTH_FEATURES`).
    bins : DictConfig
        ``baseline.strata.bins``: upper bounds of the bins of the counted features.

    Returns
    -------
    dict
        Feature name to (``[sites]`` codes, labels of the codes).
    """
    sites = experiment.sites
    out: dict[str, tuple[np.ndarray, list[str]]] = {}
    for name, column in (("region", "region_col"), ("centre_base", "centre_base")):
        codes, labels = pd.factorize(sites[column].astype(str), sort=True)
        out[name] = (codes, [str(v) for v in labels])
    gene_type = sites["gene_type"].astype(str).to_numpy()
    kinds = ["protein_coding", "lncRNA", "other"]
    out["gene_type"] = (
        np.select([gene_type == "protein_coding", gene_type == "lncRNA"], [0, 1], 2),
        kinds,
    )
    for name, values in (
        # sites of the cell in the population (a subset can break a stage-1 cell)
        ("cell_size", sites.groupby("match_cell")["site_id"].transform("size").to_numpy()),
        ("gene_sites", sites.groupby("gene_id")["site_id"].transform("size").to_numpy()),
    ):
        bounds = [int(v) for v in bins[name]]
        out[name] = (bin_codes(values, bounds), bin_labels(bounds))
    bounds = [int(v) for v in bins.nearest_positive]
    distance = nearest_other_positive(sites)
    codes = np.where(
        np.isfinite(distance), bin_codes(np.nan_to_num(distance), bounds), len(bounds) + 1
    )
    out["nearest_positive"] = (codes, [*bin_labels(bounds), "none"])
    window = experiment.windows[length]
    out["shifted"] = (window["shifted"].to_numpy(bool).astype(np.int64), ["no", "yes"])
    out["n_content"] = ((window["n_bases"].to_numpy() > 0).astype(np.int64), ["none", "any"])
    bounds = [int(v) for v in bins.positives_in_window]
    count = positives_in_window(sites, window, length)
    out["positives_in_window"] = (bin_codes(count, bounds), bin_labels(bounds))
    return out


def stratum_metrics(
    margin: np.ndarray,
    probability: np.ndarray,
    prediction: np.ndarray,
    label: np.ndarray,
    codes: np.ndarray,
    n_strata: int,
    block: np.ndarray,
    local_gene: np.ndarray,
    strata: Strata,
    min_sites: int,
    min_genes: int = 1,
) -> tuple[np.ndarray, np.ndarray]:
    """Counts and :data:`STRATUM_METRICS` of every stratum of one feature.

    Parameters
    ----------
    margin, probability, prediction, label : numpy.ndarray
        ``[sites]`` of one run and experiment.
    codes : numpy.ndarray
        ``[sites]`` stratum of each site, in ``range(n_strata)``.
    n_strata : int
        Number of strata.
    block : numpy.ndarray
        ``[rows, genes]`` gene weights (row 0: ones for the point estimate).
    local_gene : numpy.ndarray
        ``[sites]`` column of ``block``.
    strata : Strata
        The cells (for the within-cell concordance among the stratum's sites).
    min_sites, min_genes : int
        A class's metrics need this many sites, from at least ``min_genes`` genes, of the class
        in the stratum (fewer genes leave the gene bootstrap with empty or near-empty
        replicates); the AUROC, the within-cell concordance (primary weighting, among the
        stratum's sites only) and the fraction predicted positive need it of both classes.

    Returns
    -------
    counts, values : numpy.ndarray
        ``counts`` ``[strata, 6]``: positives, negatives, TP, FN, TN, FP; ``values``
        ``[strata, metrics, rows]`` (NaN where a stratum is too small).
    """
    positive = label == 1
    hit = prediction == 1
    weights = block[:, local_gene]
    cell, n_cells = strata.codes["cell"], max(strata.counts["cell"], 1)
    counts = np.zeros((n_strata, 6), np.int64)
    values = np.full((n_strata, len(STRATUM_METRICS), weights.shape[0]), np.nan)
    index = {name: k for k, name in enumerate(STRATUM_METRICS)}
    for k in range(n_strata):
        here = codes == k
        pos, neg = here & positive, here & ~positive
        n_pos, n_neg = int(pos.sum()), int(neg.sum())
        counts[k] = (
            n_pos,
            n_neg,
            (pos & hit).sum(),
            (pos & ~hit).sum(),
            (neg & ~hit).sum(),
            (neg & hit).sum(),
        )
        pos_ok = n_pos >= min_sites and np.unique(local_gene[pos]).size >= min_genes
        neg_ok = n_neg >= min_sites and np.unique(local_gene[neg]).size >= min_genes
        if pos_ok:
            wp = weights[:, pos]
            total = wp.sum(1)
            with np.errstate(invalid="ignore", divide="ignore"):
                values[k, index["tpr"]] = (wp @ hit[pos].astype(np.float64)) / total
                values[k, index["mean_margin_pos"]] = (wp @ margin[pos]) / total
                values[k, index["mean_probability_pos"]] = (wp @ probability[pos]) / total
        if neg_ok:
            wn = weights[:, neg]
            total = wn.sum(1)
            with np.errstate(invalid="ignore", divide="ignore"):
                values[k, index["tnr"]] = (wn @ (~hit[neg]).astype(np.float64)) / total
                values[k, index["mean_margin_neg"]] = (wn @ margin[neg]) / total
                values[k, index["mean_probability_neg"]] = (wn @ probability[neg]) / total
        if pos_ok and neg_ok:
            w = weights[:, here]
            values[k, index["auroc"]] = m.weighted_auroc(margin[here], label[here], w)
            with np.errstate(invalid="ignore", divide="ignore"):
                values[k, index["predicted_positive"]] = (w @ hit[here].astype(np.float64)) / w.sum(
                    1
                )
            values[k, index["margin_gap"]] = (
                values[k, index["mean_margin_pos"]] - values[k, index["mean_margin_neg"]]
            )
            right, _ = m.group_terms(margin[here], label[here], cell[here], n_cells)
            pos_c = np.bincount(cell[here], weights=positive[here], minlength=n_cells)
            neg_c = np.bincount(cell[here], weights=~positive[here], minlength=n_cells)
            both = (pos_c > 0) & (neg_c > 0)
            if both.any():
                num = np.divide(right, neg_c, out=np.zeros(n_cells), where=both)
                values[k, index["concordance_cell"]] = m.nested_concordance(
                    num, np.where(both, pos_c, 0.0), strata.gene_of["cell"], block
                )
    return counts, values


# ---------------------------------------------------------------------------------------------
# One run of one experiment
# ---------------------------------------------------------------------------------------------


@dataclass
class Strata:
    """Codes of the sites' strata at each level, their genes, and the two-site cells.

    Attributes
    ----------
    region : numpy.ndarray
        ``[sites]`` region code.
    codes : dict
        Per nested level, ``[sites]`` stratum codes (``pair``: -1 outside the two-site cells).
    counts : dict
        Per nested level, the number of strata.
    gene_of : dict
        Per nested level, ``[strata]`` local gene column.
    positives, negatives : dict
        Per nested level, ``[strata]`` counts of positives and negatives.
    pair_sites : numpy.ndarray
        ``[pairs, 2]``: row of the positive, row of the negative of each two-site cell.
    broken_pairs : int
        Two-site cells of stage 1 with a site outside the population (left out).
    """

    region: np.ndarray
    codes: dict[str, np.ndarray]
    counts: dict[str, int]
    gene_of: dict[str, np.ndarray]
    positives: dict[str, np.ndarray]
    negatives: dict[str, np.ndarray]
    pair_sites: np.ndarray
    broken_pairs: int


def build_strata(experiment: Experiment, local_gene: np.ndarray) -> Strata:
    """The strata of every level for one experiment (independent of the run).

    A two-site cell counts as a pair only if both its sites are in the population (the flag of
    stage 1 was set on all sites); the others are counted as broken.

    Parameters
    ----------
    experiment : Experiment
        Its sites.
    local_gene : numpy.ndarray
        Each site's gene as a column of the experiment's gene block.

    Returns
    -------
    Strata

    Raises
    ------
    BaselineError
        If a stratum nested in genes spans two genes.
    """
    sites = experiment.sites
    label = sites["label"].to_numpy()
    region = pd.factorize(sites["region_col"])[0]
    gene_region = pd.factorize(pd.Series(local_gene).astype(str) + "|" + sites["region_col"])[0]
    cell = pd.factorize(sites["match_cell"])[0]
    size = np.bincount(cell)
    cell_pos = np.bincount(cell, weights=label == 1)
    flagged = sites["unambiguous_pair"].to_numpy(bool)
    in_pair = flagged & (size[cell] == 2) & (cell_pos[cell] == 1)
    broken = int(np.unique(cell[flagged & ~in_pair]).size)
    pair = np.full(len(sites), -1)
    pair[in_pair] = pd.factorize(sites.loc[in_pair, "match_cell"])[0]
    codes = {"gene": local_gene, "gene_region": gene_region, "cell": cell, "pair": pair}
    counts, gene_of, positives, negatives = {}, {}, {}, {}
    for level, code in codes.items():
        used = code >= 0
        count = int(code.max()) + 1 if used.any() else 0
        first = np.full(count, -1)
        first[code[used][::-1]] = local_gene[used][::-1]  # gene of each stratum's first site
        spans = np.bincount(code[used], minlength=count) != np.bincount(
            code[used], weights=(local_gene[used] == first[code[used]]), minlength=count
        )
        if spans.any():
            raise BaselineError(
                f"{experiment.rbp} {experiment.cell_line}: {int(spans.sum())} {level} strata "
                "span two genes"
            )
        counts[level], gene_of[level] = count, first
        positives[level] = np.bincount(code[used], weights=label[used] == 1, minlength=count)
        negatives[level] = np.bincount(code[used], weights=label[used] == 0, minlength=count)
    rows = np.flatnonzero(in_pair)
    order = np.lexsort((-label[rows], pair[rows]))  # by pair, positive first
    rows = rows[order].reshape(-1, 2) if len(rows) else np.zeros((0, 2), int)
    return Strata(
        region=region,
        codes=codes,
        counts=counts,
        gene_of=gene_of,
        positives=positives,
        negatives=negatives,
        pair_sites=rows,
        broken_pairs=broken,
    )


def level_terms(
    margin: np.ndarray, label: np.ndarray, strata: Strata
) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Per nested level, the numerator and denominator of each stratum for both weightings.

    Returns
    -------
    dict
        ``<level>``: (concordant pairs / negatives, positives) of strata with both labels: the
        primary weighting, one unit per positive; ``<level>_pairs``: (concordant pairs, pairs).
        For ``pair`` both weightings are the same.
    """
    terms = {}
    for level in NESTED:
        if level == "pair":
            terms["pair"] = _pair_terms(margin, label, strata)
            continue
        code = strata.codes[level]
        right, pairs = m.group_terms(margin, label, code, max(strata.counts[level], 1))
        neg = strata.negatives[level]
        both = (strata.positives[level] > 0) & (neg > 0)
        per_negative = np.divide(right, neg, out=np.zeros_like(right), where=both)
        terms[level] = (per_negative, np.where(both, strata.positives[level], 0.0))
        terms[f"{level}_pairs"] = (right, pairs)
    return terms


def replicate_metrics(
    margin: np.ndarray,
    probability: np.ndarray,
    prediction: np.ndarray,
    label: np.ndarray,
    strata: Strata,
    terms: dict[str, tuple[np.ndarray, np.ndarray]],
    local_gene: np.ndarray,
    block: np.ndarray,
    high_confidence: dict[str, float],
    rank_share: float,
    start: dict[str, float] | None = None,
) -> dict[str, np.ndarray]:
    """The :data:`REPLICATED` metrics of one run under rows of gene weights.

    Parameters
    ----------
    margin, probability, prediction, label : numpy.ndarray
        ``[sites]`` of one run and experiment.
    strata : Strata
        :func:`build_strata`.
    terms : dict
        :func:`level_terms` of this run.
    local_gene : numpy.ndarray
        ``[sites]`` column of ``block``.
    block : numpy.ndarray
        ``[rows, genes]`` gene weights (ones for the point estimate).
    high_confidence : dict
        ``false_positive``: probability at or above which a negative predicted positive is a
        high-confidence error; ``false_negative``: at or below which a positive is.
    rank_share : float
        ``baseline.high_confidence.quantile``: the top and bottom sets of the rank rule hold
        this share of the row's weight, by margin (label-free, re-estimated in every row; a tie
        block cut by the edge enters by the fraction that fills the set). Negatives in the top
        set are ``top_scored_neg``, positives in the bottom set ``bottom_scored_pos``.
    start : dict, optional
        The unit-weight fit (``calibration_offset``, ``_calibration_intercept``,
        ``calibration_slope``): starting values of the calibration fits.

    Returns
    -------
    dict of str to numpy.ndarray
        ``[rows]`` per metric (and ``_calibration_intercept``, the free fit's intercept).
    """
    block = np.asarray(block, dtype=np.float64)
    rows_n = block.shape[0]
    weights = block[:, local_gene]
    positive = label == 1
    w_pos, w_neg = weights[:, positive], weights[:, ~positive]
    out: dict[str, np.ndarray] = {}
    out["auroc"] = m.weighted_auroc(margin, label, weights)
    out["auprc"] = m.weighted_average_precision(margin, label, weights)
    out["brier"] = m.weighted_mean((probability - label) ** 2, weights)
    counts = m.confusion_counts(label, prediction, weights)
    out |= m.class_rates(**counts)
    out["high_conf_fp_rate"] = m.weighted_mean(
        probability[~positive] >= high_confidence["false_positive"], w_neg
    )
    out["high_conf_fn_rate"] = m.weighted_mean(
        probability[positive] <= high_confidence["false_negative"], w_pos
    )
    top_pos, top_neg = m.top_share(margin, label, weights, rank_share)
    bottom_pos, bottom_neg = m.top_share(-margin, label, weights, rank_share)
    with np.errstate(invalid="ignore", divide="ignore"):
        out["top_scored_neg_rate"] = top_neg / w_neg.sum(1)
        out["bottom_scored_pos_rate"] = bottom_pos / w_pos.sum(1)
        out["top_decile_precision"] = top_pos / (top_pos + top_neg)
        out["bottom_decile_npv"] = bottom_neg / (bottom_pos + bottom_neg)
    offset_start = slope_start = None
    if start is not None:
        offset_start = (start["calibration_offset"], 1.0)
        slope_start = (start["_calibration_intercept"], start["calibration_slope"])
    out["calibration_offset"] = m.weighted_logistic(
        margin, label, weights, fixed_slope=1.0, start=offset_start
    )[0]
    out["_calibration_intercept"], out["calibration_slope"] = m.weighted_logistic(
        margin, label, weights, start=slope_start
    )
    out["mean_probability"] = m.weighted_mean(probability, weights)
    out["mean_probability_pos"] = m.weighted_mean(probability[positive], w_pos)
    out["mean_probability_neg"] = m.weighted_mean(probability[~positive], w_neg)
    out["probability_gap"] = out["mean_probability_pos"] - out["mean_probability_neg"]
    out["mean_margin"] = m.weighted_mean(margin, weights)
    out["mean_margin_pos"] = m.weighted_mean(margin[positive], w_pos)
    out["mean_margin_neg"] = m.weighted_mean(margin[~positive], w_neg)
    out["margin_gap"] = out["mean_margin_pos"] - out["mean_margin_neg"]
    out["sd_margin"] = m.weighted_sd(margin, weights)
    out["sd_probability"] = m.weighted_sd(probability, weights)
    for score, values in (("margin", margin), ("probability", probability)):
        for group, mask, w in (("pos", positive, w_pos), ("neg", ~positive, w_neg)):
            out[f"sd_{score}_{group}"] = m.weighted_sd(values[mask], w)
            q = m.weighted_quantiles(values[mask], w, tuple(CLASS_QUANTILES.values()))
            for j, stat in enumerate(CLASS_QUANTILES):
                out[f"{stat}_{score}_{group}"] = q[:, j]
    out["concordance_global"] = out["auroc"]
    right = pairs = per_negative = pos_weight = 0.0
    for code in range(int(strata.region.max()) + 1 if len(strata.region) else 0):
        rows = strata.region == code
        r, p = m.concordant_mass(margin[rows], label[rows], weights[:, rows])
        neg = weights[:, rows & ~positive].sum(1)
        pos = weights[:, rows & positive].sum(1)
        both = (pos > 0) & (neg > 0)
        right, pairs = right + r, pairs + p
        per_negative = per_negative + np.divide(r, neg, out=np.zeros(rows_n), where=both)
        pos_weight = pos_weight + np.where(both, pos, 0.0)
    out["concordance_region"] = np.divide(
        per_negative, pos_weight, out=np.full(rows_n, np.nan), where=np.asarray(pos_weight) > 0
    )
    out["concordance_region_pairs"] = np.divide(
        right, pairs, out=np.full(rows_n, np.nan), where=np.asarray(pairs) > 0
    )
    for level in NESTED:
        num, den = terms[level]
        out[f"concordance_{level}"] = m.nested_concordance(num, den, strata.gene_of[level], block)
        if level != "pair":
            num, den = terms[f"{level}_pairs"]
            out[f"concordance_{level}_pairs"] = m.nested_concordance(
                num, den, strata.gene_of[level], block
            )
    # matched outcome of a positive and a random negative of its cell (closed form per cell)
    cell = strata.codes["cell"]
    n_cells = max(strata.counts["cell"], 1)
    hit = prediction == 1
    tp = np.bincount(cell, weights=positive & hit, minlength=n_cells)
    fn = np.bincount(cell, weights=positive & ~hit, minlength=n_cells)
    tn = np.bincount(cell, weights=~positive & ~hit, minlength=n_cells)
    fp = np.bincount(cell, weights=~positive & hit, minlength=n_cells)
    n_pos, n_neg = tp + fn, tn + fp
    both = (n_pos > 0) & (n_neg > 0)
    den = np.where(both, n_pos, 0.0)
    safe = np.where(both, n_neg, 1.0)
    for outcome, num in zip(
        PAIR_OUTCOMES,
        (tp * tn / safe, tp * fp / safe, fn * tn / safe, fn * fp / safe),
        strict=True,
    ):
        out[f"cell_{outcome}"] = m.nested_concordance(
            np.where(both, num, 0.0), den, strata.gene_of["cell"], block
        )
    pos_rows, neg_rows = strata.pair_sites[:, 0], strata.pair_sites[:, 1]
    if len(pos_rows):
        pair_block = block[:, local_gene[pos_rows]]  # [rows, pairs]: weight of the pair's gene
        right_pos = prediction[pos_rows] == 1
        right_neg = prediction[neg_rows] == 0
        indicators = np.stack(
            [
                right_pos & right_neg,
                right_pos & ~right_neg,
                ~right_pos & right_neg,
                ~right_pos & ~right_neg,
            ],
            axis=1,
        ).astype(np.float64)
        total = pair_block.sum(1)
        cells = pair_block @ indicators  # [rows, 4] weighted counts of the 2 x 2 table
        with np.errstate(invalid="ignore", divide="ignore"):
            fractions = cells / total[:, None]
            out["pair_tpr"] = (pair_block @ right_pos.astype(np.float64)) / total
            out["pair_tnr"] = (pair_block @ right_neg.astype(np.float64)) / total
        for k, outcome in enumerate(PAIR_OUTCOMES):
            out[f"pair_{outcome}"] = fractions[:, k]
        # association of the two members' outcomes, against the pairs' own marginals
        out["pair_both_right_excess"] = out["pair_both_right"] - out["pair_tpr"] * out["pair_tnr"]
        a, b, c, d = (cells[:, k] + 0.5 for k in range(4))
        out["pair_log_odds_ratio"] = np.log(a * d / (b * c))
    else:
        for name in (
            *(f"pair_{o}" for o in PAIR_OUTCOMES),
            "pair_tpr",
            "pair_tnr",
            "pair_both_right_excess",
            "pair_log_odds_ratio",
        ):
            out[name] = np.full(rows_n, np.nan)
    return out


def pair_differences(
    margin: np.ndarray, label: np.ndarray, groups: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Every positive-negative pair within a group: rows of the positive and of the negative.

    Parameters
    ----------
    margin : numpy.ndarray
        ``[sites]`` (only its length is used).
    label, groups : numpy.ndarray
        ``[sites]``; ``groups`` are codes ``>= 0``.

    Returns
    -------
    positive_rows, negative_rows : numpy.ndarray
        One entry per pair.
    """
    positive = label == 1
    neg_rows = np.flatnonzero(~positive)
    neg_rows = neg_rows[np.argsort(groups[neg_rows], kind="stable")]
    count = int(groups.max()) + 1 if len(groups) else 0
    neg_count = np.bincount(groups[neg_rows], minlength=count)
    neg_start = np.r_[0, np.cumsum(neg_count)[:-1]]
    pos_rows = np.flatnonzero(positive)
    repeat = neg_count[groups[pos_rows]]
    left = np.repeat(pos_rows, repeat)
    offset = np.arange(repeat.sum()) - np.repeat(np.cumsum(repeat) - repeat, repeat)
    right = neg_rows[np.repeat(neg_start[groups[pos_rows]], repeat) + offset]
    assert len(left) == len(right) == len(margin[left])
    return left, right


def concentration(strata: Strata, level: str, weights: np.ndarray) -> dict[str, float]:
    """How concentrated a level's weight is: effective strata and genes, top gene's share.

    ``weights`` are the strata's weights in the concordance (positives for the primary value,
    positives x negatives for the pair-pooled one).
    """
    genes = strata.gene_of[level]
    used = weights > 0
    per_gene = np.bincount(genes[used], weights=weights[used]) if used.any() else np.zeros(0)
    total = float(per_gene.sum())
    return {
        "effective_strata": m.kish_effective(weights[used]),
        "effective_genes": m.kish_effective(per_gene),
        "top_gene_share": float(per_gene.max() / total) if total > 0 else np.nan,
    }


def experiment_extras(
    experiment: Experiment,
    run: str,
    strata: Strata,
    terms: dict[str, tuple[np.ndarray, np.ndarray]],
    high_confidence: dict[str, float],
    rank_share: float,
    length: int,
    prediction: np.ndarray | None = None,
) -> tuple[dict[str, Any], list[dict[str, Any]], pd.DataFrame, pd.DataFrame]:
    """Point-only results of one run and experiment.

    Parameters
    ----------
    experiment, run, strata, terms, high_confidence, rank_share
        As for :func:`replicate_metrics`.
    length : int
        The run's window length: two-site cells closer than this have overlapping windows.
    prediction : numpy.ndarray, optional
        The predictions scored (default: stage 1's, the original rule).

    Returns
    -------
    extras, distributions, site_outcomes, pairs
        ``extras``: counts, score spread, ties, overlap, concentration of the levels,
        within-cell differences (each positive one unit: a pair weighs 1 / the negatives of its
        cell), within-pair rank correlation (all pairs, and pairs with windows apart);
        ``distributions``: one row per class and score; ``site_outcomes`` and ``pairs`` as in
        the module docstring.
    """
    margin, probability = experiment.margin[run], experiment.probability[run]
    if prediction is None:
        prediction = experiment.prediction[run]
    label = experiment.sites["label"].to_numpy()
    positive = label == 1
    outcome = (2 * label + prediction).astype(np.int8)
    threshold_rule = (margin >= 0.0).astype(np.int8)
    extras: dict[str, Any] = {
        "n_sites": len(label),
        "n_pos": int(positive.sum()),
        "n_neg": int((~positive).sum()),
        "n_genes": int(np.unique(experiment.gene).size),
        "n_cells": strata.counts["cell"],
        "n_pairs": len(strata.pair_sites),
        "broken_pairs": strata.broken_pairs,
    }
    for k, name in enumerate(OUTCOMES):
        extras[name.lower()] = int((outcome == k).sum())
    hc_fp = (~positive) & (probability >= high_confidence["false_positive"])
    hc_fn = positive & (probability <= high_confidence["false_negative"])
    top = m.top_membership(margin, rank_share)
    bottom = m.top_membership(-margin, rank_share)
    rank_fp = np.where(positive, 0.0, top)
    rank_fn = np.where(positive, bottom, 0.0)
    high_cut = float(margin[top > 0].min()) if (top > 0).any() else np.nan
    low_cut = float(margin[bottom > 0].max()) if (bottom > 0).any() else np.nan
    _, tie_counts = np.unique(margin, return_counts=True)
    extras |= {
        "high_conf_fp": int(hc_fp.sum()),
        "high_conf_fn": int(hc_fn.sum()),
        "top_scored_neg": float(rank_fp.sum()),
        "bottom_scored_pos": float(rank_fn.sum()),
        "rank_cut_low": low_cut,
        "rank_cut_high": high_cut,
        # share of the experiment's sites tied at each edge (they enter the set fractionally)
        "rank_tie_low": float(np.mean(margin == low_cut)) if len(margin) else np.nan,
        "rank_tie_high": float(np.mean(margin == high_cut)) if len(margin) else np.nan,
        "modal_tie_share": float(tie_counts.max() / len(margin)) if len(margin) else np.nan,
        "zero_margin_sites": int((margin == 0).sum()),
        # P1's prediction against margin >= 0 (p >= 0.5): 0 if the original rule holds
        "prediction_rule_mismatch": int((experiment.prediction[run] != threshold_rule).sum()),
    }
    for name, values in (("margin", margin), ("probability", probability)):
        q25, q75 = np.quantile(values, [0.25, 0.75])
        extras[f"iqr_{name}"] = float(q75 - q25)
        extras[f"distinct_{name}"] = int(np.unique(values).size)
    extras["overlap_margin"] = m.overlap_coefficient(margin[positive], margin[~positive])
    extras["abs_auroc"] = float(
        abs(float(m.weighted_auroc(margin, label, np.ones(len(label)))) - 0.5)
    )
    extras["tied_global"] = m.tied_share(margin, label)
    extras["tied_cell"] = m.tied_share(margin, label, strata.codes["cell"])
    for level in NESTED:
        den = terms[level][1]
        extras[f"strata_{level}"] = int((den > 0).sum())
        extras[f"positives_{level}"] = float(den.sum())
        if level != "pair":
            pairs = terms[f"{level}_pairs"][1]
            extras[f"pairs_{level}"] = float(pairs.sum())
            for weighting, w in (("", den), ("_pairs", pairs)):
                for key, value in concentration(strata, level, w).items():
                    extras[f"{key}_{level}{weighting}"] = value
    extras["strata_region"] = int(np.unique(strata.region).size)
    left, right_rows = pair_differences(margin, label, strata.codes["cell"])
    delta = margin[left] - margin[right_rows]
    extras["cell_delta_pairs"] = len(delta)
    if len(delta):
        unit = 1.0 / strata.negatives["cell"][strata.codes["cell"][left]]  # each positive: 1
        q = m.weighted_quantiles(delta, unit, (0.25, 0.5, 0.75))[0]
        extras |= {
            "cell_delta_mean": float(np.average(delta, weights=unit)),
            "cell_delta_q25": float(q[0]),
            "cell_delta_median": float(q[1]),
            "cell_delta_q75": float(q[2]),
            "cell_delta_positive": float(np.average(delta > 0, weights=unit)),
            "cell_delta_tied": float(np.average(delta == 0, weights=unit)),
        }
    pos_rows, neg_rows = strata.pair_sites[:, 0], strata.pair_sites[:, 1]
    start = experiment.sites["start_col"].to_numpy(np.int64)
    distance = np.abs(start[pos_rows] - start[neg_rows])
    apart = distance >= length
    extras["pairs_overlapping"] = int((~apart).sum())
    extras["tied_pair"] = (
        float(np.mean(margin[pos_rows] == margin[neg_rows])) if len(pos_rows) else np.nan
    )
    for name, keep in (
        ("pair_spearman", np.ones(len(pos_rows), bool)),
        ("pair_spearman_apart", apart),
    ):
        if keep.sum() > 2:
            extras[name] = float(
                pd.Series(margin[pos_rows][keep]).corr(
                    pd.Series(margin[neg_rows][keep]), method="spearman"
                )
            )
    distributions = []
    for group, mask in (
        ("all", np.ones_like(positive)),
        ("positive", positive),
        ("negative", ~positive),
    ):
        for name, values in (("probability", probability), ("margin", margin)):
            v = values[mask]
            row = {
                "class": group,
                "score": name,
                "n": int(mask.sum()),
                "mean": float(v.mean()),
                "sd": float(v.std()),
            }
            # inverted CDF, as the replicated quantiles (metrics.weighted_quantiles)
            row |= {
                k: float(np.quantile(v, q, method="inverted_cdf")) for k, q in QUANTILES.items()
            }
            distributions.append(row)
    site_outcomes = pd.DataFrame(
        {
            "site_id": experiment.sites["site_id"].to_numpy(),
            "run": run,
            "outcome": pd.Categorical.from_codes(outcome, categories=list(OUTCOMES)),
            "high_confidence_error": hc_fp | hc_fn,
            "rank_error": (rank_fp + rank_fn).astype(np.float32),
            "cell_concordance": m.site_concordance(margin, label, strata.codes["cell"]).astype(
                np.float32
            ),
            "gene_concordance": m.site_concordance(margin, label, strata.codes["gene"]).astype(
                np.float32
            ),
        }
    )
    sites = experiment.sites
    d = margin[pos_rows] - margin[neg_rows]
    right_pos, right_neg = prediction[pos_rows] == 1, prediction[neg_rows] == 0
    pair_code = 2 * (~right_pos) + (~right_neg)  # both_right, positive_only, negative_only, ...
    spread = float(margin.std())
    pairs_table = pd.DataFrame(
        {
            "match_cell": sites["match_cell"].to_numpy()[pos_rows],
            "positive_site": sites["site_id"].to_numpy()[pos_rows],
            "negative_site": sites["site_id"].to_numpy()[neg_rows],
            "run": run,
            "distance": distance.astype(np.int64),
            "margin_pos": margin[pos_rows].astype(np.float32),
            "margin_neg": margin[neg_rows].astype(np.float32),
            "delta": d.astype(np.float32),
            "delta_std": (d / spread if spread > 0 else np.full(len(d), np.nan)).astype(np.float32),
            "ranked_right": np.where(d > 0, 1.0, np.where(d == 0, 0.5, 0.0)).astype(np.float32),
            "outcome": pd.Categorical.from_codes(pair_code, categories=list(PAIR_OUTCOMES)),
        }
    )
    return extras, distributions, site_outcomes, pairs_table


def analyse_experiment(
    experiment: Experiment, weights: np.ndarray, cfg: DictConfig
) -> dict[str, Any]:
    """Every result of one experiment, for every run.

    Parameters
    ----------
    experiment : Experiment
        From :func:`load_experiments`.
    weights : numpy.ndarray
        ``[resamples, universe]`` gene weights (:func:`gene_weights`).
    cfg : DictConfig
        Config of the ``failure_analysis`` task.

    Returns
    -------
    dict
        ``metrics`` (rows), ``replicates`` (``[runs, metrics, resamples]``), ``distributions``,
        ``concordance`` (rows), ``site_outcomes``, ``pairs`` (frames), ``sensitivity`` (rows),
        ``strata`` (rows) and ``strata_replicates`` (``[rows, metrics, strata resamples]``).
    """
    b = cfg.baseline
    high_confidence = {k: float(b.high_confidence[k]) for k in ("false_positive", "false_negative")}
    quantile = float(b.high_confidence.quantile)
    genes, local_gene = np.unique(experiment.gene, return_inverse=True)
    block = weights[:, genes]
    ones = np.ones((1, len(genes)))
    strata_block = np.vstack([ones, block[: strata_resamples(cfg)]]).astype(np.float64)
    strata = build_strata(experiment, local_gene)
    label = experiment.sites["label"].to_numpy()
    runs = list(experiment.margin)
    lengths = run_lengths(cfg)
    features = {L: site_features(experiment, L, b.strata.bins) for L in experiment.windows}
    chunk = int(b.get("chunk", 250))
    replicates = np.full((len(runs), len(REPLICATED), weights.shape[0]), np.nan, np.float32)
    rows, distributions, concordance, outcomes, pairs, sensitivity = [], [], [], [], [], []
    strata_rows, strata_values = [], []
    for r, run in enumerate(runs):
        margin = experiment.margin[run]
        probability, prediction = experiment.probability[run], experiment.prediction[run]
        if b.threshold != 0.0:
            prediction = (margin >= float(b.threshold)).astype(np.int8)
        terms = level_terms(margin, label, strata)
        args = (margin, probability, prediction, label, strata, terms, local_gene)
        point = replicate_metrics(*args, ones, high_confidence, quantile)
        start = {
            k: float(point[k][0])
            for k in ("calibration_offset", "_calibration_intercept", "calibration_slope")
        }
        for first in range(0, block.shape[0], chunk):
            values = replicate_metrics(
                *args, block[first : first + chunk], high_confidence, quantile, start
            )
            replicates[r, :, first : first + chunk] = np.stack([values[k] for k in REPLICATED])
        extras, dist, site_outcomes, pair_rows = experiment_extras(
            experiment, run, strata, terms, high_confidence, quantile, lengths[run], prediction
        )
        extras["calibration_undefined"] = int(
            np.isnan(replicates[r, REPLICATED.index("calibration_offset")]).sum()
            + np.isnan(replicates[r, REPLICATED.index("calibration_slope")]).sum()
        )
        key = {"run": run, "rbp": experiment.rbp, "cell_line": experiment.cell_line}
        rows.append(key | {k: float(point[k][0]) for k in REPLICATED} | extras)
        distributions += [key | row for row in dist]
        for level in LEVELS:
            if level in NESTED:
                den = terms[level][1]
                strata_n, positives_n = int((den > 0).sum()), float(den.sum())
                pairs_n = (
                    float(terms[f"{level}_pairs"][1].sum()) if level != "pair" else positives_n
                )
            elif level == "region":
                strata_n, positives_n, pairs_n = int(np.unique(strata.region).size), np.nan, np.nan
            else:
                strata_n = 1
                positives_n = float((label == 1).sum())
                pairs_n = positives_n * float((label == 0).sum())
            concordance.append(
                key
                | {
                    "level": level,
                    "strata": strata_n,
                    "positives": positives_n,
                    "pairs": pairs_n,
                    "value": float(point[f"concordance_{level}"][0]),
                    "value_pairs": float(point[f"concordance_{level}_pairs"][0])
                    if level in POOLED
                    else float(point[f"concordance_{level}"][0]),
                }
            )
        outcomes.append(site_outcomes)
        pairs.append(pair_rows)
        for feature, (codes, labels) in features[lengths[run]].items():
            counts, values = stratum_metrics(
                margin,
                probability,
                prediction,
                label,
                codes,
                len(labels),
                strata_block,
                local_gene,
                strata,
                int(b.strata.min_sites),
                int(b.strata.get("min_genes", 1)),
            )
            for k, stratum in enumerate(labels):
                here = codes == k
                strata_rows.append(
                    key
                    | {
                        "feature": feature,
                        "stratum": stratum,
                        "order": k,
                        "n_genes": int(np.unique(local_gene[here]).size),
                        "n_pos": int(counts[k, 0]),
                        "n_neg": int(counts[k, 1]),
                        "tp": int(counts[k, 2]),
                        "fn": int(counts[k, 3]),
                        "tn": int(counts[k, 4]),
                        "fp": int(counts[k, 5]),
                    }
                    | {name: float(values[k, j, 0]) for j, name in enumerate(STRATUM_METRICS)}
                )
                strata_values.append(values[k, :, 1:].astype(np.float32))
        if run in experiment.extra_margin:
            both_margin = np.r_[margin, experiment.extra_margin[run]]
            both_label = np.r_[label, experiment.extra_sites["label"].to_numpy()]
            sensitivity.append(
                key
                | {
                    "population_auroc": float(point["auroc"][0]),
                    "sensitivity_auroc": float(
                        m.weighted_auroc(both_margin, both_label, np.ones(len(both_label)))
                    ),
                    "extra_sites": len(experiment.extra_sites),
                }
            )
    return {
        "runs": runs,
        "metrics": rows,
        "replicates": replicates,
        "distributions": distributions,
        "concordance": concordance,
        "site_outcomes": pd.concat(outcomes, ignore_index=True),
        "pairs": pd.concat(pairs, ignore_index=True),
        "sensitivity": sensitivity,
        "strata": strata_rows,
        "strata_replicates": np.stack(strata_values) if strata_values else np.zeros((0, 0, 0)),
    }


def _pair_terms(
    margin: np.ndarray, label: np.ndarray, strata: Strata
) -> tuple[np.ndarray, np.ndarray]:
    """``group_terms`` of the two-site cells (one positive and one negative each)."""
    count = strata.counts["pair"]
    right, pairs = np.zeros(count), np.zeros(count)
    if count:
        pos_rows, neg_rows = strata.pair_sites[:, 0], strata.pair_sites[:, 1]
        codes = strata.codes["pair"][pos_rows]
        d = margin[pos_rows] - margin[neg_rows]
        right[codes] = np.where(d > 0, 1.0, np.where(d == 0, 0.5, 0.0))
        pairs[codes] = 1.0
    return right, pairs


# ---------------------------------------------------------------------------------------------
# One RBP, all RBPs
# ---------------------------------------------------------------------------------------------


def baseline_rbps(cfg: DictConfig) -> list[str]:
    """The RBPs of the stage-1 sites, sorted (``baseline.rbp_index`` counts these)."""
    names = pd.read_parquet(unify_tables(cfg)["sites"], columns=["RBP"])["RBP"]
    return sorted(names.astype(str).unique())


def baseline_rbp(cfg: DictConfig, rbp: str, overwrite: bool = False) -> Path:
    """Every result of one RBP, written to ``<baseline dir>/rbps/<RBP>/``.

    Parameters
    ----------
    cfg : DictConfig
        Config of the ``failure_analysis`` task.
    rbp : str
        RBP name.
    overwrite : bool
        Redo the RBP even if it is finished with the same settings and inputs.

    Returns
    -------
    Path
        The RBP's folder: ``metrics.parquet``, ``replicates.npz``, ``distributions.parquet``,
        ``concordance.parquet``, ``site_outcomes.parquet``, ``pairs.parquet``,
        ``sensitivity.parquet``, ``strata.parquet``, ``strata_replicates.npz`` and, written
        last, ``complete.json``.
    """
    target = baseline_dir(cfg) / "rbps" / rbp
    wanted, inputs = settings(cfg), input_fingerprint(cfg, rbp)
    universe = gene_universe(cfg)
    weights = gene_weights(cfg, len(universe))
    weights_hash = weights_fingerprint(universe, weights)
    marker = target / "complete.json"
    if marker.exists() and not overwrite:
        done = json.loads(marker.read_text(encoding="utf-8"))
        if (
            done.get("settings") == wanted
            and done.get("inputs") == inputs
            and done.get("weights") == weights_hash
        ):
            log.info("%s: finished, skipped", rbp)
            return target
        log.info("%s: settings, code, inputs or weights changed since it was written, redone", rbp)
    started = datetime.now()
    results = [analyse_experiment(e, weights, cfg) for e in load_experiments(cfg, rbp, universe)]
    if not results:
        raise BaselineError(f"{rbp}: no sites in baseline.subset={cfg.baseline.subset}")
    staging = target.parent / f".{rbp}.staging-{os.getpid()}"
    shutil.rmtree(staging, ignore_errors=True)
    staging.mkdir(parents=True)
    frames = {
        "metrics": pd.DataFrame([row for r in results for row in r["metrics"]]),
        "distributions": pd.DataFrame([row for r in results for row in r["distributions"]]),
        "concordance": pd.DataFrame([row for r in results for row in r["concordance"]]),
        "site_outcomes": pd.concat([r["site_outcomes"] for r in results], ignore_index=True),
        "pairs": pd.concat([r["pairs"] for r in results], ignore_index=True),
        "sensitivity": pd.DataFrame(
            [row for r in results for row in r["sensitivity"]],
            columns=[
                "run",
                "rbp",
                "cell_line",
                "population_auroc",
                "sensitivity_auroc",
                "extra_sites",
            ],
        ),
        "strata": pd.DataFrame([row for r in results for row in r["strata"]]),
    }
    for name, frame in frames.items():
        frame.to_parquet(staging / f"{name}.parquet", index=False)
    np.savez(
        staging / "replicates.npz",
        values=np.stack([r["replicates"] for r in results], axis=1),  # [runs, cells, metrics, B]
        runs=np.array(results[0]["runs"]),
        cell_lines=np.array([r["metrics"][0]["cell_line"] for r in results]),
        metrics=np.array(REPLICATED),
    )
    np.savez(
        staging / "strata_replicates.npz",
        values=np.concatenate([r["strata_replicates"] for r in results]),  # [rows, metrics, B]
        metrics=np.array(STRATUM_METRICS),
    )
    summary = {
        "rbp": rbp,
        "experiments": len(results),
        "sites": int(sum(r["metrics"][0]["n_sites"] for r in results)),
        "seconds": round((datetime.now() - started).total_seconds(), 1),
        "commit": git_commit(),
        "settings": wanted,
        "inputs": inputs,
        "weights": weights_hash,
        "numpy": np.__version__,
    }
    (staging / "complete.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    if target.exists():
        shutil.rmtree(target)
    os.replace(staging, target)
    log.info("%s: %d sites in %.1f s", rbp, summary["sites"], summary["seconds"])
    return target


def _baseline_rbp_task(args: tuple[dict, str, bool]) -> str:
    """:func:`baseline_rbp` in a worker process (the config travels as a plain container)."""
    container, rbp, overwrite = args
    baseline_rbp(OmegaConf.create(container), rbp, overwrite)
    return rbp


def baseline(cfg: DictConfig) -> Path:
    """Run ``baseline.step``: the per-RBP files (``rbps``), the combine step, or both (``all``).

    Parameters
    ----------
    cfg : DictConfig
        Config of the ``failure_analysis`` task.

    Returns
    -------
    Path
        The P2 folder, or the RBP's folder for one array task.

    Raises
    ------
    ValueError
        If ``baseline.step`` is unknown, or ``rbp_index`` is set with ``step=all``.
    IndexError
        If ``rbp_index`` is out of range.
    """
    from appendix.failure_analysis.baseline_combine import combine_baseline

    b = cfg.baseline
    step, index = str(b.step), b.rbp_index
    if step not in ("all", "rbps", "combine"):
        raise ValueError(f"baseline.step={step}: use all, rbps or combine")
    if step == "all" and index is not None:
        raise ValueError("baseline.rbp_index needs baseline.step=rbps (combine needs every RBP)")
    overwrite = bool(b.overwrite)
    if step in ("all", "rbps"):
        names = baseline_rbps(cfg)
        if index is not None:
            if not 0 <= int(index) < len(names):
                raise IndexError(f"baseline.rbp_index={index}: {len(names)} RBPs")
            return baseline_rbp(cfg, names[int(index)], overwrite)
        workers = int(b.workers)
        if workers > 1:
            # spawn, not fork: pyarrow's threads make forking this process unsafe
            container = OmegaConf.to_container(cfg, resolve=False)
            context = multiprocessing.get_context("spawn")
            with ProcessPoolExecutor(workers, mp_context=context) as pool:
                for rbp in pool.map(_baseline_rbp_task, [(container, n, overwrite) for n in names]):
                    log.debug("%s done", rbp)
        else:
            for rbp in names:
                baseline_rbp(cfg, rbp, overwrite)
    if step in ("all", "combine"):
        return combine_baseline(cfg)
    return baseline_dir(cfg) / "rbps"
