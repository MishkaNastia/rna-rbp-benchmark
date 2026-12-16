"""P5, stages 8 and 10: success and failure on matched positive-negative pairs, per RBP.

rbpkit drew negatives per cell (cell line, RBP, replicate, gene, region, centre base) without
pairing them to positives (stage 1, ``match_cell``). A *pair* here is a positive and a negative
of the same cell; every such pair is formed and weighted ``1 / (negatives of the cell)``, so each
positive counts once: the weighted share of correctly ranked pairs is P2's within-cell
concordance (stage 3, primary weighting). A pair is ranked correctly by a run if the positive's
margin is above the negative's; a tie counts one half (``correct`` 1, 0.5 or 0), which is the
expected outcome under random tie-breaking. The two-site cells (one possible pair) are flagged
(``two_site``) for the sensitivity analyses.

Per experiment (RBP and cell line) this module writes:

- **Stage 8** (``stage8.parquet``, replicates in ``stage8_replicates.npz``), for the runs of
  ``pairs.dnabert2``, ``pairs.rna_native`` (the frozen encoders: same fold, head and recipe) and
  ``pairs.reference`` (the released model):

  - score correlations: Spearman of the margins of two runs over the experiment's sites, within
    each class, and after centring each margin on its cell's mean (``cell_centred``: the part
    that can rank a positive against its own negatives); and the weighted Spearman of the two
    runs' pair score differences;
  - agreement of two runs on the pairs: shares right by both, by one only, by neither; the
    agreement expected if the runs erred independently with their own accuracies in this
    experiment, and Cohen's kappa (chance-corrected agreement; 0: independent errors). Ties are
    resolved independently at random in each run (a tied pair counts one half each way);
  - the categories of the three encoders (:data:`CATEGORIES`): observed weighted share,
    the share expected under independent errors, and their difference;
  - with gene-bootstrap replicates (the first ``pairs.resamples`` rows of P2's shared gene
    weights) for kappa, the concordance difference of two runs and the category excess.

- **Feature distributions by category** (``category_features.parquet``): the weighted mean of
  every pair variable among the pairs of each category (membership weights), and its mean and SD
  over all pairs.

- **Stage 10.1 univariate** (``univariate.parquet``), for every analysed run and pair variable:
  the weighted Spearman correlation of the variable with the pair score difference, the
  probability that a correctly ranked pair has a larger value than a wrongly ranked one
  (``auc``; a tied pair counts half in each group) and the standardised mean difference between
  them; and **binned performance** (``binned.parquet``): the weighted correct mass per bin of the
  variables of ``pairs.bins`` (paired across runs, so encoder differences per bin follow).

- **A pair sample for the models of stage 10.2** (``sample.parquet``, ``sample_features.parquet``):
  one negative drawn at random (seeded) from each positive's cell, so the sample has the primary
  weighting without weights; every run's outcome and standardised score difference, and the pair
  variables of every feature set (training set and window length) the runs use.

Pair variables come from the feature providers of P3 and P4
(:data:`appendix.failure_analysis.features.PROVIDERS`), at each run's own training set and window
length, as ``pairs.features`` defines them: a *shared* feature has one value per pair (gene or
cell level: the same for both sites by construction; categorical ones become indicators
``<name>=<category>``), a *site* feature gives ``<name>_pos``, ``<name>_neg``, ``<name>_diff``
(positive minus negative) and ``<name>_mean``, a *negative* feature only ``<name>_neg`` (the
negative-window contamination of stage 7.2).
"""

from __future__ import annotations

import hashlib
import json
import logging
import os
import shutil
import warnings
import zlib
from collections.abc import Callable
from datetime import datetime
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from omegaconf import DictConfig, OmegaConf

from appendix.failure_analysis import metrics as m
from appendix.failure_analysis.baseline import (
    Experiment,
    baseline_rbps,
    build_strata,
    code_fingerprint,
    gene_universe,
    gene_weights,
    input_fingerprint,
    load_experiments,
    run_ids,
    run_lengths,
    weights_fingerprint,
)
from appendix.failure_analysis.features import (
    PROVIDERS,
    feature_codes,
    provider_inputs,
    run_arms,
)
from appendix.failure_analysis.unify import git_commit

log = logging.getLogger(__name__)

SCHEMA = "pairs/v1"
#: Categories of the three encoders' outcomes on a pair (stage 8).
CATEGORIES = (
    "all_right",  # all three rank the pair correctly
    "all_wrong",  # none does
    "one_right",  # exactly one does
    "one_wrong",  # exactly two do
    "rna_native_only",  # both RNA-native encoders right, DNABERT-2 wrong
    "dnabert2_only",  # DNABERT-2 right, both RNA-native encoders wrong
)
#: Agreement statistics of two runs on the pairs.
AGREEMENT = (
    "both_right",
    "a_only",
    "b_only",
    "both_wrong",
    "accuracy_a",
    "accuracy_b",
    "observed",
    "expected",
    "kappa",
    "difference",
)
#: Agreement statistics with gene-bootstrap replicates.
AGREEMENT_REPLICATED = ("kappa", "difference", "observed")
#: Score correlations of two runs.
CORRELATIONS = ("all", "positives", "negatives", "cell_centred", "pair_difference")
#: Univariate statistics of a pair variable and their null values.
UNIVARIATE = {"spearman": 0.0, "auc": 0.5, "smd": 0.0}
LEVELS = ("shared", "site", "negative")


class PairsError(RuntimeError):
    """The inputs cannot be analysed as configured."""


# ---------------------------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------------------------


def pairs_dir(cfg: DictConfig) -> Path:
    """``<paths.failure_analysis_dir>/pairs``: the folder of P5's outputs."""
    return Path(cfg.paths.failure_analysis_dir) / "pairs"


def rbp_dir(cfg: DictConfig, rbp: str) -> Path:
    """Folder of one RBP's P5 results."""
    return pairs_dir(cfg) / "rbps" / rbp


def stage8_runs(cfg: DictConfig) -> dict[str, Any]:
    """The runs of stage 8: ``dnabert2``, ``rna_native`` (two), ``reference`` (any number).

    Raises
    ------
    PairsError
        If a run is not analysed (``baseline.subset``) or ``rna_native`` does not name two runs.
    """
    p = cfg.pairs
    out = {
        "dnabert2": str(p.dnabert2),
        "rna_native": [str(r) for r in p.rna_native],
        "reference": [str(r) for r in (p.get("reference") or [])],
    }
    if len(out["rna_native"]) != 2:
        raise PairsError("pairs.rna_native must name the two RNA-native encoder runs")
    analysed = set(run_ids(cfg))
    for run in [out["dnabert2"], *out["rna_native"], *out["reference"]]:
        if run not in analysed:
            raise PairsError(f"stage-8 run {run} is not a run of baseline.subset")
    return out


def encoder_runs(cfg: DictConfig) -> list[str]:
    """The three encoders in category order: DNABERT-2, then the two RNA-native encoders."""
    s = stage8_runs(cfg)
    return [s["dnabert2"], *s["rna_native"]]


def compared_runs(cfg: DictConfig) -> list[str]:
    """The encoders, then the reference runs: the runs of the pairwise stage-8 statistics."""
    return [*encoder_runs(cfg), *stage8_runs(cfg)["reference"]]


def feature_specs(cfg: DictConfig) -> dict[str, DictConfig]:
    """``pairs.features`` by name, checked.

    Raises
    ------
    PairsError
        If a feature has an unknown level or provider, or a site-level feature has categories.
    """
    specs = {str(k): v for k, v in cfg.pairs.features.items()}
    for name, spec in specs.items():
        level = str(spec.get("level", "site"))
        if level not in LEVELS:
            raise PairsError(f"pairs.features.{name}: level {level!r}, use one of {LEVELS}")
        if str(spec.provider) not in PROVIDERS:
            raise PairsError(f"pairs.features.{name}: unknown provider {spec.provider}")
        if spec.get("categories") is not None and level != "shared":
            raise PairsError(f"pairs.features.{name}: categories need level shared")
    return specs


def feature_key(cfg: DictConfig, run: str) -> tuple[str, int]:
    """The feature set a run sees: its training set and window length."""
    from appendix.failure_analysis.training import arm_training

    return arm_training(cfg)[run_arms(cfg)[run]], run_lengths(cfg)[run]


def pair_settings(cfg: DictConfig) -> dict[str, Any]:
    """Settings that decide the per-RBP files (compared on resume and by the combine step)."""
    p = cfg.pairs
    return {
        "schema": SCHEMA,
        "runs": run_ids(cfg),
        "stage8": stage8_runs(cfg),
        "features": OmegaConf.to_container(p.features, resolve=True),
        "bins": OmegaConf.to_container(p.bins, resolve=True),
        "resamples": int(p.resamples),
        "min_pairs": int(p.min_pairs),
        "seed": int(p.seed),
        "subset": str(cfg.baseline.subset),
        "baseline_resamples": int(cfg.baseline.resamples),
        "baseline_seed": int(cfg.baseline.seed),
        "code": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }


# ---------------------------------------------------------------------------------------------
# Kernels
# ---------------------------------------------------------------------------------------------


def within_cell_pairs(cell: np.ndarray, label: np.ndarray) -> tuple[np.ndarray, ...]:
    """Every positive-negative pair within each cell, with weight 1 / (negatives of the cell).

    Parameters
    ----------
    cell : numpy.ndarray
        ``[sites]`` cell code (0 ... cells - 1).
    label : numpy.ndarray
        ``[sites]`` 0 or 1.

    Returns
    -------
    pos, neg : numpy.ndarray
        Row of the positive and of the negative of each pair, sorted by positive, then negative.
    weight : numpy.ndarray
        ``1 / negatives`` of the pair's cell: each positive's pairs sum to 1.
    """
    rows = np.arange(len(label))
    left = pd.DataFrame({"cell": cell[label == 1], "pos": rows[label == 1]})
    right = pd.DataFrame({"cell": cell[label == 0], "neg": rows[label == 0]})
    joined = left.merge(right, on="cell", how="inner").sort_values(["pos", "neg"], kind="stable")
    negatives = np.bincount(cell[label == 0], minlength=int(cell.max()) + 1 if len(cell) else 0)
    pos = joined["pos"].to_numpy(np.int64)
    neg = joined["neg"].to_numpy(np.int64)
    weight = 1.0 / negatives[joined["cell"].to_numpy(np.int64)] if len(pos) else np.zeros(0)
    return pos, neg, weight


def pair_correct(margin: np.ndarray, pos: np.ndarray, neg: np.ndarray) -> np.ndarray:
    """1 if the positive scores above the negative, 0.5 on a tie, else 0."""
    a, b = margin[pos], margin[neg]
    return np.where(a > b, 1.0, np.where(a == b, 0.5, 0.0))


def weighted_ranks(x: np.ndarray, w: np.ndarray) -> np.ndarray:
    """Mid-ranks by cumulative weight (ties share the middle of their block's weight)."""
    order = np.argsort(x, kind="stable")
    xs, ws = x[order], w[order]
    new = np.r_[True, xs[1:] != xs[:-1]]
    block = np.cumsum(new) - 1
    block_weight = np.bincount(block, weights=ws)
    before = np.r_[0.0, np.cumsum(block_weight)[:-1]]
    ranks = np.empty(len(x))
    ranks[order] = (before + block_weight / 2)[block]
    return ranks


def weighted_pearson(x: np.ndarray, y: np.ndarray, w: np.ndarray) -> float:
    """Weighted Pearson correlation (NaN if either variable is constant)."""
    total = w.sum()
    if total <= 0:
        return np.nan
    mx, my = (w * x).sum() / total, (w * y).sum() / total
    dx, dy = x - mx, y - my
    sxx, syy = (w * dx * dx).sum(), (w * dy * dy).sum()
    if sxx <= 0 or syy <= 0:
        return np.nan
    return float((w * dx * dy).sum() / np.sqrt(sxx * syy))


def weighted_spearman(x: np.ndarray, y: np.ndarray, w: np.ndarray, min_n: int = 3) -> float:
    """Weighted Spearman correlation: weighted Pearson of the weighted mid-ranks.

    Pairs with a non-finite value are left out; NaN with fewer than ``min_n`` left.
    """
    ok = np.isfinite(x) & np.isfinite(y) & (w > 0)
    if ok.sum() < max(min_n, 3):
        return np.nan
    x, y, w = x[ok], y[ok], w[ok]
    if np.ptp(x) == 0 or np.ptp(y) == 0:
        return np.nan
    return weighted_pearson(weighted_ranks(x, w), weighted_ranks(y, w), w)


def weighted_group_auc(x: np.ndarray, correct: np.ndarray, w: np.ndarray) -> float:
    """P(value of a correctly ranked pair > value of a wrongly ranked one), ties one half.

    A pair enters the correct group with weight ``w * correct`` and the wrong group with
    ``w * (1 - correct)``: a tied pair (0.5) counts half in each.
    """
    ok = np.isfinite(x) & (w > 0)
    if not ok.any():
        return np.nan
    x, c, w = x[ok], correct[ok], w[ok]
    values = np.r_[x, x]
    labels = np.r_[np.ones(len(x), int), np.zeros(len(x), int)]
    weights = np.r_[w * c, w * (1 - c)]
    return float(m.weighted_auroc(values, labels, weights))


def weighted_smd(x: np.ndarray, correct: np.ndarray, w: np.ndarray) -> dict[str, float]:
    """Means among correctly and wrongly ranked pairs and their standardised difference.

    The difference is divided by the weighted SD of the variable over all pairs.
    """
    ok = np.isfinite(x) & (w > 0)
    x, c, w = x[ok], correct[ok], w[ok]
    a, b = w * c, w * (1 - c)
    out = {"mean_right": np.nan, "mean_wrong": np.nan, "smd": np.nan}
    if a.sum() > 0:
        out["mean_right"] = float((a * x).sum() / a.sum())
    if b.sum() > 0:
        out["mean_wrong"] = float((b * x).sum() / b.sum())
    if w.sum() > 0:
        mean = (w * x).sum() / w.sum()
        sd = np.sqrt((w * (x - mean) ** 2).sum() / w.sum())
        if sd > 0:
            out["smd"] = (out["mean_right"] - out["mean_wrong"]) / sd
    return out


def category_membership(c_db: np.ndarray, c_fm: np.ndarray, c_ri: np.ndarray) -> np.ndarray:
    """``[categories, pairs]`` membership of each pair in :data:`CATEGORIES`.

    The arguments are the outcomes (1, 0.5, 0) of DNABERT-2 and the two RNA-native encoders. A
    tie is resolved independently at random in each run, so membership is the probability of
    the category; with no tie it is 0 or 1. Also usable with accuracies (expected shares under
    independent errors).
    """
    r = np.stack([c_db, c_fm, c_ri])
    w = 1 - r
    all_right = r[0] * r[1] * r[2]
    all_wrong = w[0] * w[1] * w[2]
    one_right = r[0] * w[1] * w[2] + w[0] * r[1] * w[2] + w[0] * w[1] * r[2]
    one_wrong = w[0] * r[1] * r[2] + r[0] * w[1] * r[2] + r[0] * r[1] * w[2]
    return np.stack(
        [all_right, all_wrong, one_right, one_wrong, w[0] * r[1] * r[2], r[0] * w[1] * w[2]]
    )


def agreement_stats(
    total: np.ndarray, right_a: np.ndarray, right_b: np.ndarray, right_both: np.ndarray
) -> dict[str, np.ndarray]:
    """:data:`AGREEMENT` from weighted sums (any shape, e.g. one value per replicate).

    ``total``: weight of the pairs; ``right_a``, ``right_b``: weight ranked right by a, by b;
    ``right_both``: by both (with ties, the product of the two outcomes). Expected agreement
    assumes independent errors with each run's accuracy; kappa is NaN where it is 1.
    """
    acc_a = m._ratio(right_a, total, np.nan)
    acc_b = m._ratio(right_b, total, np.nan)
    both = m._ratio(right_both, total, np.nan)
    a_only, b_only = acc_a - both, acc_b - both
    neither = 1 - acc_a - acc_b + both
    observed = both + neither
    expected = acc_a * acc_b + (1 - acc_a) * (1 - acc_b)
    kappa = m._ratio(observed - expected, 1 - expected, np.nan)
    return {
        "both_right": both,
        "a_only": a_only,
        "b_only": b_only,
        "both_wrong": neither,
        "accuracy_a": acc_a,
        "accuracy_b": acc_b,
        "observed": observed,
        "expected": expected,
        "kappa": kappa,
        "difference": acc_a - acc_b,
    }


def gene_sums(values: np.ndarray, gene: np.ndarray, genes: int) -> np.ndarray:
    """``[quantities, genes]`` sums of each row of ``values`` (``[quantities, pairs]``) per gene."""
    return np.vstack([np.bincount(gene, weights=v, minlength=genes) for v in values])


def bin_codes(
    x: np.ndarray, raw: np.ndarray | None, spec: DictConfig
) -> tuple[np.ndarray, list[str]]:
    """Bin codes (-1: missing) and labels of a pair variable (``pairs.bins.<name>``).

    ``spec.categories`` matches the raw (string) values of a categorical shared feature, or the
    numeric values (e.g. -1, 0, 1 of a boolean difference); ``spec.bins`` cuts as
    :func:`appendix.failure_analysis.features.feature_codes`.
    """
    if spec.get("categories") is not None:
        categories = list(spec.categories)
        labels = [str(c) for c in categories]
        codes = np.full(len(x), -1, np.int64)
        if raw is not None:
            for k, c in enumerate(labels):
                codes[raw == c] = k
        else:
            for k, c in enumerate(categories):
                codes[np.isclose(x, float(c))] = k
        return codes, labels
    return feature_codes(pd.Series(x), spec)


# ---------------------------------------------------------------------------------------------
# Pair variables
# ---------------------------------------------------------------------------------------------


def numeric(column: pd.Series) -> np.ndarray:
    """Float values of a feature column: booleans as 0 / 1, missing as NaN."""
    if pd.api.types.is_bool_dtype(column):
        return column.astype("Float64").to_numpy(np.float64, na_value=np.nan)
    if column.dtype == object:
        try:
            return column.astype("Float64").to_numpy(np.float64, na_value=np.nan)
        except (TypeError, ValueError):
            pass
    return pd.to_numeric(column, errors="coerce").to_numpy(np.float64)


def _transform(values: np.ndarray, transform: str | None) -> np.ndarray:
    if transform is None:
        return values
    if transform == "log10":
        with np.errstate(divide="ignore", invalid="ignore"):
            out = np.log10(values)
        return np.where(values > 0, out, np.nan)
    if transform == "log1p":
        return np.log1p(np.maximum(values, 0))
    raise PairsError(f"unknown transform {transform!r}")


def pair_variables(
    tables: dict[str, pd.DataFrame],
    specs: dict[str, DictConfig],
    pos: np.ndarray,
    neg: np.ndarray,
) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray], dict[str, int]]:
    """The pair variables of one feature set.

    Parameters
    ----------
    tables : dict
        Provider name to a frame aligned with the experiment's sites.
    specs : dict
        :func:`feature_specs`.
    pos, neg : numpy.ndarray
        Rows of the pairs' positive and negative.

    Returns
    -------
    variables : dict
        Name to ``[pairs]`` float values (NaN: missing).
    raw : dict
        Categorical shared feature name to its ``[pairs]`` string values (for binning).
    mismatches : dict
        Per shared feature, the pairs whose positive and negative differ (expected 0).
    """
    variables: dict[str, np.ndarray] = {}
    raw: dict[str, np.ndarray] = {}
    mismatches: dict[str, int] = {}
    for name, spec in specs.items():
        column = tables[str(spec.provider)][str(spec.column)]
        level = str(spec.get("level", "site"))
        if spec.get("categories") is not None:
            values = column.astype(str).to_numpy()
            mismatches[name] = int((values[pos] != values[neg]).sum())
            raw[name] = values[pos]
            for category in spec.categories:
                variables[f"{name}={category}"] = (values[pos] == str(category)).astype(float)
            continue
        x = _transform(numeric(column), spec.get("transform"))
        a, b = x[pos], x[neg]
        if level == "shared":
            both = np.isfinite(a) & np.isfinite(b)
            mismatches[name] = int((~np.isclose(a[both], b[both], rtol=1e-9, atol=1e-12)).sum())
            variables[name] = a
        elif level == "negative":
            variables[f"{name}_neg"] = b
        else:
            variables[f"{name}_pos"] = a
            variables[f"{name}_neg"] = b
            variables[f"{name}_diff"] = a - b
            variables[f"{name}_mean"] = (a + b) / 2
    return variables, raw, mismatches


def variable_names(cfg: DictConfig) -> list[str]:
    """Every pair variable :func:`pair_variables` makes, in order."""
    names = []
    for name, spec in feature_specs(cfg).items():
        level = str(spec.get("level", "site"))
        if spec.get("categories") is not None:
            names += [f"{name}={c}" for c in spec.categories]
        elif level == "shared":
            names.append(name)
        elif level == "negative":
            names.append(f"{name}_neg")
        else:
            names += [f"{name}_{s}" for s in ("pos", "neg", "diff", "mean")]
    return names


# ---------------------------------------------------------------------------------------------
# One experiment
# ---------------------------------------------------------------------------------------------


def _spearman_sites(x: np.ndarray, y: np.ndarray) -> float:
    return weighted_spearman(x, y, np.ones(len(x)))


def cell_centred(margin: np.ndarray, cell: np.ndarray) -> np.ndarray:
    """Each margin minus the mean margin of its cell."""
    total = np.bincount(cell, weights=margin)
    count = np.bincount(cell)
    return margin - (total / np.maximum(count, 1))[cell]


def analyse_pairs_experiment(
    experiment: Experiment,
    frames: dict[str, Callable[[str], pd.DataFrame]],
    cfg: DictConfig,
    weights: np.ndarray,
) -> dict[str, Any]:
    """Stage-8 statistics, feature means by category, univariate rows, bins and the pair sample.

    Parameters
    ----------
    experiment : Experiment
        Sites and scores of one RBP and cell line (P2's population).
    frames : dict
        Provider name to its per-run frame function (:data:`PROVIDERS`).
    cfg : DictConfig
        Config of the ``failure_analysis`` task.
    weights : numpy.ndarray
        P2's gene weights ``[resamples, genes]``.

    Returns
    -------
    dict
        ``stage8`` (rows), ``stage8_replicates`` (``[rows with replicates, R]``),
        ``category_features``, ``univariate``, ``binned`` (rows), ``sample``,
        ``sample_features`` (frames) and ``summary`` (counts).
    """
    p = cfg.pairs
    specs = feature_specs(cfg)
    min_pairs = int(p.min_pairs)
    resamples = min(int(p.resamples), weights.shape[0])
    sites = experiment.sites
    label = sites["label"].to_numpy().astype(int)
    ids = sites["site_id"]
    cell = pd.factorize(sites["match_cell"])[0]
    genes, local_gene = np.unique(experiment.gene, return_inverse=True)
    block = weights[:resamples, genes].astype(np.float64)  # [R, local genes]
    pos, neg, w = within_cell_pairs(cell, label)
    key = {"rbp": experiment.rbp, "cell_line": experiment.cell_line}
    empty = {
        "stage8": [],
        "stage8_replicates": np.zeros((0, resamples), np.float32),
        "category_features": [],
        "univariate": [],
        "binned": [],
        "sample": pd.DataFrame(),
        "sample_features": pd.DataFrame(),
        "summary": key | {"pairs": 0, "positives": 0, "weight": 0.0},
    }
    if not len(pos):
        return empty
    strata = build_strata(experiment, local_gene)
    two = set((strata.pair_sites[:, 0] * len(sites) + strata.pair_sites[:, 1]).tolist())
    two_site = np.isin(pos * len(sites) + neg, list(two)) if two else np.zeros(len(pos), bool)
    gene = local_gene[pos]  # a pair lies in one gene (cells are gene-matched)
    runs = list(experiment.margin)
    correct = {r: pair_correct(experiment.margin[r], pos, neg) for r in runs}
    diff = {r: experiment.margin[r][pos] - experiment.margin[r][neg] for r in runs}
    zdiff = {}
    for r in runs:
        sd = float(np.std(experiment.margin[r]))
        zdiff[r] = diff[r] / sd if sd > 0 else np.full(len(pos), np.nan)

    # -- stage 8 -------------------------------------------------------------------------------
    stage8_rows: list[dict[str, Any]] = []
    replicates: list[np.ndarray] = []

    def add(row: dict[str, Any], reps: np.ndarray | None = None) -> None:
        if reps is not None:
            row["replicate"] = len(replicates)
            replicates.append(np.asarray(reps, np.float32))
        else:
            row["replicate"] = -1
        stage8_rows.append(key | row)

    compared = compared_runs(cfg)
    centred = {r: cell_centred(experiment.margin[r], cell) for r in compared}
    n_pairs, total_weight = len(pos), float(w.sum())
    for i, a in enumerate(compared):
        for b in compared[i + 1 :]:
            ma, mb = experiment.margin[a], experiment.margin[b]
            correlations = {
                "all": _spearman_sites(ma, mb),
                "positives": _spearman_sites(ma[label == 1], mb[label == 1]),
                "negatives": _spearman_sites(ma[label == 0], mb[label == 0]),
                "cell_centred": _spearman_sites(centred[a], centred[b]),
                "pair_difference": weighted_spearman(diff[a], diff[b], w, min_pairs),
            }
            for name, value in correlations.items():
                add(
                    {
                        "kind": "correlation",
                        "run_a": a,
                        "run_b": b,
                        "category": "",
                        "statistic": name,
                        "value": value,
                    }
                )
            sums = gene_sums(
                np.stack([w, w * correct[a], w * correct[b], w * correct[a] * correct[b]]),
                gene,
                len(genes),
            )
            point = agreement_stats(*sums.sum(1))
            reps = agreement_stats(*(sums @ block.T))
            for name in AGREEMENT:
                add(
                    {
                        "kind": "agreement",
                        "run_a": a,
                        "run_b": b,
                        "category": "",
                        "statistic": name,
                        "value": float(point[name]),
                    },
                    reps[name] if name in AGREEMENT_REPLICATED else None,
                )
    encoders = encoder_runs(cfg)
    c_enc = [correct[r] for r in encoders]
    member = category_membership(*c_enc)  # [categories, pairs]
    sums = gene_sums(np.vstack([w[None], w * np.stack(c_enc), w * member]), gene, len(genes))
    for values, kind in ((sums.sum(1)[:, None], "point"), (sums @ block.T, "replicates")):
        tot = values[0]
        acc = m._ratio(values[1:4], tot, np.nan)
        observed = m._ratio(values[4:], tot, np.nan)
        expected = category_membership(acc[0], acc[1], acc[2])
        if kind == "point":
            point_obs, point_exp = observed[:, 0], expected[:, 0]
        else:
            rep_obs, rep_exp = observed, expected
    for k, category in enumerate(CATEGORIES):
        base = {"kind": "category", "run_a": "", "run_b": "", "category": category}
        add(base | {"statistic": "observed", "value": float(point_obs[k])}, rep_obs[k])
        add(base | {"statistic": "expected", "value": float(point_exp[k])})
        add(
            base | {"statistic": "excess", "value": float(point_obs[k] - point_exp[k])},
            rep_obs[k] - rep_exp[k],
        )
        add(
            base
            | {
                "statistic": "ratio",
                "value": float(point_obs[k] / point_exp[k]) if point_exp[k] > 0 else np.nan,
            }
        )
    for row in stage8_rows:
        row["pairs"], row["weight"] = n_pairs, total_weight

    # -- features: per feature set (training set, window length) -------------------------------
    by_key: dict[tuple[str, int], list[str]] = {}
    for r in runs:
        by_key.setdefault(feature_key(cfg, r), []).append(r)
    encoder_key = feature_key(cfg, encoders[0])
    if any(feature_key(cfg, r) != encoder_key for r in encoders):
        raise PairsError("the three encoders must share their training set and window length")
    category_rows: list[dict[str, Any]] = []
    univariate_rows: list[dict[str, Any]] = []
    binned_rows: list[dict[str, Any]] = []
    sample_feature_parts: list[pd.DataFrame] = []
    mismatches_total: dict[str, int] = {}

    # one negative per positive, the same draw for every run and feature set
    seed = [int(p.seed), zlib.crc32(f"{experiment.rbp}|{experiment.cell_line}".encode())]
    rng = np.random.default_rng(seed)
    shuffled = rng.permutation(len(pos))
    first = pd.Series(pos[shuffled]).drop_duplicates(keep="first").index.to_numpy()
    chosen = np.sort(shuffled[first])  # one pair row per positive

    for (training, length), key_runs in by_key.items():
        tables = {name: frame(key_runs[0]).reindex(ids) for name, frame in frames.items()}
        variables, raw, mismatches = pair_variables(tables, specs, pos, neg)
        for name, count in mismatches.items():
            mismatches_total[name] = mismatches_total.get(name, 0) + count
        fkey = key | {"training": training, "length": int(length)}
        if (training, length) == encoder_key:
            sd_of = {}
            for name, x in variables.items():
                ok = np.isfinite(x)
                if not ok.any():
                    continue
                mean = float((w[ok] * x[ok]).sum() / w[ok].sum())
                sd = float(np.sqrt((w[ok] * (x[ok] - mean) ** 2).sum() / w[ok].sum()))
                sd_of[name] = sd
                category_rows.append(
                    fkey
                    | {
                        "category": "all",
                        "variable": name,
                        "mean": mean,
                        "sd": sd,
                        "weight": float(w[ok].sum()),
                    }
                )
                for k, category in enumerate(CATEGORIES):
                    cw = w[ok] * member[k, ok]
                    category_rows.append(
                        fkey
                        | {
                            "category": category,
                            "variable": name,
                            "mean": float((cw * x[ok]).sum() / cw.sum())
                            if cw.sum() > 0
                            else np.nan,
                            "sd": np.nan,
                            "weight": float(cw.sum()),
                        }
                    )
        for r in key_runs:
            for name, x in variables.items():
                ok = np.isfinite(x)
                row = fkey | {
                    "run": r,
                    "variable": name,
                    "pairs": int(ok.sum()),
                    "weight": float(w[ok].sum()),
                }
                if ok.sum() >= min_pairs and np.ptp(x[ok]) > 0:
                    row |= {
                        "spearman": weighted_spearman(x[ok], diff[r][ok], w[ok], min_pairs),
                        "auc": weighted_group_auc(x[ok], correct[r][ok], w[ok]),
                    } | weighted_smd(x[ok], correct[r][ok], w[ok])
                univariate_rows.append(row)
            for name, spec in cfg.pairs.bins.items():
                variable = str(spec.variable)
                if variable not in variables and variable not in raw:
                    raise PairsError(f"pairs.bins.{name}: no pair variable {variable}")
                x = variables.get(variable, np.full(len(pos), np.nan))
                codes, labels = bin_codes(x, raw.get(variable), spec)
                right = np.bincount(
                    codes[codes >= 0], weights=(w * correct[r])[codes >= 0], minlength=len(labels)
                )
                mass = np.bincount(codes[codes >= 0], weights=w[codes >= 0], minlength=len(labels))
                count = np.bincount(codes[codes >= 0], minlength=len(labels))
                for k, stratum in enumerate(labels):
                    binned_rows.append(
                        fkey
                        | {
                            "run": r,
                            "binned": str(name),
                            "stratum": stratum,
                            "order": k,
                            "pairs": int(count[k]),
                            "weight": float(mass[k]),
                            "right": float(right[k]),
                        }
                    )
        part = pd.DataFrame({name: x[chosen] for name, x in variables.items()})
        for name, values in raw.items():
            part[name] = values[chosen]
        part.insert(0, "pair", np.arange(len(chosen)))
        part.insert(1, "training", training)
        part.insert(2, "length", int(length))
        sample_feature_parts.append(part)

    sample = pd.DataFrame(
        {
            "pair": np.arange(len(chosen)),
            "rbp": experiment.rbp,
            "cell_line": experiment.cell_line,
            "gene_id": sites["gene_id"].to_numpy()[pos[chosen]],
            "match_cell": sites["match_cell"].to_numpy()[pos[chosen]],
            "two_site": two_site[chosen],
            "pos_id": ids.to_numpy()[pos[chosen]],
            "neg_id": ids.to_numpy()[neg[chosen]],
        }
    )
    for r in runs:
        sample[f"correct__{r}"] = correct[r][chosen]
        sample[f"zdiff__{r}"] = zdiff[r][chosen]
    sample_features = pd.concat(sample_feature_parts, ignore_index=True)
    sample_features.insert(0, "cell_line", experiment.cell_line)
    sample_features.insert(0, "rbp", experiment.rbp)
    return {
        "stage8": stage8_rows,
        "stage8_replicates": np.stack(replicates)
        if replicates
        else np.zeros((0, resamples), np.float32),
        "category_features": category_rows,
        "univariate": univariate_rows,
        "binned": binned_rows,
        "sample": sample,
        "sample_features": sample_features,
        "summary": key
        | {
            "pairs": int(n_pairs),
            "positives": len(np.unique(pos)),
            "two_site_pairs": int(two_site.sum()),
            "weight": total_weight,
            "shared_mismatches": mismatches_total,
        },
    }


# ---------------------------------------------------------------------------------------------
# One RBP
# ---------------------------------------------------------------------------------------------


def pair_providers(cfg: DictConfig) -> set[str]:
    """Providers ``pairs.features`` reads."""
    return {str(spec.provider) for spec in feature_specs(cfg).values()}


def rbp_settings(cfg: DictConfig, rbp: str, weights_hash: str) -> dict[str, Any]:
    """Everything one RBP's files depend on: :func:`pair_settings`, the provider files, the
    RBP's stage-1 tables, P2's code and the gene weights (compared on resume and by combine)."""
    return pair_settings(cfg) | {
        "inputs": provider_inputs(cfg, rbp, pair_providers(cfg)),
        "stage1": input_fingerprint(cfg, rbp),
        "baseline_code": code_fingerprint(),
        "weights": weights_hash,
    }


def pairs_rbp(cfg: DictConfig, rbp: str, overwrite: bool = False) -> Path:
    """Write one RBP's P5 files to ``<pairs dir>/rbps/<RBP>/`` (``complete.json`` last).

    Skipped while ``complete.json`` holds the same :func:`rbp_settings`, unless ``overwrite``.

    Parameters
    ----------
    cfg : DictConfig
        Config of the ``failure_analysis`` task.
    rbp : str
        RBP name.
    overwrite : bool
        Redo a finished RBP.

    Returns
    -------
    Path
        The RBP's folder.
    """
    target = rbp_dir(cfg, rbp)
    universe = gene_universe(cfg)
    weights = gene_weights(cfg, len(universe))
    settings = rbp_settings(cfg, rbp, weights_fingerprint(universe, weights))
    wanted = json.loads(json.dumps(settings))
    marker = target / "complete.json"
    if marker.is_file() and not overwrite:
        done = json.loads(marker.read_text(encoding="utf-8"))
        if done.get("settings") == wanted:
            log.info("%s: finished, skipped", rbp)
            return target
    started = datetime.now()
    frames = {name: PROVIDERS[name](cfg, rbp) for name in pair_providers(cfg)}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        results = [
            analyse_pairs_experiment(e, frames, cfg, weights)
            for e in load_experiments(cfg, rbp, universe)
        ]
    if not results:
        raise PairsError(f"{rbp}: no sites in baseline.subset={cfg.baseline.subset}")
    staging = target.parent / f".{rbp}.staging-{os.getpid()}"
    shutil.rmtree(staging, ignore_errors=True)
    staging.mkdir(parents=True)
    try:
        offset, stage8, reps = 0, [], []
        for r in results:
            for row in r["stage8"]:
                if row["replicate"] >= 0:
                    row["replicate"] += offset
            offset += len(r["stage8_replicates"])
            stage8 += r["stage8"]
            reps.append(r["stage8_replicates"])
        pd.DataFrame(stage8).to_parquet(staging / "stage8.parquet", index=False)
        np.savez_compressed(staging / "stage8_replicates.npz", values=np.concatenate(reps))
        for name in ("category_features", "univariate", "binned"):
            pd.DataFrame([row for r in results for row in r[name]]).to_parquet(
                staging / f"{name}.parquet", index=False
            )
        for name in ("sample", "sample_features"):  # a pair is (rbp, cell_line, pair)
            parts = [r[name] for r in results if len(r[name])]
            frame = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
            frame.to_parquet(staging / f"{name}.parquet", index=False)
        summary = {
            "rbp": rbp,
            "experiments": [r["summary"] for r in results],
            "seconds": round((datetime.now() - started).total_seconds(), 1),
            "commit": git_commit(),
            "numpy": np.__version__,
            "settings": settings,
        }
        (staging / "complete.json").write_text(json.dumps(summary, indent=1) + "\n", "utf-8")
        if target.exists():
            shutil.rmtree(target)
        os.replace(staging, target)
    except BaseException:
        shutil.rmtree(staging, ignore_errors=True)
        raise
    log.info(
        "%s: %d pairs in %.1f s",
        rbp,
        sum(r["summary"]["pairs"] for r in results),
        summary["seconds"],
    )
    return target


def _pairs_rbp_task(args: tuple[dict, str, bool]) -> str:
    """:func:`pairs_rbp` in a worker process (the config travels as a plain container)."""
    container, rbp, overwrite = args
    pairs_rbp(OmegaConf.create(container), rbp, overwrite)
    return rbp


def pairs(cfg: DictConfig) -> Path:
    """Run ``pairs.step``: ``rbps`` (one RBP with ``rbp_index``, else all), ``combine`` or ``all``.

    Raises
    ------
    ValueError
        If ``pairs.step`` is unknown, or ``rbp_index`` is set with ``step=all``.
    IndexError
        If ``rbp_index`` is out of range.
    """
    import multiprocessing
    from concurrent.futures import ProcessPoolExecutor

    p = cfg.pairs
    step, index = str(p.step), p.rbp_index
    if step not in ("all", "rbps", "combine"):
        raise ValueError(f"pairs.step={step}: use all, rbps or combine")
    if step == "all" and index is not None:
        raise ValueError("pairs.rbp_index needs pairs.step=rbps (combine needs every RBP)")
    if step in ("all", "rbps"):
        names = baseline_rbps(cfg)
        if index is not None:
            if not 0 <= int(index) < len(names):
                raise IndexError(f"pairs.rbp_index={index}: {len(names)} RBPs")
            return pairs_rbp(cfg, names[int(index)], bool(p.overwrite))
        workers = int(p.get("workers", 1))
        if workers > 1:
            container = OmegaConf.to_container(cfg, resolve=False)
            context = multiprocessing.get_context("spawn")
            with ProcessPoolExecutor(workers, mp_context=context) as pool:
                for rbp in pool.map(
                    _pairs_rbp_task, [(container, n, bool(p.overwrite)) for n in names]
                ):
                    log.debug("%s done", rbp)
        else:
            for rbp in names:
                pairs_rbp(cfg, rbp, bool(p.overwrite))
    if step in ("all", "combine"):
        from appendix.failure_analysis.pairs_combine import combine_pairs

        return combine_pairs(cfg)
    return pairs_dir(cfg) / "rbps"
