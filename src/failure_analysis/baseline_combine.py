"""P2 of the failure-mode analysis, combine step: intervals, tests, comparisons and the report.

Reads the per-RBP files of :mod:`src.failure_analysis.baseline` and writes, into
``<paths.failure_analysis_dir>/baseline/``, the tables listed in :data:`FILES`, ``figures/``
and ``report.md``. In short:

- ``metrics.csv``: per run and experiment, point estimates, counts, spread, ties,
  concentration, the run's validation MCC and the predefined flags (:func:`flags`).
- ``intervals.csv``: per run, experiment and replicated metric, the estimate with 95 % and
  90 % percentile intervals and the bootstrap SE; for the metrics of :data:`TESTED` the
  two-sided p of the null value (normal approximation with the bootstrap SE) and its
  Benjamini-Hochberg q within the run and metric. Thresholded metrics are not tested where the
  run is collapsed (:func:`collapsed_runs`).
- ``comparisons.csv`` and ``categories.csv``: paired differences between runs (same gene
  draws) and what changed (:func:`categories`): discrimination (with an equivalence test),
  threshold location, sensitivity and specificity, calibration.
- ``summary.csv``: means over RBPs (each RBP once) with a genes interval and an RBP interval.
- ``heterogeneity.csv``, ``replication.csv``, ``run_correlations.csv``, ``score_variance.csv``,
  ``pooled.csv``: spread between experiments, agreement between cell lines and runs, pooled
  metrics.
- ``verification.csv`` and ``distances.csv``: are the rbpkit cells matched as described
  (columns, GENCODE transcripts), and how far apart are their sites.
- ``strata.csv``, ``strata_summary.csv``, ``feature_outcomes.csv``: class-specific errors by
  feature.
- ``histograms.parquet`` (run-wide bins, for pooled densities), ``ecdf.parquet`` (per
  experiment quantile grid, for the per-experiment panels), ``site_outcomes.parquet``,
  ``pairs.parquet``, ``distributions.csv``, ``concordance.csv``, ``sensitivity.csv``,
  ``runs.csv``, ``metadata.json``, and ``gene_weights.npz``: the bootstrap's gene weights
  (gene ids and the ``[resamples, genes]`` matrix), written once so that later stages reuse
  the same draw instead of regenerating it.
"""

from __future__ import annotations

import json
import logging
import os
import shutil
import warnings
from datetime import datetime
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pyarrow.dataset as ds
from omegaconf import DictConfig
from scipy import stats

from src.failure_analysis import metrics as m
from src.failure_analysis.baseline import (
    LEVELS,
    PAIR_OUTCOMES,
    POOLED,
    REPLICATED,
    SCHEMA,
    STRATUM_METRICS,
    BaselineError,
    baseline_dir,
    baseline_rbps,
    gene_universe,
    gene_weights,
    input_fingerprint,
    rbp_tables,
    settings,
    unify_tables,
    weights_fingerprint,
)
from src.failure_analysis.transcripts import read_transcripts, transcript_checks
from src.failure_analysis.unify import _markdown, git_commit, unify_dir

log = logging.getLogger(__name__)

# Metrics tested against a null value, per run and experiment.
TESTED = {
    "auroc": 0.5,
    **{f"concordance_{level}": 0.5 for level in LEVELS if level != "global"},
    "balanced_accuracy": 0.5,
    "predicted_positive": 0.5,  # threshold location: FNR - FPR = 1 - 2 f exactly
    "top_decile_precision": 0.5,
    "bottom_decile_npv": 0.5,
    "probability_gap": 0.0,
    "calibration_offset": 0.0,
    "calibration_slope": 1.0,
    "pair_both_right_excess": 0.0,
    "pair_log_odds_ratio": 0.0,
}
# Thresholded metrics: not tested (or categorised) in experiments where a run is collapsed.
THRESHOLDED = (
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
)
# Metrics compared between runs (never |AUROC - 0.5|, which rewards inverted ranking).
COMPARED = (
    "auroc",
    "auprc",
    "concordance_gene",
    "concordance_cell",
    "concordance_pair",
    "concordance_cell_pairs",
    "top_decile_precision",
    "bottom_decile_npv",
    "tpr",
    "tnr",
    "balanced_accuracy",
    "mcc",
    "macro_f1",
    "predicted_positive",
    "mean_probability",
    "mean_probability_pos",
    "mean_probability_neg",
    "probability_gap",
    "mean_margin",
    "calibration_offset",
    "calibration_slope",
    "brier",
    "high_conf_fp_rate",
    "high_conf_fn_rate",
    "top_scored_neg_rate",
    "bottom_scored_pos_rate",
)
GROUPS = ("all", "HepG2", "K562")


# ---------------------------------------------------------------------------------------------
# Reading the per-RBP files
# ---------------------------------------------------------------------------------------------


def load_results(cfg: DictConfig) -> dict[str, Any]:
    """The per-RBP files, concatenated, with the replicates as arrays.

    Returns
    -------
    dict
        Frames ``metrics``, ``distributions``, ``concordance``, ``sensitivity``,
        ``site_outcomes``, ``pairs``, ``strata``; ``replicates`` ``[runs, experiments, metrics,
        resamples]``; ``strata_replicates`` ``[strata rows, metrics, strata resamples]``;
        ``experiments`` (frame of rbp, cell_line in the order of the second axis); ``runs``;
        ``inputs`` (RBP to the fingerprint of the stage-1 files its task read).

    Raises
    ------
    BaselineError
        If an RBP is unfinished, was written with other settings, code, inputs or gene weights
        (all RBPs must share one draw), or its replicates hold other runs or metrics.
    """
    out, names = baseline_dir(cfg), baseline_rbps(cfg)
    wanted = settings(cfg)
    universe = gene_universe(cfg)
    weights_hash = weights_fingerprint(universe, gene_weights(cfg, len(universe)))
    unfinished, changed = [], []
    inputs: dict[str, Any] = {}
    for rbp in names:
        marker = out / "rbps" / rbp / "complete.json"
        if not marker.exists():
            unfinished.append(rbp)
            continue
        done = json.loads(marker.read_text(encoding="utf-8"))
        inputs[rbp] = input_fingerprint(cfg, rbp)
        if (
            done.get("settings") != wanted
            or done.get("inputs") != inputs[rbp]
            or done.get("weights") != weights_hash
        ):
            changed.append(rbp)
    if unfinished or changed:
        raise BaselineError(
            f"run the rbps step first: {len(unfinished)} unfinished RBPs {unfinished[:5]}, "
            f"{len(changed)} with other settings, code, inputs or gene weights {changed[:5]}"
        )
    frames: dict[str, list[pd.DataFrame]] = {}
    arrays, strata_arrays, experiments, runs = [], [], [], None
    for rbp in names:
        folder = out / "rbps" / rbp
        for name in (
            "metrics",
            "distributions",
            "concordance",
            "sensitivity",
            "site_outcomes",
            "pairs",
            "strata",
        ):
            frames.setdefault(name, []).append(pd.read_parquet(folder / f"{name}.parquet"))
        with np.load(folder / "replicates.npz") as saved:
            if runs is None:
                runs = [str(r) for r in saved["runs"]]
            if [str(r) for r in saved["runs"]] != runs or list(saved["metrics"]) != list(
                REPLICATED
            ):
                raise BaselineError(f"{rbp}: replicates of other runs or metrics")
            arrays.append(saved["values"])
            experiments += [(rbp, str(c)) for c in saved["cell_lines"]]
        with np.load(folder / "strata_replicates.npz") as saved:
            if list(saved["metrics"]) != list(STRATUM_METRICS):
                raise BaselineError(f"{rbp}: strata replicates of other metrics")
            strata_arrays.append(saved["values"])
    result: dict[str, Any] = {k: pd.concat(v, ignore_index=True) for k, v in frames.items()}
    result["replicates"] = np.concatenate(arrays, axis=1)
    result["strata_replicates"] = np.concatenate(strata_arrays, axis=0)
    if len(result["strata_replicates"]) != len(result["strata"]):
        raise BaselineError("strata rows and their replicates differ in number")
    result["experiments"] = pd.DataFrame(experiments, columns=["rbp", "cell_line"])
    result["runs"] = runs
    result["inputs"] = inputs  # the per-RBP fingerprints checked above (metadata.json)
    return result


# ---------------------------------------------------------------------------------------------
# Intervals and tests per run and experiment
# ---------------------------------------------------------------------------------------------


def collapsed_runs(
    point: pd.DataFrame, experiments: pd.DataFrame, runs: list[str], cut: float
) -> np.ndarray:
    """``[runs, experiments]``: True where the run predicts almost one class only.

    A run is collapsed in an experiment if its fraction predicted positive is below ``cut`` or
    above ``1 - cut``; thresholded metrics are then not tested there.
    """
    indexed = point.set_index(["run", "rbp", "cell_line"])["predicted_positive"]
    out = np.zeros((len(runs), len(experiments)), bool)
    for r, run in enumerate(runs):
        keys = list(
            zip([run] * len(experiments), experiments["rbp"], experiments["cell_line"], strict=True)
        )
        f = indexed.loc[keys].to_numpy(float)
        out[r] = (f < cut) | (f > 1 - cut)
    return out


def interval_table(
    point: pd.DataFrame,
    replicates: np.ndarray,
    experiments: pd.DataFrame,
    runs: list[str],
    confidence: float,
    collapsed: np.ndarray,
) -> pd.DataFrame:
    """Estimate, intervals, bootstrap SE, p and q per run, experiment and metric.

    Parameters
    ----------
    point : pandas.DataFrame
        Point estimates (``metrics`` of :func:`load_results`).
    replicates : numpy.ndarray
        ``[runs, experiments, metrics, resamples]``.
    experiments : pandas.DataFrame
        ``rbp``, ``cell_line`` of the experiments axis.
    runs : list of str
        The runs axis.
    confidence : float
        Coverage of the intervals (``low``, ``high``); ``low90``, ``high90`` have 90 %.
    collapsed : numpy.ndarray
        :func:`collapsed_runs`.

    Returns
    -------
    pandas.DataFrame
        ``run``, ``rbp``, ``cell_line``, ``metric``, ``estimate``, ``low``, ``high``,
        ``low90``, ``high90``, ``se``, ``undefined`` (share of replicates where the metric is
        undefined), ``null``, ``p``, ``q``. ``p`` is the two-sided normal approximation with
        the bootstrap SE, for the metrics of :data:`TESTED` only; NaN where the SE is 0 or, for
        :data:`THRESHOLDED` metrics, where the run is collapsed. ``q``: Benjamini-Hochberg
        within the run and metric, over the experiments with a p.
    """
    low, high = m.percentile_interval(replicates, confidence)
    low90, high90 = m.percentile_interval(replicates, 0.90)
    with np.errstate(invalid="ignore"), warnings.catch_warnings():
        # a metric defined in at most one replicate (e.g. PPV of a run predicting no
        # positives) has no SE: NaN, so it is not tested
        warnings.simplefilter("ignore", RuntimeWarning)
        se = np.nanstd(replicates, axis=-1, ddof=1)
    undefined = np.isnan(replicates).mean(axis=-1)
    indexed = point.set_index(["run", "rbp", "cell_line"])
    rows = []
    for r, run in enumerate(runs):
        keys = list(
            zip([run] * len(experiments), experiments["rbp"], experiments["cell_line"], strict=True)
        )
        for k, metric in enumerate(REPLICATED):
            estimate = indexed.loc[keys, metric].to_numpy(float)
            null = TESTED.get(metric, np.nan)
            if metric in TESTED:
                s = se[r, :, k]
                p = m.wald_p(estimate, np.where(s > 0, s, np.nan), null)
                if metric in THRESHOLDED:
                    p = np.where(collapsed[r], np.nan, p)
            else:
                p = np.full(len(estimate), np.nan)
            rows.append(
                pd.DataFrame(
                    {
                        "run": run,
                        "rbp": experiments["rbp"].to_numpy(),
                        "cell_line": experiments["cell_line"].to_numpy(),
                        "metric": metric,
                        "estimate": estimate,
                        "low": low[r, :, k],
                        "high": high[r, :, k],
                        "low90": low90[r, :, k],
                        "high90": high90[r, :, k],
                        "se": se[r, :, k],
                        "undefined": undefined[r, :, k],
                        "null": null,
                        "p": p,
                        "q": m.bh_qvalues(p),
                    }
                )
            )
    return pd.concat(rows, ignore_index=True)


def flags(metrics: pd.DataFrame, intervals: pd.DataFrame, cfg: DictConfig) -> pd.DataFrame:
    """Predefined descriptive flags per run and experiment (no threshold is tuned on the data).

    - ``collapsed``: fraction predicted positive below ``baseline.collapse`` or above 1 - it
      (the predefined rule that gates the tests); ``collapsed_ci``: its whole interval lies
      there (not a cut flipped by noise near ``baseline.collapse``).
    - ``near_constant_probability``: probability IQR below ``near_constant.probability_iqr``;
      ``near_constant_relative``: margin IQR below ``near_constant.relative_iqr`` times the
      run's median within-experiment margin SD (both scale-free).
    - ``threshold_pattern`` at the original rule: ``separates`` (TPR and TNR >= 0.5),
      ``mostly positive`` (TPR >= 0.5 > TNR), ``mostly negative`` (TNR >= 0.5 > TPR),
      ``inverted`` (both < 0.5).
    - ``ranking``: ``above chance`` / ``below chance`` (AUROC with BH q < ``baseline.fdr``) or
      ``not distinguishable``; ``cell_ranking`` the same for the within-cell concordance.
    - ``error_balance``: ``mostly false negatives`` (f < 0.5, q < fdr), ``mostly false
      positives`` (f > 0.5) or ``balanced``. With as many positives as negatives,
      FNR - FPR = 1 - 2 f: this is where the original rule cuts the scores, not which class
      the model fails on.

    A direction counts where q < ``fdr``, or where the bootstrap SE is 0 and the value differs
    from the null (every replicate gives the same value, e.g. f = 0 with no positive
    prediction at all; its Wald p is undefined).
    """
    b, fdr = cfg.baseline, float(cfg.baseline.fdr)
    out = metrics[["run", "rbp", "cell_line"]].copy()
    pp = metrics["predicted_positive"]
    out["collapsed"] = (pp < float(b.collapse)) | (pp > 1 - float(b.collapse))
    ends = intervals[intervals["metric"] == "predicted_positive"].set_index(
        ["run", "rbp", "cell_line"]
    )
    keys = pd.MultiIndex.from_frame(out[["run", "rbp", "cell_line"]])
    low, high = ends["low"].reindex(keys).to_numpy(), ends["high"].reindex(keys).to_numpy()
    out["collapsed_ci"] = (high < float(b.collapse)) | (low > 1 - float(b.collapse))
    out["near_constant_probability"] = metrics["iqr_probability"] < float(
        b.near_constant.probability_iqr
    )
    run_sd = metrics.groupby("run")["sd_margin"].transform("median")
    out["near_constant_relative"] = (
        metrics["iqr_margin"] < float(b.near_constant.relative_iqr) * run_sd
    )
    tpr_ok, tnr_ok = metrics["tpr"] >= 0.5, metrics["tnr"] >= 0.5
    out["threshold_pattern"] = np.select(
        [tpr_ok & tnr_ok, tpr_ok & ~tnr_ok, ~tpr_ok & tnr_ok],
        ["separates", "mostly positive", "mostly negative"],
        "inverted",
    )
    tests = intervals.pivot_table(
        index=["run", "rbp", "cell_line"], columns="metric", values="q", aggfunc="first"
    )
    spread = intervals.pivot_table(
        index=["run", "rbp", "cell_line"], columns="metric", values="se", aggfunc="first"
    )

    def direction(metric: str, null: float, up: str, down: str, neither: str) -> np.ndarray:
        q = tests[metric].reindex(keys).to_numpy()
        se = spread[metric].reindex(keys).to_numpy()
        value = metrics[metric].to_numpy()
        sure = (q < fdr) | ((se == 0) & (value != null))
        return np.select([sure & (value > null), sure & (value < null)], [up, down], neither)

    out["ranking"] = direction("auroc", 0.5, "above chance", "below chance", "not distinguishable")
    out["cell_ranking"] = direction(
        "concordance_cell", 0.5, "above chance", "below chance", "not distinguishable"
    )
    out["error_balance"] = direction(
        "predicted_positive", 0.5, "mostly false positives", "mostly false negatives", "balanced"
    )
    return out


# ---------------------------------------------------------------------------------------------
# Paired comparisons between runs
# ---------------------------------------------------------------------------------------------


def comparison_list(cfg: DictConfig, runs: list[str]) -> list[tuple[str, str, str]]:
    """``(family, run a, run b)`` of ``baseline.comparisons``; differences are a - b.

    Raises
    ------
    BaselineError
        If a comparison names a run that was not analysed.
    """
    found = []
    for family, pairs in cfg.baseline.comparisons.items():
        for a, b in pairs:
            missing = {str(a), str(b)} - set(runs)
            if missing:
                raise BaselineError(f"comparison {family}: runs {sorted(missing)} not analysed")
            found.append((str(family), str(a), str(b)))
    return found


def comparison_table(
    point: pd.DataFrame,
    replicates: np.ndarray,
    experiments: pd.DataFrame,
    runs: list[str],
    comparisons: list[tuple[str, str, str]],
    confidence: float,
    collapsed: np.ndarray,
) -> pd.DataFrame:
    """Paired differences a - b per comparison, experiment and metric of :data:`COMPARED`.

    The replicates of both runs use the same gene draws, so the intervals of the difference are
    paired (``low``/``high`` at ``confidence``, ``low90``/``high90`` at 90 % for the
    equivalence test). ``p``: normal approximation with the bootstrap SE of the difference
    (NaN if that SE is 0, and for :data:`THRESHOLDED` metrics where either run is collapsed);
    ``q``: BH within the comparison and metric, over experiments. One checkpoint per arm: a
    difference is between two trained checkpoints on these sites, not between encoders.
    """
    indexed = point.set_index(["run", "rbp", "cell_line"])
    rows = []
    for family, a, b in comparisons:
        ra, rb = runs.index(a), runs.index(b)
        either = collapsed[ra] | collapsed[rb]
        ka = list(
            zip([a] * len(experiments), experiments["rbp"], experiments["cell_line"], strict=True)
        )
        kb = [(b, rbp, cell) for _, rbp, cell in ka]
        for metric in COMPARED:
            k = REPLICATED.index(metric)
            diff = replicates[ra, :, k, :].astype(np.float64) - replicates[rb, :, k, :]
            low, high = m.percentile_interval(diff, confidence)
            low90, high90 = m.percentile_interval(diff, 0.90)
            with np.errstate(invalid="ignore"), warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)  # <= 1 defined replicate: NaN
                se = np.nanstd(diff, axis=-1, ddof=1)
            delta = indexed.loc[ka, metric].to_numpy(float) - indexed.loc[kb, metric].to_numpy(
                float
            )
            p = m.wald_p(delta, np.where(se > 0, se, np.nan))
            if metric in THRESHOLDED or metric == "predicted_positive":
                p = np.where(either, np.nan, p)
            rows.append(
                pd.DataFrame(
                    {
                        "family": family,
                        "comparison": f"{a} - {b}",
                        "run_a": a,
                        "run_b": b,
                        "rbp": experiments["rbp"].to_numpy(),
                        "cell_line": experiments["cell_line"].to_numpy(),
                        "metric": metric,
                        "delta": delta,
                        "low": low,
                        "high": high,
                        "low90": low90,
                        "high90": high90,
                        "se": se,
                        "collapsed": either,
                        "p": p,
                        "q": m.bh_qvalues(p),
                    }
                )
            )
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


def ranking_change(delta: float, q: float, low90: float, high90: float, cfg: DictConfig) -> str:
    """``better`` / ``worse`` (BH q < fdr), ``equivalent`` (90 % interval within +/- the
    equivalence margin: two one-sided tests) or ``inconclusive``."""
    fdr, margin = float(cfg.baseline.fdr), float(cfg.baseline.equivalence)
    if q < fdr:
        return "better" if delta > 0 else "worse"
    if -margin < low90 and high90 < margin:
        return "equivalent"
    return "inconclusive"


def class_change(
    d_tpr: float, q_tpr: float, d_tnr: float, q_tnr: float, fdr: float, minimum: float
) -> str:
    """How sensitivity and specificity moved at the original rule (each change counts if BH
    q < ``fdr`` and at least ``minimum``); ``undefined`` where a run is collapsed.

    With positives = negatives, dTPR = dBA + df and dTNR = dBA - df: opposite moves mean the
    operating point moved more than the balanced accuracy.
    """
    if np.isnan(q_tpr) or np.isnan(q_tnr):
        return "undefined"
    up_p, down_p = (q_tpr < fdr) & (d_tpr >= minimum), (q_tpr < fdr) & (d_tpr <= -minimum)
    up_n, down_n = (q_tnr < fdr) & (d_tnr >= minimum), (q_tnr < fdr) & (d_tnr <= -minimum)
    if up_p and up_n:
        return "improves both"
    if down_p and down_n:
        return "worsens both"
    if up_p and down_n:
        return "positives better, negatives worse"
    if down_p and up_n:
        return "negatives better, positives worse"
    for flag, name in (
        (up_p, "positives better"),
        (down_p, "positives worse"),
        (up_n, "negatives better"),
        (down_n, "negatives worse"),
    ):
        if flag:
            return name
    return "no class change"


def categories(comparisons: pd.DataFrame, cfg: DictConfig) -> pd.DataFrame:
    """What changed from run b to run a in every experiment, as identifiable pieces.

    ``ranking_change`` (AUROC) and ``cell_ranking_change`` (within-cell concordance):
    :func:`ranking_change`. ``location_change``: the fraction predicted positive moved
    significantly and by at least ``baseline.min_rate_change``. ``class_change``:
    :func:`class_change`. ``category``: ``ranking better`` / ``ranking worse``;
    ``calibration or threshold shift only`` (AUROC equivalent, location changed); ``no
    change`` (equivalent, location unchanged); ``inconclusive``. Also the class-wise changes
    of the mean probability, their common part (``delta_mean_probability``) and their
    difference (``idi``, the change in the probability gap), and the calibration changes.
    """
    if comparisons.empty:
        return pd.DataFrame()
    fdr, minimum = float(cfg.baseline.fdr), float(cfg.baseline.min_rate_change)
    # unstack keeps all-NaN columns (e.g. q of collapsed runs) and only existing experiments
    wide = comparisons.set_index(["family", "comparison", "rbp", "cell_line", "metric"])[
        ["delta", "q", "low90", "high90"]
    ].unstack("metric")
    out = wide.index.to_frame(index=False)

    def col(kind: str, metric: str) -> np.ndarray:
        return wide[(kind, metric)].to_numpy(float)

    out["ranking_change"] = [
        ranking_change(d, q, lo, hi, cfg)
        for d, q, lo, hi in zip(
            col("delta", "auroc"),
            col("q", "auroc"),
            col("low90", "auroc"),
            col("high90", "auroc"),
            strict=True,
        )
    ]
    out["cell_ranking_change"] = [
        ranking_change(d, q, lo, hi, cfg)
        for d, q, lo, hi in zip(
            col("delta", "concordance_cell"),
            col("q", "concordance_cell"),
            col("low90", "concordance_cell"),
            col("high90", "concordance_cell"),
            strict=True,
        )
    ]
    d_f, q_f = col("delta", "predicted_positive"), col("q", "predicted_positive")
    out["location_change"] = np.select(
        [np.isnan(q_f), (q_f < fdr) & (d_f >= minimum), (q_f < fdr) & (d_f <= -minimum)],
        ["undefined", "more predicted positive", "fewer predicted positive"],
        "unchanged",
    )
    out["class_change"] = [
        class_change(dt, qt, dn, qn, fdr, minimum)
        for dt, qt, dn, qn in zip(
            col("delta", "tpr"), col("q", "tpr"), col("delta", "tnr"), col("q", "tnr"), strict=True
        )
    ]
    shift = out["location_change"].isin(["more predicted positive", "fewer predicted positive"])
    out["category"] = np.select(
        [
            out["ranking_change"] == "better",
            out["ranking_change"] == "worse",
            (out["ranking_change"] == "equivalent") & shift,
            out["ranking_change"] == "equivalent",
        ],
        ["ranking better", "ranking worse", "calibration or threshold shift only", "no change"],
        "inconclusive",
    )
    for metric in (
        "auroc",
        "concordance_cell",
        "tpr",
        "tnr",
        "balanced_accuracy",
        "predicted_positive",
        "mean_probability",
        "mean_probability_pos",
        "mean_probability_neg",
        "calibration_offset",
        "calibration_slope",
        "top_decile_precision",
        "bottom_decile_npv",
    ):
        out[f"delta_{metric}"] = col("delta", metric)
    out["idi"] = col("delta", "probability_gap")
    return out


# ---------------------------------------------------------------------------------------------
# Means over RBPs
# ---------------------------------------------------------------------------------------------


def _rbp_means(values: np.ndarray, rbp_codes: np.ndarray, n_rbps: int) -> np.ndarray:
    """Mean over each RBP's experiments along axis 0 (``[experiments, ...]`` -> ``[rbps, ...]``)."""
    sums = np.zeros((n_rbps, *values.shape[1:]))
    np.add.at(sums, rbp_codes, np.nan_to_num(values))
    counts = np.zeros((n_rbps, *values.shape[1:]))
    np.add.at(counts, rbp_codes, np.isfinite(values))
    return np.divide(sums, counts, out=np.full_like(sums, np.nan), where=counts > 0)


def macro_rows(
    estimate: np.ndarray,
    replicates: np.ndarray,
    experiments: pd.DataFrame,
    confidence: float,
    null: float | None,
    q: np.ndarray | None,
    fdr: float,
    min_rbps: int = 2,
) -> list[dict[str, Any]]:
    """Mean over RBPs per cell-line group, with both intervals (see the module docstring).

    Parameters
    ----------
    estimate : numpy.ndarray
        ``[experiments]`` point values.
    replicates : numpy.ndarray
        ``[experiments, resamples]``.
    experiments : pandas.DataFrame
        ``rbp``, ``cell_line``.
    confidence : float
        Coverage.
    null : float or None
        Null value for the Wilcoxon test over RBPs and the significance counts (None: none).
    q : numpy.ndarray or None
        ``[experiments]`` BH q of each experiment's own test.
    fdr : float
        Significance level of ``q``.
    min_rbps : int
        RBPs with a value needed for the t interval and the Wilcoxon test over RBPs (NaN
        below; with 2 or 3 RBPs the t interval spans several units).
    """
    rows = []
    for group in GROUPS:
        keep = (
            np.ones(len(experiments), bool)
            if group == "all"
            else (experiments["cell_line"].to_numpy() == group)
        )
        if not keep.any():
            continue
        codes, names = pd.factorize(experiments["rbp"][keep])
        per_rbp = _rbp_means(estimate[keep], codes, len(names))
        per_rbp_rep = _rbp_means(replicates[keep], codes, len(names))
        finite = per_rbp[np.isfinite(per_rbp)]
        n = len(finite)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)  # all-NaN columns give NaN
            mean = float(np.nanmean(per_rbp)) if n else np.nan
            fixed = np.nanmean(per_rbp_rep, axis=0)
            f_low, f_high = m.percentile_interval(fixed, confidence)
        enough = n >= max(min_rbps, 2)
        half = (
            stats.t.ppf(0.5 + confidence / 2, n - 1) * finite.std(ddof=1) / np.sqrt(n)
            if enough
            else np.nan
        )
        row = {
            "group": group,
            "experiments": int(keep.sum()),
            "rbps": n,
            "mean": mean,
            "median": float(np.median(finite)) if n else np.nan,
            "fixed_low": float(f_low),
            "fixed_high": float(f_high),
            "rbps_low": mean - half,
            "rbps_high": mean + half,
        }
        if null is not None:
            centred = finite - null
            row["wilcoxon_p"] = (
                float(stats.wilcoxon(centred).pvalue) if enough and (centred != 0).any() else np.nan
            )
            row["rbps_above"] = int((finite > null).sum())
            if q is not None:
                e, qq = estimate[keep], q[keep]
                row["experiments_sig_above"] = int(((qq < fdr) & (e > null)).sum())
                row["experiments_sig_below"] = int(((qq < fdr) & (e < null)).sum())
        rows.append(row)
    return rows


def summary_table(
    intervals: pd.DataFrame,
    comparisons: pd.DataFrame,
    replicates: np.ndarray,
    experiments: pd.DataFrame,
    runs: list[str],
    cfg: DictConfig,
) -> pd.DataFrame:
    """Means over RBPs of every run's metrics and of every comparison's differences."""
    confidence, fdr = float(cfg.baseline.confidence), float(cfg.baseline.fdr)
    rows = []
    for r, run in enumerate(runs):
        part = intervals[intervals["run"] == run]
        for k, metric in enumerate(REPLICATED):
            mine = part[part["metric"] == metric]
            null = TESTED.get(metric)
            q = mine["q"].to_numpy() if metric in TESTED else None
            for row in macro_rows(
                mine["estimate"].to_numpy(),
                replicates[r, :, k, :].astype(np.float64),
                experiments,
                confidence,
                null,
                q,
                fdr,
            ):
                rows.append({"kind": "run", "name": run, "metric": metric} | row)
    for (family, comparison, a, b), part in (
        comparisons.groupby(["family", "comparison", "run_a", "run_b"], sort=False)
        if not comparisons.empty
        else []
    ):
        for metric in COMPARED:
            mine = part[part["metric"] == metric]
            k = REPLICATED.index(metric)
            diff = (
                replicates[runs.index(a), :, k, :].astype(np.float64)
                - replicates[runs.index(b), :, k, :]
            )
            for row in macro_rows(
                mine["delta"].to_numpy(),
                diff,
                experiments,
                confidence,
                0.0,
                mine["q"].to_numpy(),
                fdr,
            ):
                rows.append(
                    {"kind": "difference", "family": family, "name": comparison, "metric": metric}
                    | row
                )
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------------------------
# Heterogeneity, replication, score variance
# ---------------------------------------------------------------------------------------------


# ---------------------------------------------------------------------------------------------
# Heterogeneity, replication, score variance
# ---------------------------------------------------------------------------------------------


def heterogeneity_table(
    intervals: pd.DataFrame,
    replicates: np.ndarray,
    experiments: pd.DataFrame,
    runs: list[str],
    confidence: float,
    seed: int,
) -> pd.DataFrame:
    """How much the experiments differ, and how much ranking signal there is in either direction.

    Random effects (DerSimonian-Laird) on the per-RBP means (an RBP measured in both cell
    lines counts once; its SE from its averaged replicates), descriptive only: ``tau``, ``i2``
    and the prediction interval. ``observed_abs``: mean |AUROC - 0.5| over experiments;
    ``noise_floor_abs``: its expected value if every experiment's AUROC were 0.5
    (``SE * sqrt(2 / pi)``). ``rms_signal``: the bias-corrected root mean square
    ``sqrt(max(0, mean((AUROC - 0.5)^2 - SE^2)))`` over RBPs, with a percentile interval from
    resampling RBPs; it asks whether scores carry label information in either direction and is
    never used to rank runs (inverted ranking counts as signal).
    """
    codes, names = pd.factorize(experiments["rbp"])
    rng = np.random.default_rng(seed)
    draws = rng.integers(0, len(names), size=(2000, len(names)))
    rows = []
    for r, run in enumerate(runs):
        for metric in ("auroc", "concordance_cell", "concordance_pair"):
            k = REPLICATED.index(metric)
            part = intervals[(intervals["run"] == run) & (intervals["metric"] == metric)]
            estimate, se = part["estimate"].to_numpy(float), part["se"].to_numpy(float)
            per_rbp = _rbp_means(estimate, codes, len(names))
            per_rbp_rep = _rbp_means(replicates[r, :, k, :].astype(np.float64), codes, len(names))
            with np.errstate(invalid="ignore"):
                per_rbp_se = np.nanstd(per_rbp_rep, axis=1, ddof=1)
            summary = m.random_effects(per_rbp, per_rbp_se, confidence)
            centred = _rbp_means((estimate - 0.5) ** 2 - se**2, codes, len(names))
            finite = np.isfinite(centred)
            point = np.sqrt(max(0.0, float(np.nanmean(centred))))
            boot = np.sqrt(np.maximum(0.0, np.nanmean(np.where(finite, centred, np.nan)[draws], 1)))
            low, high = m.percentile_interval(boot, confidence)
            rows.append(
                {"run": run, "metric": metric, "rbps": int(np.isfinite(per_rbp).sum())}
                | summary
                | {
                    "observed_abs": float(np.nanmean(np.abs(estimate - 0.5))),
                    "noise_floor_abs": float(np.nanmean(se) * np.sqrt(2 / np.pi)),
                    "below_noise_floor": int(
                        (np.abs(estimate - 0.5) < se * np.sqrt(2 / np.pi)).sum()
                    ),
                    "rms_signal": point,
                    "rms_signal_low": float(low),
                    "rms_signal_high": float(high),
                }
            )
    return pd.DataFrame(rows)


def replication_table(intervals: pd.DataFrame, fdr: float) -> pd.DataFrame:
    """For the RBPs measured in both cell lines: do their AUROCs (and concordances) agree?

    ``sign_agree``: both on the same side of 0.5; ``sign_agree_expected``: the count expected if
    the sides were independent between cell lines; ``both_sig_below``: significantly below 0.5
    in both (BH q < fdr).
    """
    rows = []
    for (run, metric), part in intervals.groupby(["run", "metric"], sort=False):
        if metric not in ("auroc", "concordance_cell"):
            continue
        wide = part.pivot(index="rbp", columns="cell_line", values=["estimate", "q"])
        if ("estimate", "HepG2") not in wide or ("estimate", "K562") not in wide:
            continue
        both = wide.dropna(subset=[("estimate", "HepG2"), ("estimate", "K562")])
        h, k = both[("estimate", "HepG2")], both[("estimate", "K562")]
        n = len(both)
        if n < 3:
            continue
        above_h, above_k = (h > 0.5).mean(), (k > 0.5).mean()
        rho = stats.spearmanr(h, k)
        rows.append(
            {
                "run": run,
                "metric": metric,
                "rbps": n,
                "spearman": float(rho.statistic),
                "spearman_p": float(rho.pvalue),
                "sign_agree": int(((h > 0.5) == (k > 0.5)).sum()),
                "sign_agree_expected": float(
                    n * (above_h * above_k + (1 - above_h) * (1 - above_k))
                ),
                "both_sig_below": int(
                    (
                        (both[("q", "HepG2")] < fdr)
                        & (h < 0.5)
                        & (both[("q", "K562")] < fdr)
                        & (k < 0.5)
                    ).sum()
                ),
                "both_sig_above": int(
                    (
                        (both[("q", "HepG2")] < fdr)
                        & (h > 0.5)
                        & (both[("q", "K562")] < fdr)
                        & (k > 0.5)
                    ).sum()
                ),
            }
        )
    return pd.DataFrame(rows)


def run_correlations(metrics: pd.DataFrame) -> pd.DataFrame:
    """Spearman correlation between runs of the per-experiment AUROC and cell concordance."""
    rows = []
    for metric in ("auroc", "concordance_cell", "tpr", "tnr"):
        wide = metrics.pivot_table(index=["rbp", "cell_line"], columns="run", values=metric)
        corr = wide.corr(method="spearman")
        for a in corr.index:
            for b in corr.columns:
                rows.append({"metric": metric, "run_a": a, "run_b": b, "spearman": corr.loc[a, b]})
    return pd.DataFrame(rows)


def score_variance(metrics: pd.DataFrame) -> pd.DataFrame:
    """Per run: share of the score variance that lies between experiments (RBP offsets).

    From each experiment's size, mean and SD: total variance = within + between, between =
    sum n_e (mean_e - mean)^2 / N. A large share means the protein shifts all of an RBP's
    scores together, and pooled metrics mostly rank RBPs, not sites.
    """
    rows = []
    for run, part in metrics.groupby("run", sort=False):
        n = part["n_sites"].to_numpy(float)
        for score in ("margin", "probability"):
            mean, sd = part[f"mean_{score}"].to_numpy(float), part[f"sd_{score}"].to_numpy(float)
            grand = (n * mean).sum() / n.sum()
            between = (n * (mean - grand) ** 2).sum() / n.sum()
            within = (n * sd**2).sum() / n.sum()
            rows.append(
                {
                    "run": run,
                    "score": score,
                    "within": within,
                    "between": between,
                    "between_share": between / (between + within),
                }
            )
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------------------------
# Pooled metrics, verification of the cells
# ---------------------------------------------------------------------------------------------


def stage1_scores(cfg: DictConfig) -> ds.Dataset:
    """The stage-1 scores as the per-RBP tasks read them: one file per RBP.

    The combine step reads these, not the combined stage-1 table, so that the pooled metrics,
    histograms and ECDFs come from the same files as the per-RBP results (whose fingerprints
    :func:`load_results` checks), even if stage 1 redid an RBP without redoing its combine.
    """
    files = [str(rbp_tables(cfg, rbp)["predictions"]) for rbp in baseline_rbps(cfg)]
    return ds.dataset(files, format="parquet")


def pooled_metrics(cfg: DictConfig, runs: list[str]) -> pd.DataFrame:
    """Every site of a run at once (mixes RBP offsets with ranking within RBPs).

    The first ``baseline.pooled_resamples`` rows of the same gene weights give the intervals.
    """
    b = cfg.baseline
    tables = unify_tables(cfg)
    population = f"in_{b.subset}"
    sites = pd.read_parquet(tables["sites"], columns=["site_id", "gene_id", "label", population])
    sites = sites[sites[population]].reset_index(drop=True)
    universe = gene_universe(cfg)
    gene = np.searchsorted(universe, sites["gene_id"].astype(str).to_numpy())
    resamples = min(int(b.pooled_resamples), int(b.resamples))
    weights = gene_weights(cfg, len(universe))[:resamples]
    label = sites["label"].to_numpy()
    chunk = max(1, int(b.get("pooled_chunk", 25)))
    rows = []
    for run in runs:
        scores = (
            stage1_scores(cfg)
            .to_table(
                columns=["site_id", "margin", "probability", "prediction"],
                filter=ds.field("run") == run,
            )
            .to_pandas()
            .set_index("site_id")
            .reindex(sites["site_id"])
        )
        if scores["margin"].isna().any():
            raise BaselineError(f"pooled: {run} lacks scores of population sites")
        margin = scores["margin"].to_numpy(np.float64)
        probability = scores["probability"].to_numpy(np.float64)
        prediction = scores["prediction"].to_numpy().astype(np.int8)
        if float(b.threshold) != 0.0:  # as analyse_experiment: the configured margin cut
            prediction = (margin >= float(b.threshold)).astype(np.int8)
        values: dict[str, list[np.ndarray]] = {}
        point: dict[str, float] = {}
        for rows_w, store in (
            (np.ones((1, len(universe))), None),
            *((weights[s : s + chunk], True) for s in range(0, resamples, chunk)),
        ):
            w = np.asarray(rows_w, dtype=np.float64)[:, gene]
            result = {
                "auroc": m.weighted_auroc(margin, label, w),
                "auprc": m.weighted_average_precision(margin, label, w),
                "brier": m.weighted_mean((probability - label) ** 2, w),
                **m.class_rates(**m.confusion_counts(label, prediction, w)),
            }
            if store is None:
                point = {k: float(v[0]) for k, v in result.items()}
            else:
                for k, v in result.items():
                    values.setdefault(k, []).append(v)
        for metric, est in point.items():
            reps = np.concatenate(values[metric])
            low, high = m.percentile_interval(reps, float(b.confidence))
            rows.append(
                {
                    "run": run,
                    "metric": metric,
                    "estimate": est,
                    "low": float(low),
                    "high": float(high),
                    "resamples": resamples,
                }
            )
    return pd.DataFrame(rows)


def _nearest_positive(sites: pd.DataFrame, by: list[str]) -> np.ndarray:
    """Genomic distance from every negative to the nearest positive with the same ``by`` values.

    Negatives without such a positive are left out.
    """
    negatives = sites.loc[sites["label"] == 0, [*by, "start_col"]].sort_values("start_col")
    positives = (
        sites.loc[sites["label"] == 1, [*by, "start_col"]]
        .rename(columns={"start_col": "positive_start"})
        .sort_values("positive_start")
    )
    nearest = pd.merge_asof(
        negatives,
        positives,
        left_on="start_col",
        right_on="positive_start",
        by=by,
        direction="nearest",
    )
    distance = (nearest["start_col"] - nearest["positive_start"]).abs()
    return distance.dropna().to_numpy(float)


def population_sites(cfg: DictConfig, columns: list[str]) -> pd.DataFrame:
    """The stage-1 sites of ``baseline.subset``, with ``pair``: True for both sites of a
    two-site cell whose two sites (one positive, one negative) are in the subset."""
    population = f"in_{cfg.baseline.subset}"
    wanted = sorted({*columns, "match_cell", "label", "unambiguous_pair", population})
    sites = pd.read_parquet(unify_tables(cfg)["sites"], columns=wanted)
    sites = sites[sites[population]].reset_index(drop=True)
    size = sites.groupby("match_cell")["label"].transform("size")
    positives = sites.groupby("match_cell")["label"].transform("sum")
    sites["pair"] = sites["unambiguous_pair"].to_numpy(bool) & (size == 2) & (positives == 1)
    return sites


def verification_table(
    cfg: DictConfig, transcripts: tuple[pd.DataFrame, pd.DataFrame] | None = None
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Are the cells matched as described, and how far apart are the sites they hold?

    Parameters
    ----------
    cfg : DictConfig
        Config of the ``failure_analysis`` task.
    transcripts : tuple of pandas.DataFrame, optional
        :func:`src.failure_analysis.transcripts.read_transcripts` of the sites' genes; read
        from ``paths.gencode_gtf`` when None.

    Returns
    -------
    checks, distances
        ``checks``: cells whose sites differ in a matching column (expected 0 for each), the
        transcript checks of :func:`src.failure_analysis.transcripts.transcript_checks`, counts
        of cells and pairs. ``distances``: quantiles of the genomic distance between the
        positive and negative of a two-site cell, from each negative to the nearest evaluated
        positive of its cell, and to the nearest evaluated positive of its experiment on the
        same strand; the share below each window length (windows of that length overlap) and
        below 512 nt (rbpkit's ``neg_exclusion_nt``, applied to every annotated crosslink).
    """
    matching = [
        "gene_id",
        "RBP",
        "cell_line",
        "replicate",
        "region_col",
        "centre_base",
        "chrom_col",
        "strand_col",
    ]
    sites = population_sites(cfg, [*matching, "start_col", "end_col"])
    spread = sites.groupby("match_cell")[matching].nunique()
    checks: list[dict[str, Any]] = [
        {
            "check": f"cells whose sites differ in {column}",
            "units": "cells",
            "total": len(spread),
            "count": int((spread[column] > 1).sum()),
        }
        for column in matching
    ]
    pairs = sites[sites["pair"]]
    flagged = sites.loc[sites["unambiguous_pair"].to_numpy(bool), "match_cell"].nunique()
    checks.append(
        {
            "check": "two-site cells with both sites in the subset (unambiguous pairs)",
            "units": "two-site cells",
            "total": flagged,
            "count": pairs["match_cell"].nunique(),
        }
    )
    if transcripts is None:
        transcripts = read_transcripts(cfg.paths.gencode_gtf, sites["gene_id"].unique())
    found = transcript_checks(sites, *transcripts)
    checks += found.to_dict("records")
    checks = pd.DataFrame(checks)
    checks["share"] = checks["count"] / checks["total"].where(checks["total"] > 0)
    pos = pairs[pairs["label"] == 1].set_index("match_cell")["start_col"]
    neg = pairs[pairs["label"] == 0].set_index("match_cell")["start_col"]
    pair_distance = (pos - neg.reindex(pos.index)).abs().to_numpy(float)
    in_cell = _nearest_positive(sites, ["match_cell"])
    in_experiment = _nearest_positive(
        sites, ["RBP", "cell_line", "replicate", "chrom_col", "strand_col"]
    )
    lengths = [int(L) for L in cfg.unify.lengths]
    rows = []
    for name, values in (
        ("positive to negative of a two-site cell", pair_distance),
        ("negative to nearest evaluated positive of its cell", in_cell),
        ("negative to nearest evaluated positive of its experiment (same strand)", in_experiment),
    ):
        values = np.asarray(values, float)
        if not len(values):
            continue
        row = {"distance": name, "n": len(values)}
        row |= {
            f"q{int(q * 100):02d}": float(np.quantile(values, q))
            for q in (0.0, 0.05, 0.25, 0.5, 0.75, 0.95)
        }
        row["below_512"] = float((values < 512).mean())
        row |= {f"below_{L}": float((values < L).mean()) for L in lengths}
        rows.append(row)
    return checks, pd.DataFrame(rows)


# ---------------------------------------------------------------------------------------------
# Class-specific errors by feature
# ---------------------------------------------------------------------------------------------


def strata_intervals(
    strata: pd.DataFrame, replicates: np.ndarray, confidence: float
) -> pd.DataFrame:
    """Every stratum row with a percentile interval of each :data:`STRATUM_METRICS` value."""
    low, high = m.percentile_interval(replicates, confidence)
    out = strata.copy()
    for j, metric in enumerate(STRATUM_METRICS):
        out[f"{metric}_low"] = low[:, j]
        out[f"{metric}_high"] = high[:, j]
    return out


def reference_strata(strata: pd.DataFrame, by_run: bool = False) -> dict[Any, str]:
    """Per feature, the stratum with the most sites over all experiments (label-free): the
    reference of the contrasts.

    By default the first run's counts stand for every run (P2's features are site-level, so
    their strata hold the same sites in every run). With ``by_run`` the keys are ``(run,
    feature)`` and each run's own counts decide: a window-level feature is binned at each run's
    window length, so its largest stratum can differ between runs.
    """
    totals = strata.assign(n=strata["n_pos"] + strata["n_neg"])
    if by_run:
        sums = totals.groupby(["run", "feature", "stratum"])["n"].sum()
        return {
            (str(run), str(feature)): str(part.idxmax()[2])
            for (run, feature), part in sums.groupby(level=[0, 1])
        }
    sums = (
        totals.drop_duplicates(["rbp", "cell_line", "feature", "stratum"])
        .groupby(["feature", "stratum"])["n"]
        .sum()
    )
    return {feature: str(part.idxmax()[1]) for feature, part in sums.groupby(level=0)}


def strata_summary(
    strata: pd.DataFrame, replicates: np.ndarray, cfg: DictConfig, by_run: bool = False
) -> pd.DataFrame:
    """Per run, feature, stratum and metric: the mean over RBPs and the contrast with the
    reference stratum.

    The mean over RBPs counts each RBP once (mean of its cell lines with a value); the
    ``fixed`` interval comes from the shared gene replicates, the ``rbps`` interval is a t
    interval over RBPs. ``delta``: the stratum minus the reference stratum, within each
    experiment (both defined), averaged the same way, with a paired fixed interval, a t
    interval, the Wilcoxon p over RBPs and its BH q within the metric (over runs, features and
    strata). For TPR, the contrast compares true positives with false negatives across strata;
    for TNR, true negatives with false positives. The t intervals and Wilcoxon tests need
    ``baseline.min_rbps`` RBPs with a value (NaN below). ``by_run``: the reference stratum of
    each run from its own counts (:func:`reference_strata`).
    """
    confidence, fdr = float(cfg.baseline.confidence), float(cfg.baseline.fdr)
    min_rbps = int(cfg.baseline.min_rbps)
    references = reference_strata(strata, by_run)
    key = ["run", "feature", "stratum"]
    rows = []
    index = strata.reset_index(drop=True)
    for (run, feature), part in index.groupby(["run", "feature"], sort=False):
        reference = references[(str(run), str(feature))] if by_run else references[feature]
        ref_rows = part[part["stratum"] == reference].set_index(["rbp", "cell_line"])
        for stratum, sub in part.groupby("stratum", sort=False):
            sub = sub.set_index(["rbp", "cell_line"])
            experiments = sub.index.to_frame(index=False)
            for j, metric in enumerate(STRATUM_METRICS):
                values = sub[metric].to_numpy(float)
                reps = replicates[sub["row"].to_numpy(), j, :].astype(np.float64)
                base = {
                    "run": run,
                    "feature": feature,
                    "stratum": stratum,
                    "reference": reference,
                    "metric": metric,
                    "order": int(sub["order"].iloc[0]),
                }
                macro = macro_rows(values, reps, experiments, confidence, None, None, fdr, min_rbps)
                macro = [r for r in macro if r["group"] == "all"]
                row = base | (macro[0] if macro else {})
                if stratum != reference:
                    aligned = ref_rows.reindex(sub.index)
                    ok = aligned["row"].notna().to_numpy()
                    ref_values = aligned[metric].to_numpy(float)
                    ref_reps = np.full_like(reps, np.nan)
                    ref_reps[ok] = replicates[aligned["row"].to_numpy()[ok].astype(int), j, :]
                    delta = macro_rows(
                        values - ref_values,
                        reps - ref_reps,
                        experiments,
                        confidence,
                        0.0,
                        None,
                        fdr,
                        min_rbps,
                    )
                    delta = [r for r in delta if r["group"] == "all"]
                    if delta:
                        row |= {f"delta_{k}": v for k, v in delta[0].items() if k != "group"}
                rows.append(row)
    out = pd.DataFrame(rows)
    if "delta_wilcoxon_p" in out:
        out["delta_q"] = np.nan
        for _, part in out.groupby("metric"):
            out.loc[part.index, "delta_q"] = m.bh_qvalues(part["delta_wilcoxon_p"].to_numpy(float))
    return out.sort_values([*key[:2], "order", "metric"]).reset_index(drop=True)


def feature_outcomes(strata: pd.DataFrame) -> pd.DataFrame:
    """Composition of the outcome groups by stratum, summed over experiments, per run.

    ``share_<outcome>``: the share of the run's true positives (TP), false negatives (FN),
    true negatives (TN) and false positives (FP) that fall in the stratum; the differences
    ``tp_vs_fn`` and ``tn_vs_fp`` compare groups of the same annotated class, ``tp_vs_fp`` and
    ``tn_vs_fn`` groups of the same prediction. Descriptive: pooled over experiments.
    """
    totals = strata.groupby(["run", "feature", "stratum", "order"], as_index=False)[
        ["n_pos", "n_neg", "tp", "fn", "tn", "fp"]
    ].sum()
    for outcome in ("tp", "fn", "tn", "fp"):
        group_total = totals.groupby(["run", "feature"])[outcome].transform("sum")
        totals[f"share_{outcome}"] = totals[outcome] / group_total.where(group_total > 0)
    totals["tp_vs_fn"] = totals["share_tp"] - totals["share_fn"]
    totals["tn_vs_fp"] = totals["share_tn"] - totals["share_fp"]
    totals["tp_vs_fp"] = totals["share_tp"] - totals["share_fp"]
    totals["tn_vs_fn"] = totals["share_tn"] - totals["share_fn"]
    return totals.sort_values(["run", "feature", "order"]).reset_index(drop=True)


# ---------------------------------------------------------------------------------------------
# Score histograms
# ---------------------------------------------------------------------------------------------


def ecdf_grid(values: np.ndarray, group: np.ndarray, n_groups: int, points: int) -> np.ndarray:
    """``[groups, points]`` inverted-CDF quantiles of ``values`` within each group, at
    probabilities 0, 1 / (points - 1), ..., 1: the empirical CDF of every group on a common grid
    (exact at those probabilities, ties included). NaN for an empty group."""
    order = np.lexsort((values, group))
    sorted_values, sorted_group = values[order], group[order]
    counts = np.bincount(sorted_group, minlength=n_groups)
    first = np.r_[0, np.cumsum(counts)[:-1]]
    p = np.linspace(0.0, 1.0, points)
    # smallest k with k / n >= p (k >= 1), tolerant of rounding in p * n
    k = np.maximum(np.ceil(p[None, :] * counts[:, None] - 1e-9), 1).astype(np.int64)
    index = first[:, None] + np.minimum(k, np.maximum(counts[:, None], 1)) - 1
    grid = sorted_values[np.clip(index, 0, max(len(sorted_values) - 1, 0))]
    return np.where(counts[:, None] > 0, grid, np.nan)


def score_tables(cfg: DictConfig, runs: list[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Score histograms and empirical CDFs per run, experiment, class and score.

    Histograms (for densities pooled over experiments): probability on
    ``baseline.histogram_bins`` equal bins on [0, 1]; margin on equal bins between the run's
    0.1 and 99.9 % quantiles, values outside counted in the end bins. ECDFs (for the
    per-experiment panels, each on its own range): ``baseline.ecdf_points`` inverted-CDF
    quantiles per experiment (:func:`ecdf_grid`), which handle the frozen arms' bf16 ties
    exactly.

    Returns
    -------
    histograms, ecdf : pandas.DataFrame
        ``ecdf`` has ``run, rbp, cell_line, class, score, p, value``.
    """
    b = cfg.baseline
    tables = unify_tables(cfg)
    population = f"in_{b.subset}"
    sites = pd.read_parquet(
        tables["sites"], columns=["site_id", "RBP", "cell_line", "label", population]
    )
    sites = sites[sites[population]].reset_index(drop=True)
    group, keys = pd.factorize(
        pd.MultiIndex.from_frame(sites[["RBP", "cell_line", "label"]]), sort=True
    )
    n_groups, bins = len(keys), int(b.histogram_bins)
    points = int(b.get("ecdf_points", 101))
    rows, ecdf_rows = [], []
    for run in runs:
        scores = (
            stage1_scores(cfg)
            .to_table(columns=["site_id", "margin", "probability"], filter=ds.field("run") == run)
            .to_pandas()
            .drop_duplicates("site_id")
            .set_index("site_id")
            .reindex(sites["site_id"])
        )
        for score in ("probability", "margin"):
            values = scores[score].to_numpy(float)
            if score == "probability":
                edges = np.linspace(0.0, 1.0, bins + 1)
            else:
                low, high = np.nanquantile(values, [0.001, 0.999])
                edges = np.linspace(low, high if high > low else low + 1e-6, bins + 1)
            index = np.clip(np.searchsorted(edges, values, side="right") - 1, 0, bins - 1)
            ok = np.isfinite(values)
            grid = ecdf_grid(values[ok], group[ok], n_groups, points)
            ecdf_rows.append(
                pd.DataFrame(
                    {
                        "run": run,
                        "rbp": np.repeat(keys.get_level_values(0).to_numpy(), points),
                        "cell_line": np.repeat(keys.get_level_values(1).to_numpy(), points),
                        "class": np.repeat(
                            np.where(
                                keys.get_level_values(2).to_numpy() == 1, "positive", "negative"
                            ),
                            points,
                        ),
                        "score": score,
                        "p": np.tile(np.linspace(0.0, 1.0, points), n_groups),
                        "value": grid.ravel(),
                    }
                )
            )
            counts = np.bincount(group[ok] * bins + index[ok], minlength=n_groups * bins).reshape(
                n_groups, bins
            )
            for g, (rbp, cell_line, label) in enumerate(keys):
                rows.append(
                    pd.DataFrame(
                        {
                            "run": run,
                            "rbp": rbp,
                            "cell_line": cell_line,
                            "class": "positive" if label == 1 else "negative",
                            "score": score,
                            "left": edges[:-1],
                            "right": edges[1:],
                            "count": counts[g],
                        }
                    )
                )
    return pd.concat(rows, ignore_index=True), pd.concat(ecdf_rows, ignore_index=True)


# ---------------------------------------------------------------------------------------------
# Orchestration and report
# ---------------------------------------------------------------------------------------------

KEY = ["run", "rbp", "cell_line"]


def run_table(cfg: DictConfig, runs: list[str]) -> pd.DataFrame:
    """The runs analysed, described by stage 1's ``runs.csv``."""
    path = unify_dir(cfg) / "runs.csv"
    columns = [
        "run",
        "arm",
        "length",
        "label",
        "encoder",
        "tuning",
        "training_split",
        "training_fold",
        "epoch_selection",
        "epoch",
        "val_mcc",
    ]
    table = pd.read_csv(path)
    table = table[[c for c in columns if c in table.columns]]
    return table.set_index("run").reindex(runs).reset_index()


def _fmt(value: Any, digits: int = 3) -> str:
    if value is None or (isinstance(value, float) and not np.isfinite(value)):
        return "nan"
    if isinstance(value, (float, np.floating)):
        return f"{value:.{digits}f}"
    return str(value)


def _interval(row: pd.Series, low: str, high: str, digits: int = 3) -> str:
    return f"[{_fmt(row.get(low), digits)}, {_fmt(row.get(high), digits)}]"


def _macro(
    summary: pd.DataFrame, kind: str, name: str, metric: str, group: str = "all"
) -> pd.Series:
    part = summary[
        (summary["kind"] == kind)
        & (summary["name"] == name)
        & (summary["metric"] == metric)
        & (summary["group"] == group)
    ]
    return part.iloc[0] if len(part) else pd.Series(dtype=object)


def headline_table(summary: pd.DataFrame, runs: list[str], labels: dict[str, str]) -> pd.DataFrame:
    """Mean over RBPs of the main metrics per run, with the fixed-RBP and RBP intervals."""
    rows = []
    for run in runs:
        row: dict[str, Any] = {"run": labels.get(run, run)}
        for metric, name in (
            ("auroc", "AUROC"),
            ("concordance_cell", "within-cell"),
            ("concordance_pair", "two-site pairs"),
            ("auprc", "AUPRC"),
            ("balanced_accuracy", "BA"),
            ("mcc", "MCC"),
            ("tpr", "TPR"),
            ("tnr", "TNR"),
            ("predicted_positive", "f"),
        ):
            s = _macro(summary, "run", run, metric)
            row[name] = _fmt(s.get("mean")) if len(s) else "nan"
        s = _macro(summary, "run", run, "auroc")
        row["AUROC genes CI"] = _interval(s, "fixed_low", "fixed_high")
        row["AUROC RBPs CI"] = _interval(s, "rbps_low", "rbps_high")
        row["exp. AUROC > 0.5"] = s.get("experiments_sig_above", "nan")
        row["exp. AUROC < 0.5"] = s.get("experiments_sig_below", "nan")
        rows.append(row)
    return pd.DataFrame(rows)


def difference_table(
    summary: pd.DataFrame, family: str, metrics: list[str], labels: dict[str, str]
) -> pd.DataFrame:
    """Mean over RBPs of the paired differences of one comparison family."""
    part = summary[(summary["kind"] == "difference") & (summary["family"] == family)]
    rows = []
    for name in part["name"].drop_duplicates():
        a, b = name.split(" - ")
        for metric in metrics:
            s = _macro(summary, "difference", name, metric)
            if not len(s):
                continue
            rows.append(
                {
                    "comparison": f"{labels.get(a, a)} - {labels.get(b, b)}",
                    "metric": metric,
                    "mean difference": _fmt(s.get("mean"), 4),
                    "genes CI": _interval(s, "fixed_low", "fixed_high", 4),
                    "RBPs CI": _interval(s, "rbps_low", "rbps_high", 4),
                    "Wilcoxon p": _fmt(s.get("wilcoxon_p"), 4),
                    "exp. up": s.get("experiments_sig_above", "nan"),
                    "exp. down": s.get("experiments_sig_below", "nan"),
                    "exp.": s.get("experiments", "nan"),
                }
            )
    return pd.DataFrame(rows)


def category_counts(table: pd.DataFrame, column: str, labels: dict[str, str]) -> pd.DataFrame:
    """Experiments per comparison and value of ``column``."""
    if table.empty:
        return pd.DataFrame()
    counts = table.groupby(["comparison", column]).size().unstack(fill_value=0)
    counts.index = [
        f"{labels.get(c.split(' - ')[0], c.split(' - ')[0])} - "
        f"{labels.get(c.split(' - ')[1], c.split(' - ')[1])}"
        for c in counts.index
    ]
    return counts.reset_index(names="comparison")


def window_feature_note(
    strata: pd.DataFrame, distances: pd.DataFrame, run_info: pd.DataFrame
) -> str:
    """How ``nearest_positive`` and ``positives_in_window`` separate the classes, from the data.

    Parameters
    ----------
    strata : pandas.DataFrame
        Per run, experiment, feature and stratum: ``order``, ``n_pos``, ``n_neg``.
    distances : pandas.DataFrame
        :func:`verification_table`'s distances (``q00``: the closest pair).
    run_info : pandas.DataFrame
        ``run``, ``length``: the population of a length is the same in all its runs.

    Returns
    -------
    str
        One paragraph of the report.
    """
    near = distances[distances["distance"].str.contains("of its experiment", regex=False)]
    closest = int(near["q00"].iloc[0]) if len(near) else None
    first = run_info.drop_duplicates("length").sort_values("length")
    counted = []
    for run, length in zip(first["run"], first["length"], strict=True):
        part = strata[
            (strata["run"] == run)
            & (strata["feature"] == "positives_in_window")
            & (strata["order"] > 0)
        ]
        counted.append((int(length), int(part["n_neg"].sum()), int(part["n_pos"].sum())))
    with_neg = [f"{n:,} at {length} nt" for length, n, _ in counted if n]
    without = [str(length) for length, n, _ in counted if not n]
    near_part = strata[
        (strata["run"] == first["run"].iloc[0])
        & (strata["feature"] == "nearest_positive")
        & (strata["order"] == 0)
    ]
    text = (
        "The features `nearest_positive` and `positives_in_window` differ between the classes "
        "by construction. "
    )
    if closest is not None:
        text += (
            f"No negative lies closer than {closest:,} nt to a positive of its experiment "
            "(`distances.csv`); a centred window reaches (length - 1) / 2 nt to each side, so a "
            "negative's window holds another positive only where it was shifted at a gene end: "
        )
    text += ", ".join(with_neg) if with_neg else "no negative at any length"
    if without:
        text += f"; none at {', '.join(without)} nt"
    longest = counted[-1]
    text += (
        f" (positives with another positive in the window: {longest[2]:,} at {longest[0]} nt). "
        f"The first `nearest_positive` stratum holds {int(near_part['n_neg'].sum()):,} "
        f"negatives and {int(near_part['n_pos'].sum()):,} positives. Their strata therefore "
        "hold different kinds of positives and negatives: compare their within-class contrasts "
        "(TPR: true positives against false negatives; TNR: true negatives against false "
        "positives), not AUROC or concordance across strata."
    )
    return text


def write_report(path: Path, context: dict[str, Any]) -> None:
    """Write ``report.md`` from the tables of :func:`combine_baseline`."""
    c = context
    cfg, labels, runs = c["cfg"], c["labels"], c["runs"]
    b = cfg.baseline
    fdr = float(b.fdr)
    metrics, summary = c["metrics"], c["summary"]
    lines: list[str] = []
    add = lines.append
    add("# P2: baseline performance, matched discrimination and class-specific errors")
    add("")
    add(
        f"Written {c['written']} by `src/failure_analysis/baseline_combine.py` (commit "
        f"{c['commit']}). Schema `{SCHEMA}`. Gene-level Poisson bootstrap with {int(b.resamples)} "
        f"replicates (seed {int(b.seed)}), {int(float(b.confidence) * 100)} % percentile "
        f"intervals, Benjamini-Hochberg at q < {fdr}."
    )
    add("")
    add("## Population")
    add("")
    add(
        f"Subset `{b.subset}` of stage 1: the sites every run scored. {c['n_sites']:,} sites "
        f"({c['n_pos']:,} positives, {c['n_neg']:,} negatives) in {c['n_experiments']} "
        f"experiments (RBP x cell line: {c['per_cell_line']}), {c['n_rbps']} RBPs, "
        f"{c['n_genes']:,} genes. Stage 1 lists {c['n_all_sites']:,} sites; the "
        f"{c['n_all_sites'] - c['n_sites']} left out lack a valid score of at least one run "
        "(stage 1 `exclusions.csv`)."
    )
    add("")
    add("## How to read this report")
    add("")
    add(
        "- **Labels are the eCLIP annotation.** A negative is an annotated negative: rbpkit "
        "placed it at least 512 nt from every annotated crosslink of the experiment, so no "
        "annotated crosslink lies inside its centred window of up to 1001 nt (windows shifted "
        "at a gene end can hold one: counts in section 5). It is not a confirmed "
        "non-binding site (binding below the detection limit remains possible), and a false "
        "positive is a disagreement with the annotation, not a confirmed error."
    )
    add(
        "- **One trained checkpoint per arm.** A difference between two runs is a difference "
        "between two trained checkpoints on these sites. Training variability (seed, epoch "
        "choice) is not in any interval, so encoder-level statements rest on the means over "
        "RBPs with the RBP interval, and remain statements about these checkpoints."
    )
    add(
        "- **Two intervals for a mean over RBPs** (each RBP counts once: the mean of its cell "
        "lines). *Genes CI*: genes resampled (one weight matrix shared by all experiments, "
        "genes treated as a sample whose effects are shared across RBPs): 'on these RBPs and "
        "their genes'. *RBPs CI*: t interval over RBPs, with the Wilcoxon test: 'for RBPs like "
        "these'. Claims about encoders use the second."
    )
    add(
        "- **Concordance** pairs a positive only with negatives of its stratum and counts every "
        "positive once (the share of its stratum's negatives scored below it, ties 1/2). In a "
        "stratum of one positive and one negative this is the matched-pair ranking accuracy. "
        "`_pairs` columns pool every positive-negative pair instead (large cells dominate)."
    )
    add(
        "- **Which class errs is the threshold, not the model.** Every experiment has as many "
        "positives as negatives, so FNR - FPR = 1 - 2f exactly (f: fraction predicted "
        "positive), TPR = BA + (f - 1/2) and TNR = BA - (f - 1/2). The class that collects the "
        "errors at the original rule (probability >= 0.5) shows where that rule cuts the "
        "scores. Discrimination is read from AUROC, concordance and the rank measures "
        "(precision in the top decile of scores, NPV in the bottom decile), threshold "
        "location from f, calibration from the calibration offset and slope (logistic "
        "recalibration of the labels on the margin). Brier mixes calibration and "
        "discrimination and is reported as an overall score only."
    )
    add(
        "- **Thresholded metrics in collapsed experiments** (f < "
        f"{float(b.collapse)} or > {1 - float(b.collapse)}) are reported but not tested or "
        "categorised; undefined precisions and MCC are NaN, not 0."
    )
    add(
        "- p values: normal approximation with the bootstrap SE (`intervals.csv`, "
        "`comparisons.csv`); q: BH within a run (or comparison) and metric, over experiments. "
        "No classification threshold was tuned on these sites: the original rule is used, and "
        "no arm saved validation predictions from which to choose another."
    )
    add("")
    add("## 1. Runs")
    add("")
    runs_table = c["run_info"].copy()
    precision = metrics.groupby("run")["distinct_margin"].median()
    runs_table["median distinct margins per experiment"] = runs_table["run"].map(precision)
    runs_table["run"] = runs_table["run"].map(lambda r: f"{labels.get(r, r)} (`{r}`)")
    keep = [
        "run",
        "encoder",
        "training_split",
        "training_fold",
        "epoch_selection",
        "epoch",
        "val_mcc",
        "median distinct margins per experiment",
    ]
    add(_markdown(runs_table[[k for k in keep if k in runs_table]]))
    add("")
    frozen = metrics[metrics["run"].str.startswith("frozen_")]
    add(
        "The frozen arms stored margins in bfloat16 (the median distinct margins per experiment "
        "above), so exact ties are frequent: ties count 1/2 in every rank measure. Tied "
        "positive-negative pairs per experiment reach "
        f"{_fmt(frozen['tied_global'].max())} globally and {_fmt(frozen['tied_cell'].max())} "
        "within cells (`tied_global`, `tied_cell`, `tied_pair`, `modal_tie_share` in "
        "`metrics.csv`). A margin of exactly 0 (probability 0.5) counts as predicted "
        f"positive: {int(metrics['zero_margin_sites'].sum()):,} run-site scores, as in stage "
        "1's predictions (sites whose stage-1 prediction differs from margin >= 0: "
        f"{int(metrics['prediction_rule_mismatch'].sum())}). The frozen arms chose their epoch "
        "on their own validation MCC (`val_mcc`); the released model has no held-out set."
    )
    add("")
    add("## 2. Performance, mean over RBPs")
    add("")
    add(_markdown(headline_table(summary, runs, labels)))
    add("")
    add(
        "exp. AUROC > 0.5 / < 0.5: experiments whose AUROC differs from 0.5 at BH q < "
        f"{fdr}. Every metric, with both intervals and per cell line: `summary.csv`; per "
        "experiment: `metrics.csv` and `intervals.csv`."
    )
    add("")
    add("## 3. Collapse, spread and inverted ranking")
    add("")
    flag_counts = (
        metrics.groupby("run")
        .agg(
            experiments=("rbp", "size"),
            collapsed=("collapsed", "sum"),
            collapsed_ci=("collapsed_ci", "sum"),
            near_constant_probability=("near_constant_probability", "sum"),
            near_constant_relative=("near_constant_relative", "sum"),
            ranking_below=("ranking", lambda s: int((s == "below chance").sum())),
            ranking_above=("ranking", lambda s: int((s == "above chance").sum())),
            cell_below=("cell_ranking", lambda s: int((s == "below chance").sum())),
            cell_above=("cell_ranking", lambda s: int((s == "above chance").sum())),
        )
        .reindex(runs)
        .reset_index()
    )
    flag_counts["run"] = flag_counts["run"].map(lambda r: labels.get(r, r))
    add(_markdown(flag_counts))
    add("")
    add(
        f"collapsed: f < {float(b.collapse)} or > {1 - float(b.collapse)} (gates the tests of "
        "thresholded metrics); collapsed_ci: the whole 95 % interval of f lies there. "
        "near_constant: "
        f"probability IQR < {float(b.near_constant.probability_iqr)}, or margin IQR < "
        f"{float(b.near_constant.relative_iqr)} x the run's median within-experiment margin SD. "
        "ranking / cell: AUROC / within-cell concordance significantly below or above 0.5."
    )
    add("")
    het = c["heterogeneity"]
    het = het[het["metric"] == "auroc"].copy()
    het["run"] = het["run"].map(lambda r: labels.get(r, r))
    add(
        "Is an AUROC below 0.5 noise or systematic inversion? Between-experiment spread "
        "(random effects on per-RBP means; descriptive) and the ranking signal in either "
        "direction (bias-corrected RMS of AUROC - 0.5 over RBPs, interval from resampling "
        "RBPs; it counts inversion as signal and never ranks runs):"
    )
    add("")
    add(
        _markdown(
            het[
                [
                    "run",
                    "rbps",
                    "mean",
                    "tau",
                    "i2",
                    "prediction_low",
                    "prediction_high",
                    "observed_abs",
                    "noise_floor_abs",
                    "below_noise_floor",
                    "rms_signal",
                    "rms_signal_low",
                    "rms_signal_high",
                ]
            ]
        )
    )
    add("")
    rep = c["replication"]
    if not rep.empty:
        rep = rep.copy()
        rep["run"] = rep["run"].map(lambda r: labels.get(r, r))
        add(
            "The RBPs measured in both cell lines: do their AUROCs (and within-cell "
            "concordances) agree? `sign_agree_expected` is the count expected if the sides of "
            "0.5 were independent between cell lines."
        )
        add("")
        add(_markdown(rep))
        add("")
    add("## 4. Matched discrimination (stage 3)")
    add("")
    add("Are the cells matched as described? (population sites; expected 0 for the first rows)")
    add("")
    add(_markdown(c["checks"]))
    add("")
    add(_markdown(c["distances"]))
    add("")
    add(
        "Concordance by level, mean over RBPs (primary: each positive once; `pairs`: every "
        "pair once). A drop from `global` to the nested levels under the pair weighting but "
        "not under the primary one is a weighting effect (large cells), not matching."
    )
    add("")
    level_rows = []
    for run in runs:
        row = {"run": labels.get(run, run)}
        for level in LEVELS:
            s = _macro(summary, "run", run, f"concordance_{level}")
            row[level] = _fmt(s.get("mean")) if len(s) else "nan"
            if level in POOLED:
                s = _macro(summary, "run", run, f"concordance_{level}_pairs")
                row[f"{level} (pairs)"] = _fmt(s.get("mean")) if len(s) else "nan"
        level_rows.append(row)
    add(_markdown(pd.DataFrame(level_rows)))
    add("")
    conc = (
        metrics.groupby("run")[
            [
                "effective_genes_cell",
                "top_gene_share_cell",
                "effective_genes_cell_pairs",
                "top_gene_share_cell_pairs",
                "pairs_overlapping",
                "pair_spearman",
                "pair_spearman_apart",
            ]
        ]
        .median()
        .reindex(runs)
        .reset_index()
    )
    conc["run"] = conc["run"].map(lambda r: labels.get(r, r))
    add(
        "Concentration of the within-cell concordance (medians over experiments): effective "
        "number of genes and the largest gene's share of the weight, under the primary and "
        "the pair weighting; two-site pairs whose windows overlap; within-pair rank "
        "correlation of the two margins (per experiment, never pooled), over all pairs and "
        "over pairs with windows apart."
    )
    add("")
    add(_markdown(conc))
    add("")
    add("## 5. Class-specific errors")
    add("")
    dec_rows = []
    for run in runs:
        row = {"run": labels.get(run, run)}
        for metric, name in (
            ("predicted_positive", "f"),
            ("balanced_accuracy", "BA"),
            ("tpr", "TPR"),
            ("tnr", "TNR"),
            ("top_decile_precision", "top-decile precision"),
            ("bottom_decile_npv", "bottom-decile NPV"),
            ("calibration_offset", "calibration offset"),
            ("calibration_slope", "calibration slope"),
            ("mean_probability_pos", "mean p positives"),
            ("mean_probability_neg", "mean p negatives"),
        ):
            s = _macro(summary, "run", run, metric)
            row[name] = _fmt(s.get("mean")) if len(s) else "nan"
        balance = metrics.loc[metrics["run"] == run, "error_balance"].value_counts()
        row["mostly FN / FP / balanced"] = (
            f"{balance.get('mostly false negatives', 0)} / "
            f"{balance.get('mostly false positives', 0)} / {balance.get('balanced', 0)}"
        )
        dec_rows.append(row)
    add(
        "Threshold location and discrimination (means over RBPs). `mostly FN / FP / "
        "balanced` counts experiments by the side of f = 0.5 (BH q < "
        f"{fdr}, or f = 0 or 1 in every replicate, where no test is possible): with balanced "
        "classes this is the same as FNR > FPR. The rank measures are "
        "0.5 without discrimination; a calibration offset of 0 and slope of 1 mean "
        "calibrated margins."
    )
    add("")
    add(_markdown(pd.DataFrame(dec_rows)))
    add("")
    fits = 2 * int(b.resamples) * len(metrics)
    add(
        "Calibration fits without a finite solution (a replicate without one of the classes, "
        f"or separation): {int(metrics['calibration_undefined'].sum()):,} of {fits:,} replicate "
        "fits (`calibration_undefined` in `metrics.csv`); the offset is solved by bracketed "
        "Newton steps, so it converges wherever it exists."
    )
    add("")
    out_rows = []
    for run in runs:
        row = {"run": labels.get(run, run)}
        for prefix, scope in (("cell", "all cells"), ("pair", "two-site cells")):
            for outcome in PAIR_OUTCOMES:
                s = _macro(summary, "run", run, f"{prefix}_{outcome}")
                row[f"{outcome} ({scope})"] = _fmt(s.get("mean")) if len(s) else "nan"
        s = _macro(summary, "run", run, "pair_log_odds_ratio")
        row["pair log OR"] = _fmt(s.get("mean")) if len(s) else "nan"
        out_rows.append(row)
    add(
        "Matched outcome of a positive and a negative of its cell at the original rule "
        "(all cells: a positive with a random negative of its cell, each positive once; "
        "two-site cells: the pair itself). `pair log OR`: association of the two members' "
        "outcomes within an experiment (0 = independent given the pairs' own TPR and TNR); "
        "negative values mean a pair tends to be scored high or low together."
    )
    add("")
    add(_markdown(pd.DataFrame(out_rows)))
    add("")
    hc_rows = []
    for run in runs:
        row = {"run": labels.get(run, run)}
        for metric in (
            "high_conf_fp_rate",
            "high_conf_fn_rate",
            "top_scored_neg_rate",
            "bottom_scored_pos_rate",
        ):
            s = _macro(summary, "run", run, metric)
            row[metric] = _fmt(s.get("mean")) if len(s) else "nan"
        mine = metrics[metrics["run"] == run]
        row["high-confidence errors per site (absolute rule)"] = _fmt(
            (mine["high_conf_fp"].sum() + mine["high_conf_fn"].sum()) / mine["n_sites"].sum()
        )
        hc_rows.append(row)
    add(
        "High-confidence errors. Absolute rule (predefined): negatives with p >= "
        f"{float(b.high_confidence.false_positive)}, positives with p <= "
        f"{float(b.high_confidence.false_negative)}; it depends on each run's probability "
        "scale. Rank rule (predefined, label-free): negatives in the top "
        f"{int(float(b.high_confidence.quantile) * 100)} % and positives in the bottom "
        f"{int(float(b.high_confidence.quantile) * 100)} % of the run's scores of the "
        f"experiment; {float(b.high_confidence.quantile)} without discrimination. The sets are "
        "re-estimated in every replicate, and a block of tied scores cut by the set's edge "
        "enters by the fraction that fills it (`rank_tie_low`, `rank_tie_high`: share of the "
        "experiment's sites in that block)."
    )
    add("")
    add(_markdown(pd.DataFrame(hc_rows)))
    add("")
    strata_sum = c["strata_summary"]
    if not strata_sum.empty and "delta_q" in strata_sum:
        hits = strata_sum[
            (strata_sum["delta_q"] < fdr)
            & strata_sum["metric"].isin(["tpr", "tnr", "auroc", "concordance_cell"])
            & strata_sum["run"].isin(c["focus_runs"])
        ].copy()
        hits = hits.reindex(hits["delta_mean"].abs().sort_values(ascending=False).index)
        hits["run"] = hits["run"].map(lambda r: labels.get(r, r))
        add(
            "Errors by feature (stage-1 features; later stages add more). Per stratum, the "
            "mean over RBPs and the contrast with the feature's largest stratum (within "
            "experiments; Wilcoxon over RBPs, BH within the metric). For TPR the contrast "
            "compares true positives with false negatives, for TNR true negatives with false "
            "positives; AUROC and within-cell concordance are threshold-free. Intervals and "
            f"tests over RBPs need {int(b.min_rbps)} RBPs with a value in the stratum."
        )
        add("")
        add(window_feature_note(c["strata"], c["distances"], c["run_info"]))
        add("")
        add(
            f"Contrasts at BH q < {fdr} for the encoder runs and the released model at 1001 nt "
            f"({len(hits)} rows; all strata: `strata_summary.csv`):"
        )
        add("")
        cols = [
            "run",
            "feature",
            "stratum",
            "reference",
            "metric",
            "mean",
            "delta_mean",
            "delta_rbps_low",
            "delta_rbps_high",
            "delta_q",
            "rbps",
        ]
        add(_markdown(hits[[k for k in cols if k in hits]].head(60)))
        add("")
    add("## 6. Comparisons between runs")
    add("")
    for family, text in (
        ("encoders", "Encoders: frozen arms, same training fold, head and recipe."),
        ("training", "Training: released CORAL vs the frozen-encoder recipe, DNABERT-2, 1001 nt."),
        ("lengths", "Window length: released CORAL."),
    ):
        table = difference_table(
            summary,
            family,
            [
                "auroc",
                "concordance_cell",
                "top_decile_precision",
                "bottom_decile_npv",
                "balanced_accuracy",
                "predicted_positive",
                "tpr",
                "tnr",
                "mean_probability_pos",
                "mean_probability_neg",
                "probability_gap",
                "calibration_offset",
                "calibration_slope",
            ],
            labels,
        )
        if table.empty:
            continue
        add(f"### {text}")
        add("")
        add(_markdown(table))
        add("")
        cats = c["categories"]
        cats = cats[cats["family"] == family]
        ranking_title = (
            "Per experiment (ranking from the AUROC: better / worse at BH q < "
            f"{fdr}; equivalent if the 90 % interval lies within +/- {float(b.equivalence)})"
        )
        class_title = (
            "Sensitivity and specificity at the original rule (each change "
            f"significant and >= {float(b.min_rate_change)}; undefined where a run is "
            "collapsed)"
        )
        for column, title in (("category", ranking_title), ("class_change", class_title)):
            counts = category_counts(cats, column, labels)
            if counts.empty:
                continue
            add(f"{title}:")
            add("")
            add(_markdown(counts))
            add("")
    add("## 7. Sensitivity analyses and pooled metrics")
    add("")
    sens = c["sensitivity"]
    if not sens.empty:
        diff = (sens["sensitivity_auroc"] - sens["population_auroc"]).abs()
        # the extra sites belong to the experiment: the same count in every run scored
        extra = sens.drop_duplicates(["rbp", "cell_line"])
        add(
            f"Runs scored on the larger subset `{b.sensitivity_subset}` "
            f"({int(extra['extra_sites'].sum())} more sites in "
            f"{int((extra['extra_sites'] > 0).sum())} of {len(extra)} experiments; runs: "
            f"{sens['run'].nunique()}): largest |AUROC change| {diff.max():.5f} "
            f"(median {diff.median():.5f})."
        )
        add("")
    pooled = c["pooled"].copy()
    if not pooled.empty:
        pooled = pooled[pooled["metric"].isin(["auroc", "balanced_accuracy", "tpr", "tnr"])]
        pooled["run"] = pooled["run"].map(lambda r: labels.get(r, r))
        add(
            "Pooled metrics (all sites of a run at once): they mix each RBP's score offset "
            "with ranking within RBPs, so they are not the per-RBP summaries above. Share of "
            "the score variance between experiments: `score_variance.csv`."
        )
        add("")
        add(_markdown(pooled))
        add("")
    add("## 8. Not in P2")
    add("")
    add(
        "- HydraRNA: its context experiment covers 113k sites selected on gene length; adding "
        "it needs a stage-1 reader for its layout and its own common subset (awaiting "
        "approval)."
    )
    add(
        "- A validation-selected threshold: no arm saved validation predictions; it needs "
        "inference on rbpkit's eCLIP validation split or fold 256's val.csv (GPU, awaiting "
        "approval)."
    )
    add(
        "- Sensitivity and specificity against original RNA length and against training-set "
        "similarity: stages 4 and 5 (P3, P4) add these features to the same strata machinery."
    )
    add("- Per-class statistical models with feature x label interactions: P5 (stage 10).")
    add("")
    add("## Files")
    add("")
    for name, text in c["files"].items():
        add(f"- `{name}`: {text}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


FILES = {
    "metrics.csv": "per run and experiment: point estimates, counts, spread, ties, "
    "concentration, flags, validation MCC",
    "intervals.csv": "per run, experiment and replicated metric: estimate, 95 % and 90 % "
    "intervals, SE, share of undefined replicates, p, q",
    "comparisons.csv": "per comparison, experiment and metric: paired difference, intervals, "
    "SE, p, q",
    "categories.csv": "per comparison and experiment: ranking, location and class changes",
    "summary.csv": "means over RBPs of every metric and difference, both intervals, per "
    "cell-line group",
    "heterogeneity.csv": "random effects on per-RBP means, noise floor and RMS signal",
    "replication.csv": "agreement between cell lines of the RBPs measured in both",
    "run_correlations.csv": "Spearman correlation between runs of per-experiment metrics",
    "score_variance.csv": "share of score variance between experiments",
    "pooled.csv": "metrics over all sites of a run at once",
    "verification.csv": "checks of the cells: matching columns, transcripts, pairs",
    "distances.csv": "genomic distances within pairs and to the nearest positive",
    "sensitivity.csv": "AUROC on the larger sensitivity subset",
    "distributions.csv": "per run, experiment and class: score quantiles",
    "concordance.csv": "per run, experiment and level: strata, positives, pairs, values",
    "strata.csv": "per run, experiment, feature and stratum: counts, metrics, intervals",
    "strata_summary.csv": "per run, feature, stratum and metric: means over RBPs and "
    "contrasts with the reference stratum",
    "feature_outcomes.csv": "composition of TP, FN, TN, FP by stratum",
    "histograms.parquet": "score histograms per run, experiment and class (run-wide bins)",
    "ecdf.parquet": "per run, experiment, class and score: empirical CDF on a quantile grid",
    "gene_weights.npz": "the bootstrap's gene ids and [resamples, genes] weights, for reuse",
    "site_outcomes.parquet": "per site and run: outcome, high-confidence errors (absolute "
    "rule; rank-rule membership), site concordance",
    "pairs.parquet": "per two-site cell and run: margins, difference, outcome",
    "runs.csv": "the runs analysed (from stage 1)",
    "figures/": "PNG and PDF figures",
    "metadata.json": "settings, inputs, counts and timing",
}


def combine_baseline(cfg: DictConfig) -> Path:
    """Intervals, tests, comparisons, summaries, figures and ``report.md`` of P2.

    Parameters
    ----------
    cfg : DictConfig
        Config of the ``failure_analysis`` task.

    Returns
    -------
    Path
        ``<paths.failure_analysis_dir>/baseline``.
    """
    from src.failure_analysis import figures as fig

    b = cfg.baseline
    out = baseline_dir(cfg)
    started = datetime.now()
    results = load_results(cfg)
    runs, experiments = results["runs"], results["experiments"]
    point, replicates = results["metrics"], results["replicates"]
    confidence, fdr = float(b.confidence), float(b.fdr)
    rule_text = (
        "the original rule" if float(b.threshold) == 0.0 else f"margin cut {float(b.threshold):g}"
    )
    collapsed = collapsed_runs(point, experiments, runs, float(b.collapse))
    intervals = interval_table(point, replicates, experiments, runs, confidence, collapsed)
    run_info = run_table(cfg, runs)
    metrics = point.merge(flags(point, intervals, cfg), on=KEY, validate="one_to_one")
    metrics = metrics.merge(run_info[["run", "epoch", "val_mcc"]], on="run", how="left")
    comparisons = comparison_table(
        point, replicates, experiments, runs, comparison_list(cfg, runs), confidence, collapsed
    )
    category_table = categories(comparisons, cfg)
    summary = summary_table(intervals, comparisons, replicates, experiments, runs, cfg)
    heterogeneity = heterogeneity_table(
        intervals, replicates, experiments, runs, confidence, int(b.seed)
    )
    strata = results["strata"].reset_index(drop=True)
    strata["row"] = np.arange(len(strata))
    strata_table = strata_intervals(strata, results["strata_replicates"], confidence)
    strata_sum = strata_summary(strata, results["strata_replicates"], cfg)
    checks, distances = verification_table(cfg)
    tables: dict[str, pd.DataFrame] = {
        "metrics": metrics,
        "intervals": intervals,
        "comparisons": comparisons,
        "categories": category_table,
        "summary": summary,
        "heterogeneity": heterogeneity,
        "replication": replication_table(intervals, fdr),
        "run_correlations": run_correlations(point),
        "score_variance": score_variance(point),
        "pooled": pooled_metrics(cfg, runs),
        "verification": checks,
        "distances": distances,
        "sensitivity": results["sensitivity"],
        "distributions": results["distributions"],
        "concordance": results["concordance"],
        "strata": strata_table.drop(columns="row"),
        "strata_summary": strata_sum,
        "feature_outcomes": feature_outcomes(strata),
        "runs": run_info,
    }
    histograms, ecdf = score_tables(cfg, runs)
    universe = gene_universe(cfg)
    weights = gene_weights(cfg, len(universe))
    staging = out / f".combine.staging-{os.getpid()}"
    shutil.rmtree(staging, ignore_errors=True)
    try:
        (staging / "figures").mkdir(parents=True)
        for name, table in tables.items():
            table.to_csv(staging / f"{name}.csv", index=False)
        histograms.to_parquet(staging / "histograms.parquet", index=False)
        ecdf.to_parquet(staging / "ecdf.parquet", index=False)
        np.savez_compressed(
            staging / "gene_weights.npz", genes=universe.astype(str), weights=weights
        )  # fixed-width strings: loads without pickle
        results["site_outcomes"].to_parquet(staging / "site_outcomes.parquet", index=False)
        results["pairs"].to_parquet(staging / "pairs.parquet", index=False)
        labels = {str(k): str(v) for k, v in b.figures.labels.items()}
        encoders = [str(r) for r in b.figures.encoders]
        reference = [str(r) for r in b.figures.reference]
        lengths = [str(r) for r in b.figures.lengths]
        focus = [*encoders, *reference]
        colors = fig.run_colors(focus, reference)
        figures = staging / "figures"
        fig.heatmap(
            metrics,
            intervals,
            "auroc",
            focus,
            labels,
            figures,
            "auroc_by_encoder",
            fdr,
            True,
            "AUROC per experiment",
            "AUROC",
        )
        fig.heatmap(
            metrics,
            intervals,
            "auroc",
            lengths,
            labels,
            figures,
            "auroc_by_length",
            fdr,
            True,
            "AUROC per experiment, released CORAL by window length",
            "AUROC",
        )
        fig.heatmap(
            metrics,
            intervals,
            "concordance_cell",
            focus,
            labels,
            figures,
            "cell_concordance_by_encoder",
            fdr,
            True,
            "Within-cell concordance per experiment",
            "within-cell concordance",
        )
        fig.heatmap(
            metrics,
            intervals,
            "tpr",
            focus,
            labels,
            figures,
            "sensitivity_by_encoder",
            fdr,
            False,
            f"Sensitivity (TPR) at {rule_text}",
            "TPR",
        )
        fig.heatmap(
            metrics,
            intervals,
            "tnr",
            focus,
            labels,
            figures,
            "specificity_by_encoder",
            fdr,
            False,
            f"Specificity (TNR) at {rule_text}",
            "TNR",
        )
        fig.forest(
            intervals,
            "auroc",
            focus,
            labels,
            colors,
            figures,
            "auroc_forest",
            fdr,
            confidence=confidence,
        )
        fig.forest(
            intervals,
            "concordance_cell",
            focus,
            labels,
            colors,
            figures,
            "cell_concordance_forest",
            fdr,
            confidence=confidence,
        )
        fig.score_distributions(histograms, focus, labels, figures, "score_distributions")
        for score in ("margin", "probability"):
            fig.ecdf_by_experiment(
                ecdf, score, focus, labels, figures, f"{score}_ecdf_by_experiment"
            )
        fig.confusion_matrices(metrics, focus, labels, figures, "confusion_matrices")
        fig.concordance_levels(
            summary, LEVELS, focus, labels, colors, figures, "concordance_levels", confidence
        )
        fig.error_decomposition(metrics, focus, labels, colors, figures, "error_decomposition")
        comparisons_shown = [
            f"{a} - {c}" for _, a, c in comparison_list(cfg, runs) if a in focus and c in focus
        ]
        if comparisons_shown:
            fig.class_changes(
                category_table, comparisons_shown, labels, figures, "class_changes", fdr
            )
        fig.pair_deltas(results["pairs"], focus, labels, colors, figures, "pair_deltas")
        fig.length_trend(
            summary,
            lengths,
            [int(r.rsplit("_l", 1)[1]) for r in lengths],
            figures,
            "length_trend",
            confidence,
        )
        for metric, name in (
            ("tpr", "sensitivity_by_feature"),
            ("tnr", "specificity_by_feature"),
            ("concordance_cell", "cell_concordance_by_feature"),
        ):
            fig.feature_panels(
                strata_sum,
                metric,
                focus,
                labels,
                colors,
                figures,
                name,
                int(b.min_rbps),
                confidence=confidence,
            )
        sites_all = pd.read_parquet(unify_tables(cfg)["sites"], columns=["RBP", "cell_line"])
        context = {
            "cfg": cfg,
            "labels": labels,
            "runs": runs,
            "focus_runs": focus,
            "written": started.strftime("%Y-%m-%d %H:%M"),
            "commit": git_commit(),
            "metrics": metrics,
            "summary": summary,
            "run_info": run_info,
            "heterogeneity": heterogeneity,
            "replication": tables["replication"],
            "checks": checks,
            "distances": distances,
            "strata_summary": strata_sum,
            "strata": strata,
            "categories": category_table,
            "sensitivity": results["sensitivity"],
            "pooled": tables["pooled"],
            "n_sites": int(point.loc[point["run"] == runs[0], "n_sites"].sum()),
            "n_pos": int(point.loc[point["run"] == runs[0], "n_pos"].sum()),
            "n_neg": int(point.loc[point["run"] == runs[0], "n_neg"].sum()),
            "n_experiments": len(experiments),
            "per_cell_line": ", ".join(
                f"{k} {v}" for k, v in experiments["cell_line"].value_counts().sort_index().items()
            ),
            "n_rbps": experiments["rbp"].nunique(),
            "n_genes": int(population_sites(cfg, ["gene_id"])["gene_id"].nunique()),
            "n_all_sites": len(sites_all),
            "files": FILES,
        }
        write_report(staging / "report.md", context)
        metadata = {
            "schema": SCHEMA,
            "written": started.isoformat(timespec="seconds"),
            "commit": context["commit"],
            "settings": settings(cfg),
            "inputs": results["inputs"],  # per RBP: the stage-1 files read (path, size, mtime)
            "gene_weights": {
                "file": "gene_weights.npz",
                "sha256": weights_fingerprint(universe, weights),
                "genes": len(universe),
                "resamples": int(weights.shape[0]),
                "numpy": np.__version__,
            },
            "runs": runs,
            "experiments": len(experiments),
            "sites": context["n_sites"],
            "seconds": round((datetime.now() - started).total_seconds(), 1),
        }
        (staging / "metadata.json").write_text(
            json.dumps(metadata, indent=2) + "\n", encoding="utf-8"
        )
        for item in staging.iterdir():
            target = out / item.name
            if target.is_dir():
                shutil.rmtree(target)
            os.replace(item, target)
        staging.rmdir()
    except BaseException:  # a failed figure or write: leave no staging folder behind
        shutil.rmtree(staging, ignore_errors=True)
        raise
    log.info(
        "combine: %d experiments, %d runs in %.1f s",
        len(experiments),
        len(runs),
        metadata["seconds"],
    )
    return out
