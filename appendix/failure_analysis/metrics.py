"""Weighted metric kernels of the failure-mode analysis, vectorised over bootstrap replicates.

Every kernel takes per-site arrays and ``weights`` of shape ``[sites]`` (one value) or
``[replicates, sites]`` (one value per row). A site's weight is how often its gene was drawn
in a replicate of the gene-clustered bootstrap (:func:`poisson_weights`); unit weights give the
plain estimate. Ties in a score count one half wherever pairs are compared.

:func:`weighted_auroc` and :func:`group_terms` follow ``weighted_auroc`` and
``within_gene_terms`` of :mod:`src.coral_pipeline.rna_fm_context_compare`; they are carried
here so that this package does not depend on that module.
"""

from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
from scipy import stats


def poisson_weights(genes: int, resamples: int, seed: int) -> np.ndarray:
    """Gene weights of the Poisson bootstrap: how often each gene is drawn in each replicate.

    Parameters
    ----------
    genes : int
        Number of genes (columns).
    resamples : int
        Number of replicates (rows).
    seed : int
        Seed of the generator; the same seed gives the same matrix in every process.

    Returns
    -------
    numpy.ndarray
        ``[resamples, genes]`` uint8 draws of Poisson(1).
    """
    rng = np.random.default_rng(seed)
    return rng.poisson(1.0, size=(resamples, genes)).astype(np.uint8)


def _ratio(numerator: np.ndarray, denominator: np.ndarray, empty: float) -> np.ndarray:
    """``numerator / denominator`` with ``empty`` where the denominator is 0."""
    numerator, denominator = np.asarray(numerator, float), np.asarray(denominator, float)
    out = np.full(np.broadcast(numerator, denominator).shape, empty, dtype=float)
    np.divide(numerator, denominator, out=out, where=denominator != 0)
    return out


def weighted_auroc(scores: np.ndarray, labels: np.ndarray, weights: np.ndarray) -> np.ndarray:
    """AUROC with a weight per site: P(positive scores above negative), ties one half.

    Parameters
    ----------
    scores, labels : numpy.ndarray
        ``[sites]``; labels are 0 or 1.
    weights : numpy.ndarray
        ``[sites]`` or ``[replicates, sites]``.

    Returns
    -------
    numpy.ndarray
        One AUROC per row of ``weights`` (0-d for ``[sites]``); NaN without both labels.
    """
    order = np.argsort(scores, kind="stable")
    ordered, positive = scores[order], labels[order] == 1
    weights = np.asarray(weights)[..., order].astype(np.float64)
    new = np.r_[True, ordered[1:] != ordered[:-1]]  # first site of a run of equal scores
    first = np.maximum.accumulate(np.where(new, np.arange(len(new)), 0))
    last = np.r_[np.flatnonzero(new)[1:] - 1, len(new) - 1][np.cumsum(new) - 1]
    negatives = np.cumsum(weights * ~positive, axis=-1)
    below = np.where(first > 0, negatives[..., first - 1], 0.0)
    tied = negatives[..., last] - below
    positive_weights = weights * positive
    pairs = positive_weights.sum(-1) * negatives[..., -1]
    return _ratio((positive_weights * (below + 0.5 * tied)).sum(-1), pairs, np.nan)


def concordant_mass(
    scores: np.ndarray, labels: np.ndarray, weights: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Weighted positive-negative pairs ranked right (ties one half) and all weighted pairs.

    ``right / pairs`` is :func:`weighted_auroc`; sums of both over strata give a stratified
    AUROC (pairs only within a stratum).

    Parameters
    ----------
    scores, labels, weights : numpy.ndarray
        As in :func:`weighted_auroc`.

    Returns
    -------
    right, pairs : numpy.ndarray
        One value per row of ``weights``.
    """
    weights = np.asarray(weights, dtype=np.float64)
    positive = labels == 1
    pairs = (weights * positive).sum(-1) * (weights * ~positive).sum(-1)
    auroc = weighted_auroc(scores, labels, weights)
    return np.where(pairs > 0, auroc * pairs, 0.0), pairs


def group_terms(
    scores: np.ndarray, labels: np.ndarray, groups: np.ndarray, group_count: int
) -> tuple[np.ndarray, np.ndarray]:
    """Per group: positive-negative pairs ranked right (ties one half), and all such pairs.

    ``right.sum() / pairs.sum()`` is the within-group concordance: the chance that a positive
    scores above a negative of the same group.

    Parameters
    ----------
    scores, labels : numpy.ndarray
        ``[sites]``; labels are 0 or 1.
    groups : numpy.ndarray
        ``[sites]`` group index in ``0 ... group_count - 1``.
    group_count : int
        Number of groups.

    Returns
    -------
    right, pairs : numpy.ndarray
        ``[group_count]`` each; a group with one label has no pairs.
    """
    ranks = pd.Series(scores).groupby(groups).rank(method="average").to_numpy()
    positive = labels == 1
    n_positive = np.bincount(groups, weights=positive, minlength=group_count)
    n_all = np.bincount(groups, minlength=group_count)
    rank_sum = np.bincount(groups, weights=ranks * positive, minlength=group_count)
    return rank_sum - n_positive * (n_positive + 1) / 2, n_positive * (n_all - n_positive)


def site_concordance(scores: np.ndarray, labels: np.ndarray, groups: np.ndarray) -> np.ndarray:
    """Per site: the share of the other class in its group that it is ranked right against.

    A positive's value is the share of its group's negatives that score below it; a negative's
    value is the share of its group's positives that score above it (ties one half). The mean
    over a group's positives (or negatives) is the group's concordance. NaN for a site whose
    group lacks the other class.

    Parameters
    ----------
    scores, labels, groups : numpy.ndarray
        ``[sites]``; labels are 0 or 1; any hashable group key.

    Returns
    -------
    numpy.ndarray
        ``[sites]`` float64 in [0, 1] or NaN.
    """
    frame = pd.DataFrame({"s": scores, "y": labels == 1, "g": groups})
    rank_all = frame.groupby("g")["s"].rank(method="average").to_numpy()
    rank_class = frame.groupby(["g", "y"])["s"].rank(method="average").to_numpy()
    n_pos = frame.groupby("g")["y"].transform("sum").to_numpy(float)
    n_neg = frame.groupby("g")["y"].transform("size").to_numpy(float) - n_pos
    below_other = rank_all - rank_class  # opposite-class sites below, ties one half
    positive = frame["y"].to_numpy()
    out = np.where(
        positive,
        _ratio(below_other, n_neg, np.nan),
        _ratio(n_pos - below_other, n_pos, np.nan),
    )
    return out


def nested_concordance(
    right: np.ndarray, pairs: np.ndarray, gene_index: np.ndarray, gene_weights: np.ndarray
) -> np.ndarray:
    """Concordance of strata nested in genes under gene weights: a drawn copy is a stratum.

    ``sum_s w[g(s)] right_s / sum_s w[g(s)] pairs_s``: pairs form only within one copy of a
    gene, so each stratum counts once per draw of its gene.

    Parameters
    ----------
    right, pairs : numpy.ndarray
        ``[strata]`` from :func:`group_terms`.
    gene_index : numpy.ndarray
        ``[strata]`` column of ``gene_weights`` of each stratum's gene.
    gene_weights : numpy.ndarray
        ``[genes]`` or ``[replicates, genes]``.

    Returns
    -------
    numpy.ndarray
        One value per row of ``gene_weights``.
    """
    genes = np.asarray(gene_weights).shape[-1]
    right_g = np.bincount(gene_index, weights=right, minlength=genes)
    pairs_g = np.bincount(gene_index, weights=pairs, minlength=genes)
    weights = np.asarray(gene_weights, dtype=np.float64)
    return _ratio(weights @ right_g, weights @ pairs_g, np.nan)


def weighted_average_precision(
    scores: np.ndarray, labels: np.ndarray, weights: np.ndarray
) -> np.ndarray:
    """Average precision as scikit-learn defines it, with a weight per site.

    ``sum_k (R_k - R_{k-1}) P_k`` over the distinct scores in decreasing order (tied scores
    enter together), ``R_0 = 0``.

    Parameters
    ----------
    scores, labels, weights : numpy.ndarray
        As in :func:`weighted_auroc`.

    Returns
    -------
    numpy.ndarray
        One value per row of ``weights``; NaN without positives.
    """
    order = np.argsort(-scores, kind="stable")
    ordered, positive = scores[order], labels[order] == 1
    weights = np.asarray(weights)[..., order].astype(np.float64)
    last = np.r_[ordered[1:] != ordered[:-1], True]  # last site of a run of equal scores
    tp = np.cumsum(weights * positive, axis=-1)[..., last]
    fp = np.cumsum(weights * ~positive, axis=-1)[..., last]
    total = tp[..., -1:]
    precision = _ratio(tp, tp + fp, 0.0)
    recall = _ratio(tp, np.broadcast_to(total, tp.shape), np.nan)
    previous = np.concatenate([np.zeros_like(recall[..., :1]), recall[..., :-1]], axis=-1)
    return ((recall - previous) * precision).sum(-1)


def confusion_counts(
    labels: np.ndarray, predicted: np.ndarray, weights: np.ndarray
) -> dict[str, np.ndarray]:
    """Weighted true/false positives and negatives.

    Parameters
    ----------
    labels, predicted : numpy.ndarray
        ``[sites]`` 0/1.
    weights : numpy.ndarray
        ``[sites]`` or ``[replicates, sites]``.

    Returns
    -------
    dict
        ``tp``, ``fp``, ``tn``, ``fn``: one value per row of ``weights``.
    """
    y, p = labels == 1, predicted == 1
    weights = np.asarray(weights, dtype=np.float64)
    return {
        name: weights @ mask.astype(np.float64)
        for name, mask in (("tp", y & p), ("fp", ~y & p), ("tn", ~y & ~p), ("fn", y & ~p))
    }


def class_rates(
    tp: np.ndarray, fp: np.ndarray, tn: np.ndarray, fn: np.ndarray
) -> dict[str, np.ndarray]:
    """Threshold metrics from confusion counts; NaN where a metric is undefined.

    Unlike scikit-learn's ``zero_division=0``, an undefined precision (nothing predicted in that
    class) or MCC (a row or column of the confusion table is empty) is NaN, not 0, so that a
    model predicting a single class does not put false zeros into means. F1 is
    ``2 TP / (2 TP + FP + FN)``, defined whenever the class has a site or a prediction.

    Parameters
    ----------
    tp, fp, tn, fn : numpy.ndarray
        Counts (weighted or not), same shape.

    Returns
    -------
    dict
        ``tpr`` (sensitivity, recall of positives), ``tnr`` (specificity, recall of negatives),
        ``fpr``, ``fnr``, ``ppv`` (precision of positives), ``npv`` (precision of negatives),
        ``f1_pos``, ``f1_neg``, ``macro_f1``, ``balanced_accuracy``, ``accuracy``, ``mcc``,
        ``predicted_positive`` (share of sites predicted positive).
    """
    tp, fp, tn, fn = (np.asarray(x, dtype=np.float64) for x in (tp, fp, tn, fn))
    total = tp + fp + tn + fn
    tpr, tnr = _ratio(tp, tp + fn, np.nan), _ratio(tn, tn + fp, np.nan)
    f1_pos = _ratio(2 * tp, 2 * tp + fp + fn, np.nan)
    f1_neg = _ratio(2 * tn, 2 * tn + fn + fp, np.nan)
    denominator = np.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return {
        "tpr": tpr,
        "tnr": tnr,
        "fpr": 1 - tnr,
        "fnr": 1 - tpr,
        "ppv": _ratio(tp, tp + fp, np.nan),
        "npv": _ratio(tn, tn + fn, np.nan),
        "f1_pos": f1_pos,
        "f1_neg": f1_neg,
        "macro_f1": (f1_pos + f1_neg) / 2,
        "balanced_accuracy": (tpr + tnr) / 2,
        "accuracy": _ratio(tp + tn, total, np.nan),
        "mcc": _ratio(tp * tn - fp * fn, denominator, np.nan),
        "predicted_positive": _ratio(tp + fp, total, np.nan),
    }


def weighted_mean(values: np.ndarray, weights: np.ndarray) -> np.ndarray:
    """Weighted mean of ``values`` (``[sites]``), one per row of ``weights``; NaN if empty."""
    weights = np.asarray(weights, dtype=np.float64)
    return _ratio(weights @ np.asarray(values, dtype=np.float64), weights.sum(-1), np.nan)


def weighted_sd(values: np.ndarray, weights: np.ndarray) -> np.ndarray:
    """Weighted standard deviation (population, ddof 0), one per row of ``weights``."""
    values = np.asarray(values, dtype=np.float64)
    mean = weighted_mean(values, weights)
    second = weighted_mean(values**2, weights)
    return np.sqrt(np.maximum(second - mean**2, 0.0))


def weighted_quantiles(
    values: np.ndarray, weights: np.ndarray, quantiles: tuple[float, ...]
) -> np.ndarray:
    """Weighted quantiles: the smallest value whose cumulative weight share reaches ``q``.

    This inverts the weighted empirical distribution function (numpy's ``inverted_cdf``
    method with unit weights; with integer weights, the same as repeating each value).

    Parameters
    ----------
    values : numpy.ndarray
        ``[n]``.
    weights : numpy.ndarray
        ``[n]`` or ``[rows, n]``, non-negative.
    quantiles : tuple of float
        In ``[0, 1]``.

    Returns
    -------
    numpy.ndarray
        ``[rows, len(quantiles)]``; NaN for rows of zero total weight or no values.
    """
    values = np.asarray(values, dtype=np.float64)
    w = np.atleast_2d(np.asarray(weights, dtype=np.float64))
    out = np.full((w.shape[0], len(quantiles)), np.nan)
    if not len(values):
        return out
    order = np.argsort(values, kind="stable")
    ordered = values[order]
    cumulative = np.cumsum(w[:, order], axis=1)
    total = cumulative[:, -1]
    for j, q in enumerate(quantiles):
        target = q * total
        # first position whose cumulative weight reaches the target (a relative tolerance lets
        # q * total equal to a cumulative sum count as reached; the floor skips leading values
        # of weight 0 at q = 0)
        reach = np.maximum(target * (1 - 1e-12), np.finfo(np.float64).tiny)
        index = (cumulative < reach[:, None]).sum(axis=1)
        index = np.minimum(index, len(ordered) - 1)
        out[:, j] = np.where(total > 0, ordered[index], np.nan)
    return out


def kish_effective(weights: np.ndarray) -> float:
    """Kish's effective number of units, ``(sum w)^2 / sum w^2`` (NaN if all weights are 0)."""
    w = np.asarray(weights, dtype=np.float64)
    second = float((w**2).sum())
    return float(w.sum() ** 2 / second) if second > 0 else np.nan


def percentile_interval(replicates: np.ndarray, confidence: float) -> tuple[np.ndarray, np.ndarray]:
    """Percentile bootstrap interval over the last axis (NaN replicates ignored).

    Parameters
    ----------
    replicates : numpy.ndarray
        ``[..., replicates]``.
    confidence : float
        Coverage, e.g. 0.95.

    Returns
    -------
    low, high : numpy.ndarray
        ``[...]`` each.
    """
    tails = (50 * (1 - confidence), 50 * (1 + confidence))
    with warnings.catch_warnings():  # an all-NaN row (undefined metric) gives NaN, quietly
        warnings.simplefilter("ignore", RuntimeWarning)
        low, high = np.nanpercentile(replicates, tails, axis=-1)
    return low, high


def wald_p(estimate: np.ndarray, se: np.ndarray, null: float = 0.0) -> np.ndarray:
    """Two-sided p of ``estimate = null`` from the normal approximation with standard error ``se``.

    NaN where ``se`` is 0 or not finite.
    """
    estimate, se = np.asarray(estimate, float), np.asarray(se, float)
    z = _ratio(estimate - null, np.where(np.isfinite(se), se, 0.0), np.nan)
    return 2 * stats.norm.sf(np.abs(z))


def bh_qvalues(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg q-values of ``p`` (NaN p stay NaN and do not count)."""
    p = np.asarray(p, dtype=float)
    q = np.full_like(p, np.nan)
    known = np.flatnonzero(np.isfinite(p))
    if not len(known):
        return q
    order = known[np.argsort(p[known], kind="stable")]
    m = len(order)
    ranked = p[order] * m / np.arange(1, m + 1)
    q[order] = np.minimum.accumulate(ranked[::-1])[::-1].clip(max=1.0)
    return q


def random_effects(estimates: np.ndarray, se: np.ndarray, confidence: float) -> dict[str, float]:
    """DerSimonian-Laird random-effects summary of independent estimates.

    Parameters
    ----------
    estimates, se : numpy.ndarray
        ``[studies]``; studies with a non-finite or zero standard error are left out.
    confidence : float
        Coverage of the interval of the mean and of the prediction interval.

    Returns
    -------
    dict
        ``k``, ``mean``, ``mean_low``, ``mean_high``, ``tau`` (between-study SD), ``i2``
        (share of variation beyond sampling error), ``q`` (Cochran's Q), ``prediction_low``,
        ``prediction_high`` (Higgins et al. 2009: t with k - 2 degrees of freedom).
    """
    estimates, se = np.asarray(estimates, float), np.asarray(se, float)
    keep = np.isfinite(estimates) & np.isfinite(se) & (se > 0)
    theta, v = estimates[keep], se[keep] ** 2
    k = len(theta)
    if k < 3:
        return dict.fromkeys(
            ["k", "mean", "mean_low", "mean_high", "tau", "i2", "q", "prediction_low",
             "prediction_high"], np.nan
        ) | {"k": k}  # fmt: skip
    w = 1 / v
    fixed = (w * theta).sum() / w.sum()
    q = float((w * (theta - fixed) ** 2).sum())
    c = w.sum() - (w**2).sum() / w.sum()
    tau2 = max(0.0, (q - (k - 1)) / c)
    w_star = 1 / (v + tau2)
    mean = float((w_star * theta).sum() / w_star.sum())
    se_mean = float(np.sqrt(1 / w_star.sum()))
    z = stats.norm.ppf(0.5 + confidence / 2)
    t = stats.t.ppf(0.5 + confidence / 2, k - 2)
    half = t * np.sqrt(tau2 + se_mean**2)
    return {
        "k": k,
        "mean": mean,
        "mean_low": mean - z * se_mean,
        "mean_high": mean + z * se_mean,
        "tau": float(np.sqrt(tau2)),
        "i2": max(0.0, (q - (k - 1)) / q) if q > 0 else 0.0,
        "q": q,
        "prediction_low": mean - half,
        "prediction_high": mean + half,
    }


def overlap_coefficient(a: np.ndarray, b: np.ndarray, bins: int = 100) -> float:
    """Overlap of two empirical densities: sum over common bins of the bin-wise minimum (0-1).

    The bins are quantiles of the pooled values (merged where ties make them equal), so the
    value does not change under a monotone transform of the scores and is comparable between
    runs whose scores live on different scales.
    """
    a, b = np.asarray(a, float), np.asarray(b, float)
    a, b = a[np.isfinite(a)], b[np.isfinite(b)]
    if not len(a) or not len(b):
        return np.nan
    pooled = np.r_[a, b]
    edges = np.unique(np.quantile(pooled, np.linspace(0, 1, bins + 1)))
    if len(edges) < 2:
        return 1.0  # every value equal
    pa = np.histogram(a, bins=edges)[0] / len(a)
    pb = np.histogram(b, bins=edges)[0] / len(b)
    return float(np.minimum(pa, pb).sum())


def _log_likelihood(
    a: np.ndarray, b: np.ndarray, x: np.ndarray, pos: np.ndarray, total: np.ndarray
) -> np.ndarray:
    """``[rows]`` Bernoulli log-likelihood under ``sigmoid(a + b x)`` of ``pos`` positive weight
    out of ``total`` weight at each distinct ``x``."""
    eta = a[:, None] + b[:, None] * x[None, :]
    return (pos * eta - total * np.logaddexp(0.0, eta)).sum(1)


def weighted_logistic(
    x: np.ndarray,
    y: np.ndarray,
    weights: np.ndarray,
    fixed_slope: float | None = None,
    start: tuple[np.ndarray | float, np.ndarray | float] | None = None,
    iterations: int = 100,
    tolerance: float = 1e-10,
) -> tuple[np.ndarray, np.ndarray]:
    """Weighted logistic regression of ``y`` on ``x``, one fit per row of weights.

    Used for logistic recalibration of the labels on a run's margins: with ``fixed_slope=1``
    the intercept is the calibration offset (calibration-in-the-large on the logit scale, 0 if
    the mean predicted probability matches the observed share of positives under the margins'
    own spread); without it, the slope is the calibration slope (1: well spread, < 1: scores
    too extreme, > 1: too timid).

    Sites with the same ``x`` are pooled first (positive and total weight per distinct value:
    the same likelihood on fewer points, many with bf16 scores). With the slope fixed, the
    score equation ``sum w (y - sigmoid(a + b x)) = 0`` falls strictly in ``a``: it is solved
    by Newton steps kept strictly inside a bracket that every step narrows, with bisection
    whenever a step would leave it or land on its edge, so it converges from any start (plain
    Newton from 0 overshoots when the margins lie far from 0); a step already below the
    tolerance ends the row. With both free, a finite fit exists only if the classes overlap
    both ways (some positive below some negative and some above; otherwise the data are
    separated, or ``x`` is constant, and the likelihood has no maximum): other rows are NaN.
    Newton steps are halved until the log-likelihood does not fall. A row stops when its step
    is below ``tolerance``.

    Parameters
    ----------
    x, y : numpy.ndarray
        ``[n]`` covariate and 0/1 outcome.
    weights : numpy.ndarray
        ``[n]`` or ``[rows, n]``.
    fixed_slope : float, optional
        Hold the slope at this value and fit only the intercept.
    start : tuple, optional
        Starting intercept and slope (scalars or ``[rows]``), e.g. the unit-weight fit when
        fitting bootstrap rows; default 0 and 0 (or the fixed slope).
    iterations, tolerance : int, float
        Steps at most, and the largest step (relative to the estimate, if above 1) counted as
        converged.

    Returns
    -------
    intercept, slope : numpy.ndarray
        ``[rows]``; NaN for rows without a finite fit: no weight on one of the classes
        (or, with a free slope, separation or a constant ``x``), or no convergence.
    """
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    w = np.atleast_2d(np.asarray(weights, dtype=np.float64))
    rows = w.shape[0]
    if not len(x):
        return np.full(rows, np.nan), np.full(rows, np.nan)
    order = np.argsort(x, kind="stable")
    ordered = x[order]
    starts = np.flatnonzero(np.r_[True, ordered[1:] != ordered[:-1]])
    xs = ordered[starts]
    wo = w[:, order]
    total = np.add.reduceat(wo, starts, axis=1)
    pos = np.add.reduceat(wo * y[order], starts, axis=1)
    neg = np.add.reduceat(wo * (1.0 - y[order]), starts, axis=1)
    defined = (pos.sum(1) > 0) & (neg.sum(1) > 0)
    if fixed_slope is None:
        # a finite maximum needs overlap both ways: max x of positives above min x of
        # negatives, and min x of positives below max x of negatives
        last = len(xs) - 1
        has_pos, has_neg = pos > 0, neg > 0
        min_pos, max_pos = xs[has_pos.argmax(1)], xs[last - has_pos[:, ::-1].argmax(1)]
        min_neg, max_neg = xs[has_neg.argmax(1)], xs[last - has_neg[:, ::-1].argmax(1)]
        defined &= (max_pos > min_neg) & (min_pos < max_neg)
    a0, b0 = (0.0, 0.0) if start is None else start
    a = np.broadcast_to(np.asarray(a0, dtype=np.float64), (rows,)).copy()
    if fixed_slope is not None:
        b = np.full(rows, float(fixed_slope))
    else:
        b = np.broadcast_to(np.asarray(b0, dtype=np.float64), (rows,)).copy()
    a = np.where(np.isfinite(a), a, 0.0)
    b = np.where(np.isfinite(b), b, 0.0)
    converged = np.zeros(rows, bool)
    active = defined.copy()  # rows still iterating; a converged row is frozen
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        if fixed_slope is not None:
            # g(a) > 0 below the root and < 0 above it; this bracket holds it for any weights
            shift = float(fixed_slope) * xs
            low = np.full(rows, -shift.max() - 50.0)
            high = np.full(rows, -shift.min() + 50.0)
            a = np.clip(a, low, high)
            for _ in range(iterations):
                k = np.flatnonzero(active)
                if not len(k):
                    break
                ak, tk = a[k], total[k]
                p = 1.0 / (1.0 + np.exp(-(ak[:, None] + shift[None, :])))
                g = (pos[k] - tk * p).sum(1)
                h = (tk * p * (1.0 - p)).sum(1)
                lo = np.where(g > 0, ak, low[k])
                hi = np.where(g < 0, ak, high[k])
                newton = ak + g / h
                # a step within the tolerance is taken (it ends the row) even onto the edge;
                # a larger one only strictly inside the bracket, else bisect (a step landing
                # on the far edge would bounce between the edges)
                small = np.isfinite(newton) & (
                    np.abs(newton - ak) <= tolerance * np.maximum(1.0, np.abs(newton))
                )
                inside = np.isfinite(newton) & (newton > lo) & (newton < hi)
                proposal = np.where(g == 0, ak, np.where(small | inside, newton, 0.5 * (lo + hi)))
                done = np.abs(proposal - ak) <= tolerance * np.maximum(1.0, np.abs(proposal))
                a[k], low[k], high[k] = proposal, lo, hi
                converged[k] = done
                active[k] = ~done
        else:
            likelihood = _log_likelihood(a, b, xs, pos, total)
            for _ in range(iterations):
                k = np.flatnonzero(active)
                if not len(k):
                    break
                ak, bk, pk, tk = a[k], b[k], pos[k], total[k]
                p = 1.0 / (1.0 + np.exp(-(ak[:, None] + bk[:, None] * xs[None, :])))
                r = pk - tk * p
                v = tk * p * (1.0 - p)
                g_a, g_b = r.sum(1), r @ xs
                h_aa, h_ab, h_bb = v.sum(1), v @ xs, v @ (xs * xs)
                det = h_aa * h_bb - h_ab**2
                da = (h_bb * g_a - h_ab * g_b) / det
                db = (h_aa * g_b - h_ab * g_a) / det
                ok = np.isfinite(da) & np.isfinite(db)
                da, db = np.where(ok, da, 0.0), np.where(ok, db, 0.0)
                before = likelihood[k]
                t = np.ones(len(k))
                after = _log_likelihood(ak + da, bk + db, xs, pk, tk)
                for _ in range(40):
                    worse = ~(after >= before - 1e-12 * np.abs(before))
                    if not worse.any():
                        break
                    t = np.where(worse, 0.5 * t, t)
                    after = np.where(
                        worse, _log_likelihood(ak + t * da, bk + t * db, xs, pk, tk), after
                    )
                step = np.maximum(np.abs(t * da), np.abs(t * db))
                a[k], b[k] = ak + t * da, bk + t * db
                likelihood[k] = after
                done = ok & (step <= tolerance * np.maximum(1.0, np.abs(b[k])))
                converged[k] = done
                active[k] = ok & ~done  # a singular Hessian ends the row unconverged
    good = converged & defined & np.isfinite(a) & np.isfinite(b)
    return np.where(good, a, np.nan), np.where(good, b, np.nan)


def top_share(
    scores: np.ndarray, labels: np.ndarray, weights: np.ndarray, share: float
) -> tuple[np.ndarray, np.ndarray]:
    """Weight of positives and of negatives among the top ``share`` of the weight, by score.

    Label-free: the set is the highest-scored ``share`` of each row's total weight. A block of
    tied scores that straddles the cut enters with the fraction of its weight that fills the
    set (its expected share under random tie-breaking, as ties count 1/2 elsewhere), so the
    set holds exactly ``share`` of the weight however many scores are tied. Call with
    ``-scores`` for the bottom share.

    Parameters
    ----------
    scores, labels : numpy.ndarray
        ``[n]``; labels are 0/1.
    weights : numpy.ndarray
        ``[n]`` or ``[rows, n]``.
    share : float
        Fraction of the weight in the set, in [0, 1].

    Returns
    -------
    positives, negatives : numpy.ndarray
        ``[rows]`` weight of each class in the set.
    """
    scores = np.asarray(scores, dtype=np.float64)
    positive = np.asarray(labels) == 1
    w = np.atleast_2d(np.asarray(weights, dtype=np.float64))
    if not len(scores):
        return np.zeros(w.shape[0]), np.zeros(w.shape[0])
    fraction, order, starts = _top_fractions(scores, w, share)
    wp = np.add.reduceat(w[:, order] * positive[order], starts, axis=1)
    wn = np.add.reduceat(w[:, order] * ~positive[order], starts, axis=1)
    return (fraction * wp).sum(1), (fraction * wn).sum(1)


def top_membership(scores: np.ndarray, share: float) -> np.ndarray:
    """``[n]`` membership of each site in the top ``share`` of :func:`top_share` (unit weights):
    1 above the cut, 0 below, the straddling tie block's fraction for its sites."""
    scores = np.asarray(scores, dtype=np.float64)
    if not len(scores):
        return np.zeros(0)
    fraction, order, starts = _top_fractions(scores, np.ones((1, len(scores))), share)
    sizes = np.diff(np.r_[starts, len(scores)])
    out = np.empty(len(scores))
    out[order] = np.repeat(fraction[0], sizes)
    return out


def _top_fractions(
    scores: np.ndarray, w: np.ndarray, share: float
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Per row and tie block (scores decreasing): the fraction of the block in the top set."""
    order = np.argsort(-scores, kind="stable")
    ordered = scores[order]
    starts = np.flatnonzero(np.r_[True, ordered[1:] != ordered[:-1]])
    block = np.add.reduceat(w[:, order], starts, axis=1)
    before = np.cumsum(block, axis=1) - block
    target = float(share) * block.sum(1, keepdims=True)
    with np.errstate(invalid="ignore", divide="ignore"):
        fraction = np.clip((target - before) / block, 0.0, 1.0)
    return np.where(block > 0, fraction, 0.0), order, starts


def tied_share(scores: np.ndarray, labels: np.ndarray, groups: np.ndarray | None = None) -> float:
    """Share of positive-negative pairs (within ``groups`` if given) with equal scores."""
    scores = np.asarray(scores)
    positive = np.asarray(labels) == 1
    groups = np.zeros(len(scores), np.int64) if groups is None else np.asarray(groups)
    keys = pd.MultiIndex.from_arrays([groups, scores])
    code = pd.factorize(keys)[0]
    n = int(code.max()) + 1 if len(code) else 0
    pos = np.bincount(code, weights=positive, minlength=n)
    neg = np.bincount(code, weights=~positive, minlength=n)
    group_code = pd.factorize(groups)[0]
    g = int(group_code.max()) + 1 if len(group_code) else 0
    all_pairs = (
        np.bincount(group_code, weights=positive, minlength=g)
        * np.bincount(group_code, weights=~positive, minlength=g)
    ).sum()
    return float((pos * neg).sum() / all_pairs) if all_pairs > 0 else np.nan
