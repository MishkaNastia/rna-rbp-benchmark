"""Point metrics from the team’s matched eCLIP analysis at 5de6ea7."""

import numpy as np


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
