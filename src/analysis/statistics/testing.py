"""Tests, intervals and effect sizes shared by the stages of ``results/statistics/``.

Every function takes plain arrays and returns a flat mapping, so a stage can drop one into a
table row. The intervals and the Holm correction come from :mod:`src.probing.report`, which
already computes them for figure 2; nothing is reimplemented here.

The paired comparisons all work on **differences between matched units** (one difference per
RBP, per fold or per experiment). Three tests are reported for each, because they make
different assumptions and the paper should not rest on whichever is smallest:

``permutation``
    Sign-flip permutation of the differences, the primary test. Under the null that a unit's
    difference is as likely to be ``+d`` as ``-d``, flipping signs leaves the distribution
    unchanged, so the observed mean can be compared with the means of the flipped samples.
    It assumes only that symmetry, uses the magnitudes, and is exact for small samples.
``wilcoxon``
    Signed-rank test: the rank-based companion, which a single extreme unit cannot carry.
``t``
    Paired t-test, reported because its interval is the one quoted in the text. It adds
    normality of the mean, which 63 units make reasonable and 8 do not.

``sign`` is reported beside them for the separate, weaker claim that a difference has a
consistent direction, which needs no distributional assumption at all.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
import pandas as pd
from scipy import stats

from src.probing.report import holm, interval, t_interval

__all__ = [
    "bootstrap_mean",
    "concentration",
    "describe",
    "effect_sizes",
    "holm_within",
    "kendall_w",
    "paired_tests",
    "tost",
    "two_level_bootstrap",
    "unit_trend",
    "variance_share",
]


def describe(values: Sequence[float], level: float = 0.95) -> dict[str, float]:
    """Descriptive statistics of one group of matched units.

    Parameters
    ----------
    values : sequence of float
        One value per unit (e.g. an RBP's test AUROC).
    level : float, default 0.95
        Level of the t-interval of the mean.

    Returns
    -------
    dict
        ``n``, ``mean``, ``median``, ``sd`` (sample, ddof 1), ``iqr``, ``q1``, ``q3``, ``min``,
        ``max``, ``sem``, and ``t_low`` / ``t_high``, the t-interval of the mean.
    """
    x = np.asarray(values, dtype=np.float64)
    x = x[np.isfinite(x)]
    q1, q3 = np.quantile(x, [0.25, 0.75]) if len(x) else (np.nan, np.nan)
    return {
        "n": len(x),
        "mean": float(np.mean(x)) if len(x) else float("nan"),
        "median": float(np.median(x)) if len(x) else float("nan"),
        "sd": float(np.std(x, ddof=1)) if len(x) > 1 else float("nan"),
        "iqr": float(q3 - q1),
        "q1": float(q1),
        "q3": float(q3),
        "min": float(np.min(x)) if len(x) else float("nan"),
        "max": float(np.max(x)) if len(x) else float("nan"),
        "sem": float(stats.sem(x)) if len(x) > 1 else float("nan"),
        **t_interval(x, level),
    }


def paired_tests(
    differences: Sequence[float],
    permutations: int = 100_000,
    exact_max: int = 20,
    seed: int | Sequence[int] = 0,
) -> dict[str, float]:
    """The three paired tests and the sign test, on one set of matched differences.

    Parameters
    ----------
    differences : sequence of float
        One difference per matched unit; the null is that their mean is zero.
    permutations : int, default 100000
        Monte-Carlo sign flips when the sample is larger than ``exact_max``.
    exact_max : int, default 20
        Up to this many units all ``2**n`` sign vectors are enumerated instead.
    seed : int or sequence of int, default 0
        Seed of the Monte-Carlo draws.

    Returns
    -------
    dict
        ``n``, ``n_zero``, ``permutation_p``, ``permutation_exact``, ``permutation_draws``,
        ``wilcoxon_p``, ``t_p``, ``t_statistic``, ``sign_p``, ``n_positive``, ``n_negative``.
        Every p-value is two-sided; they are NaN when fewer than two units, or every
        difference exactly zero, make a test undefined.
    """
    d = np.asarray(differences, dtype=np.float64)
    d = d[np.isfinite(d)]
    n = len(d)
    nonzero = d[d != 0]
    out: dict[str, float] = {
        "n": n,
        "n_zero": int(n - len(nonzero)),
        "n_positive": int((d > 0).sum()),
        "n_negative": int((d < 0).sum()),
        "permutation_p": float("nan"),
        "permutation_exact": False,
        "permutation_draws": 0,
        "wilcoxon_p": float("nan"),
        "t_p": float("nan"),
        "t_statistic": float("nan"),
        "sign_p": float("nan"),
    }
    if n < 2 or len(nonzero) == 0:
        return out

    observed = abs(float(np.mean(d)))
    if n <= exact_max:
        bit = np.arange(n)
        total = 1 << n
        hits = 0
        for start in range(0, total, 1 << 14):
            block = np.arange(start, min(start + (1 << 14), total), dtype=np.int64)
            signs = 1.0 - 2.0 * ((block[:, None] >> bit) & 1)
            means = signs @ d / n
            hits += int(np.sum(np.abs(means) >= observed - _TOL * max(observed, 1)))
        out["permutation_p"] = float(hits / total)
        out["permutation_exact"] = True
        out["permutation_draws"] = int(total)
    else:
        rng = np.random.default_rng(seed)
        hits = 0
        drawn = 0
        for size in _chunks(permutations):
            flips = rng.integers(0, 2, size=(size, n)).astype(np.float64) * 2.0 - 1.0
            means = flips @ d / n
            hits += int(np.sum(np.abs(means) >= observed - _TOL * max(observed, 1)))
            drawn += size
        out["permutation_p"] = float((1 + hits) / (1 + drawn))
        out["permutation_draws"] = drawn

    if len(nonzero) > 0:
        out["wilcoxon_p"] = float(stats.wilcoxon(d).pvalue)
    result = stats.ttest_1samp(d, 0.0)
    out["t_p"] = float(result.pvalue)
    out["t_statistic"] = float(result.statistic)
    out["sign_p"] = float(stats.binomtest(int((d > 0).sum()), len(nonzero), 0.5).pvalue)
    return out


#: Relative tolerance when counting resampled means at least as extreme as the observed one,
#: so that floating-point noise in the resampled mean cannot drop the observed sample itself.
_TOL = 1e-12


def _chunks(total: int, size: int = 20_000) -> list[int]:
    """``total`` split into pieces of at most ``size``, to bound the memory of a draw."""
    full, rest = divmod(max(int(total), 0), size)
    return [size] * full + ([rest] if rest else [])


def effect_sizes(
    differences: Sequence[float],
    resamples: int = 10_000,
    seed: int | Sequence[int] = 0,
    level: float = 0.95,
) -> dict[str, float]:
    """Size of a paired difference, on the metric's own scale and standardised.

    Parameters
    ----------
    differences : sequence of float
    resamples, seed : int
        Bootstrap over the units, for the interval of the mean.
    level : float, default 0.95

    Returns
    -------
    dict
        ``mean``, ``median``, ``sd``, the t-interval (``t_low``, ``t_high``), the bootstrap
        interval over units (``boot_low``, ``boot_high``), ``cohen_dz`` (mean / sd of the
        differences, the paired standardised effect) and ``rank_biserial`` (the signed-rank
        statistic scaled to [-1, 1], the effect size belonging to the Wilcoxon test).
    """
    d = np.asarray(differences, dtype=np.float64)
    d = d[np.isfinite(d)]
    sd = float(np.std(d, ddof=1)) if len(d) > 1 else float("nan")
    nonzero = d[d != 0]
    if len(nonzero):
        ranks = stats.rankdata(np.abs(nonzero))
        plus, minus = ranks[nonzero > 0].sum(), ranks[nonzero < 0].sum()
        rank_biserial = float((plus - minus) / (plus + minus))
    else:
        rank_biserial = float("nan")
    return {
        "mean": float(np.mean(d)) if len(d) else float("nan"),
        "median": float(np.median(d)) if len(d) else float("nan"),
        "sd": sd,
        **t_interval(d, level),
        **bootstrap_mean(d, resamples, seed, level),
        "cohen_dz": float(np.mean(d) / sd) if sd and np.isfinite(sd) else float("nan"),
        "rank_biserial": rank_biserial,
    }


def bootstrap_mean(
    values: Sequence[float],
    resamples: int = 10_000,
    seed: int | Sequence[int] = 0,
    level: float = 0.95,
) -> dict[str, float]:
    """Percentile interval of a mean, resampling the units with replacement.

    Returns
    -------
    dict
        ``boot_low`` and ``boot_high``.
    """
    x = np.asarray(values, dtype=np.float64)
    x = x[np.isfinite(x)]
    if len(x) < 2:
        return {"boot_low": float("nan"), "boot_high": float("nan")}
    rng = np.random.default_rng(seed)
    means = np.empty(0)
    pieces = []
    for size in _chunks(resamples):
        pieces.append(x[rng.integers(0, len(x), size=(size, len(x)))].mean(axis=1))
    means = np.concatenate(pieces) if pieces else means
    return interval(means, "boot", level)


def two_level_bootstrap(
    draws: Sequence[np.ndarray],
    resamples: int = 10_000,
    seed: int | Sequence[int] = 0,
    level: float = 0.95,
) -> dict[str, float]:
    """Interval of a mean over units whose own value is itself uncertain.

    Each unit (an RBP) comes with the values its within-unit resampling produced — for the
    probes, the AUROC difference under each draw of whole test genes. A resample draws units
    with replacement and, for each unit drawn, one of its within-unit draws, so the interval
    carries both the variation between units and the clustered variation inside them. Sites of
    the same gene are never treated as independent: they move together in every draw.

    Parameters
    ----------
    draws : sequence of numpy.ndarray
        One array of within-unit draws per unit; they need not be the same length.
    resamples, seed : int
    level : float, default 0.95

    Returns
    -------
    dict
        ``two_level_low``, ``two_level_high``, ``two_level_sd`` (sd of the resampled means)
        and ``units``.
    """
    arrays = [np.asarray(a, dtype=np.float64) for a in draws]
    arrays = [a[np.isfinite(a)] for a in arrays]
    arrays = [a for a in arrays if len(a)]
    n = len(arrays)
    if n < 2:
        return {
            "two_level_low": float("nan"),
            "two_level_high": float("nan"),
            "two_level_sd": float("nan"),
            "units": n,
        }
    # A rectangular matrix of the draws makes one resample two integer draws instead of a loop
    # over units; units with fewer draws are sampled from their own column range.
    width = max(len(a) for a in arrays)
    matrix = np.empty((n, width), dtype=np.float64)
    lengths = np.empty(n, dtype=np.int64)
    for i, a in enumerate(arrays):
        matrix[i, : len(a)] = a
        matrix[i, len(a) :] = a[0] if len(a) < width else 0.0
        lengths[i] = len(a)
    rng = np.random.default_rng(seed)
    pieces = []
    for size in _chunks(resamples):
        units = rng.integers(0, n, size=(size, n))
        within = (rng.random((size, n)) * lengths[units]).astype(np.int64)
        pieces.append(matrix[units, within].mean(axis=1))
    means = np.concatenate(pieces)
    return {
        **interval(means, "two_level", level),
        "two_level_sd": float(np.std(means, ddof=1)),
        "units": n,
    }


def tost(
    differences: Sequence[float], margin: float, level: float = 0.95
) -> dict[str, float | bool]:
    """Two one-sided tests: is a difference small enough to call it no effect?

    A p-value above 0.05 is not evidence of absence. TOST turns the question round and tests
    both one-sided hypotheses "the mean is at least ``+margin``" and "at most ``-margin``";
    rejecting both means the mean lies inside the margin.

    Parameters
    ----------
    differences : sequence of float
    margin : float
        The smallest difference that would matter, on the metric's scale.
    level : float, default 0.95
        Level of the ordinary interval; TOST decides at the same alpha, which corresponds to
        the ``2 * level - 1`` interval lying inside the margin.

    Returns
    -------
    dict
        ``tost_margin``, ``tost_p`` (the larger of the two one-sided p-values), ``tost_low``
        and ``tost_high`` (the interval TOST decides on) and ``equivalent``.
    """
    d = np.asarray(differences, dtype=np.float64)
    d = d[np.isfinite(d)]
    if len(d) < 2 or not np.any(d != 0):
        return {
            "tost_margin": float(margin),
            "tost_p": float("nan"),
            "tost_low": float("nan"),
            "tost_high": float("nan"),
            "equivalent": False,
        }
    lower = stats.ttest_1samp(d, -abs(margin), alternative="greater").pvalue
    upper = stats.ttest_1samp(d, abs(margin), alternative="less").pvalue
    bounds = t_interval(d, 2 * level - 1)
    return {
        "tost_margin": float(abs(margin)),
        "tost_p": float(max(lower, upper)),
        "tost_low": bounds["t_low"],
        "tost_high": bounds["t_high"],
        "equivalent": bool(bounds["t_low"] > -abs(margin) and bounds["t_high"] < abs(margin)),
    }


def concentration(differences: Sequence[float], share: float = 0.5) -> dict[str, float]:
    """Is a mean improvement spread over the units, or carried by a few of them?

    Parameters
    ----------
    differences : sequence of float
        One difference per unit, signed so that positive means improvement.
    share : float, default 0.5
        The share of the total improvement to count units for.

    Returns
    -------
    dict
        ``units_improved`` and ``share_improved``; ``share_top1``, ``share_top5`` and
        ``share_top10``, the part of the summed improvement the 1, 5 and 10 most improved
        units contribute; ``units_for_share``, how many of the most improved units are needed
        to reach ``share`` of it (so n/2 of n units means a flat, broad effect and a handful
        means a driven one); ``trimmed_mean_10``, the mean after dropping a tenth of the units
        at each end; ``loo_mean_min`` and ``loo_mean_max``, the smallest and largest mean with
        one unit left out; and ``median_over_mean``. The shares are NaN unless the total is
        positive, because a share of a total near zero means nothing.
    """
    d = np.asarray(differences, dtype=np.float64)
    d = d[np.isfinite(d)]
    n = len(d)
    out: dict[str, float] = {
        "units_improved": int((d > 0).sum()),
        "share_improved": float((d > 0).mean()) if n else float("nan"),
        "share_top1": float("nan"),
        "share_top5": float("nan"),
        "share_top10": float("nan"),
        "units_for_share": float("nan"),
        "concentration_share": float(share),
        "trimmed_mean_10": float(stats.trim_mean(d, 0.1)) if n else float("nan"),
        "loo_mean_min": float("nan"),
        "loo_mean_max": float("nan"),
        "median_over_mean": float("nan"),
    }
    if n == 0:
        return out
    total = float(d.sum())
    ordered = np.sort(d)[::-1]
    if total > 0:
        cumulative = np.cumsum(ordered) / total
        for k in (1, 5, 10):
            if k <= n:
                out[f"share_top{k}"] = float(cumulative[k - 1])
        reached = np.flatnonzero(cumulative >= share)
        out["units_for_share"] = float(reached[0] + 1) if len(reached) else float("nan")
    if n > 1:
        loo = (total - d) / (n - 1)
        out["loo_mean_min"] = float(loo.min())
        out["loo_mean_max"] = float(loo.max())
    mean = float(d.mean())
    if mean != 0:
        out["median_over_mean"] = float(np.median(d) / mean)
    return out


def holm_within(frame: pd.DataFrame, by: str, p_column: str, out: str = "holm_p") -> pd.DataFrame:
    """Holm-adjust ``p_column`` inside each group of ``by`` and return the frame.

    Parameters
    ----------
    frame : pandas.DataFrame
        One row per test.
    by : str
        Column naming the family a test belongs to; the correction is applied family by
        family, never across families, so a declared family is the unit of multiplicity.
    p_column, out : str

    Returns
    -------
    pandas.DataFrame
        ``frame`` with ``out`` added.
    """
    frame = frame.copy()
    frame[out] = np.nan
    for rows in frame.groupby(by, sort=False).groups.values():
        frame.loc[rows, out] = holm(frame.loc[rows, p_column])
    return frame


def unit_trend(
    values: np.ndarray, levels: Sequence[float], log2_levels: bool = True
) -> dict[str, np.ndarray]:
    """Within-unit trend of a metric over an ordered setting, one fit per unit.

    A ladder (five window widths, say) is not five independent samples: the same RBPs are
    scored at every step. The trend is therefore fitted **inside each unit** and the unit's
    slope is the observation, so the test over units is paired like every other comparison
    here. The slope is per doubling when ``log2_levels``, which is how a length ladder is read.

    Parameters
    ----------
    values : numpy.ndarray
        ``[units, levels]``; column ``j`` is the metric at ``levels[j]``.
    levels : sequence of float
        The setting, in increasing order.
    log2_levels : bool, default True
        Regress on ``log2(level)`` rather than on the level itself.

    Returns
    -------
    dict
        ``slope`` and ``spearman``, one value per unit. The slope is the least-squares
        coefficient; ``spearman`` is the rank correlation over the levels of that unit, which
        answers whether the trend is monotone rather than how large it is.
    """
    y = np.asarray(values, dtype=np.float64)
    x = (
        np.log2(np.asarray(levels, dtype=np.float64))
        if log2_levels
        else np.asarray(levels, dtype=np.float64)
    )
    if y.ndim != 2 or y.shape[1] != len(x):
        raise ValueError(f"values {y.shape} does not match {len(x)} levels")
    centred = x - x.mean()
    slope = (y - y.mean(axis=1, keepdims=True)) @ centred / (centred**2).sum()
    rank_x = stats.rankdata(x)
    spearman = np.array(
        [float(stats.spearmanr(rank_x, row).statistic) if np.ptp(row) > 0 else np.nan for row in y]
    )
    return {"slope": slope, "spearman": spearman}


def kendall_w(
    values: np.ndarray, permutations: int = 10_000, seed: int | Sequence[int] = 0
) -> dict[str, float]:
    """Do several raters rank the same items alike? Kendall's W, with a permutation p.

    Here the raters are a group's arms and the items are the RBPs: W = 1 when every arm orders
    the RBPs identically and 0 when their orders are unrelated. It answers a different question
    from "is arm A better than arm B" - two arms can differ in level and still agree perfectly
    about which RBPs are hard.

    Parameters
    ----------
    values : numpy.ndarray
        ``[raters, items]``; each row is one arm's value per RBP.
    permutations, seed : int
        The null shuffles each rater's ranks independently.

    Returns
    -------
    dict
        ``kendall_w``, ``raters``, ``items`` and ``kendall_p`` (the share of shuffled samples
        reaching the observed W or more). NaN with fewer than two raters or two items.
    """
    matrix = np.asarray(values, dtype=np.float64)
    if matrix.ndim != 2:
        raise ValueError(f"values must be [raters, items], got {matrix.shape}")
    raters, items = matrix.shape
    out = {
        "kendall_w": float("nan"),
        "kendall_p": float("nan"),
        "raters": raters,
        "items": items,
    }
    if raters < 2 or items < 2:
        return out
    ranks = np.vstack([stats.rankdata(row) for row in matrix])
    observed = _w(ranks)
    rng = np.random.default_rng(seed)
    hits = 0
    for _ in range(permutations):
        shuffled = np.vstack([rng.permutation(row) for row in ranks])
        hits += int(_w(shuffled) >= observed)
    out["kendall_w"] = float(observed)
    out["kendall_p"] = float((1 + hits) / (1 + permutations))
    return out


def _w(ranks: np.ndarray) -> float:
    """Kendall's W of a ``[raters, items]`` rank matrix."""
    raters, items = ranks.shape
    totals = ranks.sum(axis=0)
    spread = float(((totals - totals.mean()) ** 2).sum())
    return 12.0 * spread / (raters**2 * (items**3 - items))


def variance_share(point: Sequence[float], within_sd: Sequence[float]) -> dict[str, float]:
    """How much of the spread between units is real rather than sampling noise.

    The values differ between RBPs for two reasons: the RBPs really differ, and each RBP's
    value is estimated from a finite sample. Subtracting the mean within-RBP variance from the
    variance of the estimates leaves an estimate of the between-RBP variance, and its share of
    the observed variance says how much of the visible spread is signal.

    Parameters
    ----------
    point : sequence of float
        One value per unit.
    within_sd : sequence of float
        That unit's own standard error (here the SD of its gene bootstrap).

    Returns
    -------
    dict
        ``observed_sd``, ``within_sd_median``, ``between_sd`` (zero when the noise exceeds the
        observed spread) and ``between_share`` of the observed variance.
    """
    x = np.asarray(point, dtype=np.float64)
    s = np.asarray(within_sd, dtype=np.float64)
    observed = float(np.var(x, ddof=1)) if len(x) > 1 else float("nan")
    noise = float(np.mean(s**2)) if len(s) else float("nan")
    between = max(observed - noise, 0.0)
    return {
        "observed_sd": float(np.sqrt(observed)),
        "within_sd_median": float(np.median(s)) if len(s) else float("nan"),
        "between_sd": float(np.sqrt(between)),
        "between_share": float(between / observed) if observed else float("nan"),
    }
