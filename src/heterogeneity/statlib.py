"""Resampling helpers of the performance-heterogeneity analysis.

Units of analysis are RBPs (or RBP x cell line experiments clustered by RBP), never sites, so
that the dependence between the overlapping windows of one experiment is never treated as
independent information. All resampling here is over RBPs.

Every function takes its replicate counts and its generator from the caller: a stage seeds one
generator from ``cfg.heterogeneity.seed`` and passes it to every call, so the whole stage is
one reproducible stream.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
import pandas as pd
from scipy import stats


def spearman(x: np.ndarray, y: np.ndarray, min_units: int) -> tuple[float, int]:
    """Spearman correlation of the finite pairs of ``x`` and ``y``.

    Parameters
    ----------
    x, y : numpy.ndarray
        Paired values; non-finite entries are dropped pairwise.
    min_units : int
        Fewer finite pairs than this, or no variance in either variable, gives NaN.

    Returns
    -------
    tuple of (float, int)
        The correlation (NaN if it is not defined) and the number of finite pairs.
    """
    m = np.isfinite(x) & np.isfinite(y)
    if m.sum() < min_units or np.std(x[m]) == 0 or np.std(y[m]) == 0:
        return np.nan, int(m.sum())
    return float(stats.spearmanr(x[m], y[m]).statistic), int(m.sum())


def spearman_rbp(
    df: pd.DataFrame,
    feature: str,
    outcome: str,
    n_boot: int,
    n_perm: int,
    rng: np.random.Generator,
    min_units: int,
    ci_percentiles: Sequence[float],
) -> dict[str, object]:
    """Spearman association at RBP level, with a bootstrap interval and a permutation p-value.

    The outcome is permuted over RBPs, which respects the unit of independence, and each RBP is
    dropped in turn to show how much of the association rests on a single protein.

    Parameters
    ----------
    df : pandas.DataFrame
        One row per RBP, holding ``feature`` and ``outcome``.
    feature : str
        Explanatory variable.
    outcome : str
        Outcome, normally ``"auroc"``.
    n_boot, n_perm : int
        Bootstrap and permutation replicates.
    rng : numpy.random.Generator
        Generator of the stage.
    min_units : int
        Fewest RBPs the test needs; below it only ``n_rbps`` is filled in.
    ci_percentiles : sequence of float
        Lower and upper percentile of the bootstrap interval, e.g. ``(2.5, 97.5)``.

    Returns
    -------
    dict
        ``feature``, ``n_rbps``, ``rho``, ``ci_low``, ``ci_high``, ``p_perm`` and the smallest
        and largest leave-one-RBP-out correlation (``loo_min``, ``loo_max``).
    """
    x = df[feature].to_numpy(dtype=float)
    y = df[outcome].to_numpy(dtype=float)
    m = np.isfinite(x) & np.isfinite(y)
    x, y = x[m], y[m]
    n = len(x)
    out: dict[str, object] = {
        "feature": feature,
        "n_rbps": n,
        "rho": np.nan,
        "ci_low": np.nan,
        "ci_high": np.nan,
        "p_perm": np.nan,
        "loo_min": np.nan,
        "loo_max": np.nan,
    }
    if n < min_units or np.std(x) == 0 or np.std(y) == 0:
        return out
    out["rho"] = float(stats.spearmanr(x, y).statistic)

    idx = rng.integers(0, n, size=(n_boot, n))
    bx = stats.rankdata(x[idx], axis=1)
    by = stats.rankdata(y[idx], axis=1)
    bx = bx - bx.mean(axis=1, keepdims=True)
    by = by - by.mean(axis=1, keepdims=True)
    den = np.sqrt((bx**2).sum(1) * (by**2).sum(1))
    with np.errstate(invalid="ignore", divide="ignore"):
        boots = (bx * by).sum(1) / den
    boots = boots[np.isfinite(boots)]
    if boots.size:
        out["ci_low"], out["ci_high"] = (
            float(v) for v in np.percentile(boots, list(ci_percentiles))
        )

    rx, ry = stats.rankdata(x), stats.rankdata(y)
    rxc, ryc = rx - rx.mean(), ry - ry.mean()
    norm = np.sqrt((rxc**2).sum() * (ryc**2).sum())
    permuted = np.array([rng.permutation(ryc) for _ in range(n_perm)])
    perm = np.abs(permuted @ rxc) / norm
    obs = abs(float((rxc * ryc).sum() / norm))
    out["p_perm"] = float((1 + (perm >= obs - 1e-12).sum()) / (n_perm + 1))

    loo = np.array([stats.spearmanr(np.delete(x, i), np.delete(y, i)).statistic for i in range(n)])
    out["loo_min"], out["loo_max"] = float(loo.min()), float(loo.max())
    return out


def bh(p: Sequence[float] | np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg q-values; NaN p-values stay NaN and are excluded from the family.

    Parameters
    ----------
    p : sequence of float
        Raw p-values of one multiplicity family.

    Returns
    -------
    numpy.ndarray
        q-values in the order of ``p``.
    """
    p = np.asarray(p, dtype=float)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if ok.sum() == 0:
        return q
    pv = p[ok]
    order = np.argsort(pv)
    n = pv.size
    qs = pv[order] * n / (np.arange(n) + 1)
    qs = np.minimum.accumulate(qs[::-1])[::-1]
    ranked = np.empty(n)
    ranked[order] = np.clip(qs, 0, 1)
    q[ok] = ranked
    return q


def group_permutation(
    df: pd.DataFrame,
    group_col: str,
    outcome: str,
    n_perm: int,
    rng: np.random.Generator,
    min_group: int,
    min_total: int,
) -> dict[str, object] | None:
    """One-way permutation test over RBP groups (protein family, similarity cluster).

    The statistic is the weighted between-group sum of squares of the group means, which needs
    no distributional assumption.

    Parameters
    ----------
    df : pandas.DataFrame
        One row per RBP.
    group_col : str
        Grouping column.
    outcome : str
        Outcome, normally ``"auroc"``.
    n_perm : int
        Permutations of the outcome across RBPs.
    rng : numpy.random.Generator
        Generator of the stage.
    min_group : int
        Groups with fewer RBPs are pooled into ``"other_small"``.
    min_total : int
        Fewest RBPs in the test; below it, or with fewer than two groups, returns None.

    Returns
    -------
    dict or None
        ``statistic``, ``p_perm``, ``eta_squared``, ``k_groups``, ``n_rbps`` and a ``groups``
        frame of per-group sizes and means.
    """
    d = df[[group_col, outcome]].dropna()
    counts = d[group_col].value_counts()
    small = counts[counts < min_group].index
    d = d.assign(**{group_col: d[group_col].where(~d[group_col].isin(small), "other_small")})
    counts = d[group_col].value_counts()
    if counts.size < 2 or len(d) < min_total:
        return None
    y = d[outcome].to_numpy(float)
    codes = pd.Categorical(d[group_col]).codes
    k = codes.max() + 1
    nk = np.bincount(codes, minlength=k)
    gm = np.bincount(codes, weights=y, minlength=k) / nk
    obs = float((nk * (gm - y.mean()) ** 2).sum())
    null = np.empty(n_perm)
    for i in range(n_perm):
        ys = rng.permutation(y)
        g = np.bincount(codes, weights=ys, minlength=k) / nk
        null[i] = (nk * (g - ys.mean()) ** 2).sum()
    p = float((1 + (null >= obs - 1e-12).sum()) / (n_perm + 1))
    groups = pd.DataFrame(
        {"group": pd.Categorical(d[group_col]).categories, "n_rbps": nk, "mean_auroc": gm}
    )
    return {
        "statistic": obs,
        "p_perm": p,
        "eta_squared": obs / float(((y - y.mean()) ** 2).sum()),
        "k_groups": int(k),
        "n_rbps": len(d),
        "groups": groups.sort_values("mean_auroc"),
    }


def boot_mean_diff(
    a: np.ndarray,
    b: np.ndarray,
    n_boot: int,
    rng: np.random.Generator,
    min_units: int,
    ci_percentiles: Sequence[float],
    paired: bool = False,
) -> dict[str, float | int] | None:
    """Mean difference ``a - b`` with a bootstrap interval over units (RBPs).

    Paired: each unit contributes its own difference and the null is a sign flip of those
    differences. Unpaired: the two groups are resampled separately and the null pools them.

    Parameters
    ----------
    a, b : numpy.ndarray
        Values per unit; non-finite entries are dropped (pairwise when ``paired``).
    n_boot : int
        Bootstrap replicates, and permutation or sign-flip replicates of the null.
    rng : numpy.random.Generator
        Generator of the stage.
    min_units : int
        Fewest units; below it returns None.
    ci_percentiles : sequence of float
        Lower and upper percentile of the bootstrap interval.
    paired : bool, default False
        Whether the two arrays are aligned unit by unit.

    Returns
    -------
    dict or None
        ``diff``, ``ci_low``, ``ci_high``, ``p`` and the unit counts.
    """
    lo, hi = ci_percentiles
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    if paired:
        d = a - b
        d = d[np.isfinite(d)]
        if d.size < min_units:
            return None
        obs = float(d.mean())
        idx = rng.integers(0, d.size, size=(n_boot, d.size))
        boots = d[idx].mean(axis=1)
        flips = rng.choice([-1.0, 1.0], size=(n_boot, d.size))
        null = (d * flips).mean(axis=1)
        p = float((1 + (np.abs(null) >= abs(obs) - 1e-15).sum()) / (n_boot + 1))
        return {
            "diff": obs,
            "ci_low": float(np.percentile(boots, lo)),
            "ci_high": float(np.percentile(boots, hi)),
            "p": p,
            "n": int(d.size),
        }
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    if a.size < min_units or b.size < min_units:
        return None
    obs = float(a.mean() - b.mean())
    ia = rng.integers(0, a.size, size=(n_boot, a.size))
    ib = rng.integers(0, b.size, size=(n_boot, b.size))
    boots = a[ia].mean(axis=1) - b[ib].mean(axis=1)
    pool = np.concatenate([a, b])
    null = np.empty(n_boot)
    for i in range(n_boot):
        s = rng.permutation(pool)
        null[i] = s[: a.size].mean() - s[a.size :].mean()
    p = float((1 + (np.abs(null) >= abs(obs) - 1e-15).sum()) / (n_boot + 1))
    return {
        "diff": obs,
        "ci_low": float(np.percentile(boots, lo)),
        "ci_high": float(np.percentile(boots, hi)),
        "p": p,
        "n": int(a.size + b.size),
        "n_a": int(a.size),
        "n_b": int(b.size),
    }


def partial_spearman(
    df: pd.DataFrame,
    x: str,
    y: str,
    controls: Sequence[str],
    n_boot: int,
    rng: np.random.Generator,
    min_units: int,
    ci_percentiles: Sequence[float],
) -> dict[str, object] | None:
    """Spearman partial correlation of ``x`` and ``y`` given ``controls``, on ranks.

    Both variables are ranked, standardised and projected off the ranked controls; the
    correlation of the two residuals is the partial correlation. Used by the confounding step,
    where the controls are the confounders named for that hypothesis.

    Parameters
    ----------
    df : pandas.DataFrame
        One row per RBP.
    x, y : str
        Variable and outcome.
    controls : sequence of str
        Confounders to project out.
    n_boot : int
        Bootstrap replicates over RBPs.
    rng : numpy.random.Generator
        Generator of the stage.
    min_units : int
        Fewest complete rows; below it returns None.
    ci_percentiles : sequence of float
        Lower and upper percentile of the bootstrap interval.

    Returns
    -------
    dict or None
        ``x``, ``y``, ``controls``, ``n_rbps``, ``rho_partial``, ``ci_low``, ``ci_high``.
    """
    d = df[[x, y, *controls]].dropna()
    if len(d) < min_units:
        return None

    def residual_correlation(frame: pd.DataFrame) -> float:
        r = frame.rank().to_numpy(float)
        r = (r - r.mean(0)) / r.std(0)
        z = np.column_stack([np.ones(len(frame)), r[:, 2:]])
        rx = r[:, 0] - z @ np.linalg.lstsq(z, r[:, 0], rcond=None)[0]
        ry = r[:, 1] - z @ np.linalg.lstsq(z, r[:, 1], rcond=None)[0]
        if np.std(rx) == 0 or np.std(ry) == 0:
            return np.nan
        return float(np.corrcoef(rx, ry)[0, 1])

    obs = residual_correlation(d)
    boots = []
    for _ in range(n_boot):
        value = residual_correlation(d.iloc[rng.integers(0, len(d), len(d))])
        if np.isfinite(value):
            boots.append(value)
    boots = np.asarray(boots)
    lo, hi = ci_percentiles
    return {
        "x": x,
        "y": y,
        "controls": ",".join(controls),
        "n_rbps": len(d),
        "rho_partial": obs,
        "ci_low": float(np.percentile(boots, lo)) if boots.size else np.nan,
        "ci_high": float(np.percentile(boots, hi)) if boots.size else np.nan,
    }
