"""Stage 10.2: models of whether a matched pair is ranked correctly (P5, combine step).

The data are P5's pair sample (:mod:`src.failure_analysis.pairs`): one negative drawn from
each positive's cell, so each positive counts once, as in P2's within-cell concordance. The
outcome of a pair and run is ``correct`` (1, 0 or 0.5 for a tie). Features (``pairs.model``)
are standardised over the modelled rows (log-odds per SD); categorical ones become indicators
against a reference level. All estimates are associations on these checkpoints and labels.

- :func:`fit_logistic`: unpenalised logistic regression (a tie enters as a fractional outcome,
  the binomial quasi-likelihood), with :func:`cluster_covariance`: the multiway
  cluster-robust covariance of Cameron, Gelbach and Miller (2011) over genes and RBPs (pairs
  of one gene, in any RBP, and pairs of one RBP are correlated; the same pair appears once per
  run). The intersection term uses gene x RBP clusters; a non-positive variance is clipped at
  zero (reported).
- :func:`l2_logistic` and :func:`grouped_cv`: L2-penalised logistic regression (scikit-learn,
  a tie as two half-weight rows), its penalty chosen by cross-validation grouped by gene, and the
  out-of-fold AUROC and deviance explained of nested feature sets with folds grouped by gene or
  by RBP: do the associations predict the outcome of pairs in held-out genes or RBPs?
- :func:`shallow_tree`: a depth-limited decision tree on the raw features, with its rules and
  grouped cross-validated AUROC.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from src.failure_analysis import metrics as m


class ModelError(RuntimeError):
    """A model cannot be fitted as specified."""


@dataclass
class Design:
    """A design matrix with its outcome and clusters.

    Attributes
    ----------
    X : pandas.DataFrame
        Standardised features, indicators and interactions (no intercept).
    y : numpy.ndarray
        Outcome in [0, 1].
    gene, rbp, experiment : numpy.ndarray
        Cluster codes of each row.
    scale : pandas.DataFrame
        Mean and SD used to standardise each continuous column (``kind``: continuous,
        indicator, interaction).
    dropped : int
        Rows left out for a missing value.
    raw : pandas.DataFrame
        The unstandardised features of the kept rows (for the tree).
    """

    X: pd.DataFrame
    y: np.ndarray
    gene: np.ndarray
    rbp: np.ndarray
    experiment: np.ndarray
    scale: pd.DataFrame
    dropped: int
    raw: pd.DataFrame


def build_design(
    frame: pd.DataFrame,
    continuous: list[str],
    categorical: dict[str, tuple[list[str], str]],
    factor: tuple[str, list[str]] | None = None,
    interactions: list[str] | None = None,
    zero_fill: list[str] | None = None,
) -> Design:
    """Standardised design matrix of the modelled rows.

    Parameters
    ----------
    frame : pandas.DataFrame
        One row per pair and run, with ``correct``, ``gene_id``, ``rbp``, ``cell_line`` and the
        named columns.
    continuous : list of str
        Columns used as numbers (standardised).
    categorical : dict
        Column name to (levels, reference level): an indicator per level except the reference
        (rows with another value are dropped).
    factor : tuple, optional
        (column, levels): a factor whose first level is the reference (the encoder, or ``None``).
    interactions : list of str, optional
        Columns (continuous names or categorical names) multiplied with every non-reference
        level of ``factor``.
    zero_fill : list of str, optional
        Continuous columns whose missing values are 0 before standardising (a feature that is
        undefined for some RBPs, with its availability as its own column).

    Returns
    -------
    Design
    """
    interactions = interactions or []
    zero_fill = set(zero_fill or [])
    data = frame.copy()
    for column in zero_fill:
        data[column] = data[column].astype(float).fillna(0.0)
    needed = [*continuous, *categorical]
    if factor is not None:
        needed.append(factor[0])
    keep = np.ones(len(data), bool)
    for column in needed:
        values = data[column]
        if column in categorical:
            keep &= values.astype(str).isin(categorical[column][0]).to_numpy()
        elif column == (factor[0] if factor else None):
            keep &= values.astype(str).isin(factor[1]).to_numpy()
        else:
            keep &= np.isfinite(values.astype(float).to_numpy())
    keep &= np.isfinite(data["correct"].astype(float).to_numpy())
    dropped = int((~keep).sum())
    data = data[keep].reset_index(drop=True)
    columns: dict[str, np.ndarray] = {}
    scale_rows = []
    for column in continuous:
        x = data[column].astype(float).to_numpy()
        mean, sd = float(x.mean()), float(x.std())
        if sd == 0:
            raise ModelError(f"{column} is constant over the modelled rows")
        columns[column] = (x - mean) / sd
        scale_rows.append({"term": column, "kind": "continuous", "mean": mean, "sd": sd})
    for column, (levels, reference) in categorical.items():
        values = data[column].astype(str).to_numpy()
        for level in levels:
            if level == reference:
                continue
            name = f"{column}={level}"
            columns[name] = (values == level).astype(float)
            scale_rows.append({"term": name, "kind": "indicator", "mean": np.nan, "sd": np.nan})
    if factor is not None:
        name, levels = factor
        values = data[name].astype(str).to_numpy()
        base = list(columns)  # main-effect columns only (no factor indicator, no interaction)
        partners = {}
        for term in interactions:
            partners[term] = [c for c in base if c == term or c.startswith(f"{term}=")]
            if not partners[term]:
                raise ModelError(f"interaction with {term}: not a model feature")
        for level in levels[1:]:
            indicator = (values == level).astype(float)
            columns[f"{name}={level}"] = indicator
            scale_rows.append(
                {"term": f"{name}={level}", "kind": "indicator", "mean": np.nan, "sd": np.nan}
            )
            for term in interactions:
                for part in partners[term]:
                    columns[f"{part}:{name}={level}"] = columns[part] * indicator
                    scale_rows.append(
                        {
                            "term": f"{part}:{name}={level}",
                            "kind": "interaction",
                            "mean": np.nan,
                            "sd": np.nan,
                        }
                    )
    X = pd.DataFrame(columns)
    raw_columns = [c for c in [*continuous, *categorical] if c in data]
    if factor is not None:
        raw_columns.append(factor[0])
    return Design(
        X=X,
        y=data["correct"].astype(float).to_numpy(),
        gene=pd.factorize(data["gene_id"])[0],
        rbp=pd.factorize(data["rbp"])[0],
        experiment=pd.factorize(data["rbp"].astype(str) + "|" + data["cell_line"].astype(str))[0],
        scale=pd.DataFrame(scale_rows),
        dropped=dropped,
        raw=data[raw_columns].copy(),
    )


def collinearity(X: pd.DataFrame, columns: list[str]) -> pd.DataFrame:
    """Variance inflation factor of each column and its most correlated partner."""
    sub = X[columns]
    corr = np.corrcoef(sub.to_numpy(), rowvar=False)
    corr = np.atleast_2d(corr)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            vif = np.diag(np.linalg.inv(corr))
        except np.linalg.LinAlgError:
            vif = np.full(len(columns), np.inf)
    rows = []
    for k, column in enumerate(columns):
        others = np.abs(corr[k]).copy()
        others[k] = -1
        j = int(np.argmax(others)) if len(columns) > 1 else k
        rows.append(
            {
                "term": column,
                "vif": float(vif[k]),
                "partner": columns[j] if len(columns) > 1 else "",
                "correlation": float(corr[k, j]) if len(columns) > 1 else np.nan,
            }
        )
    return pd.DataFrame(rows)


def fit_logistic(
    X: np.ndarray, y: np.ndarray, iterations: int = 50, tolerance: float = 1e-9
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Unpenalised logistic regression with an intercept (first coefficient), by IRLS.

    ``y`` may be fractional (a tie is 0.5): the binomial quasi-likelihood. Step halving keeps
    the deviance from rising.

    Returns
    -------
    beta : numpy.ndarray
        ``[1 + features]``.
    mu : numpy.ndarray
        Fitted probabilities.
    bread : numpy.ndarray
        Inverse of the information matrix ``(X' W X)^-1``.

    Raises
    ------
    ModelError
        If the information matrix is singular.
    """
    Z = np.column_stack([np.ones(len(y)), X])
    beta = np.zeros(Z.shape[1])
    mean = float(np.clip(y.mean(), 1e-6, 1 - 1e-6))
    beta[0] = np.log(mean / (1 - mean))

    def deviance(b: np.ndarray) -> float:
        eta = Z @ b
        return float(np.sum(np.logaddexp(0, eta) - y * eta))

    current = deviance(beta)
    for _ in range(iterations):
        eta = Z @ beta
        mu = 1 / (1 + np.exp(-eta))
        weight = mu * (1 - mu)
        information = Z.T @ (Z * weight[:, None])
        gradient = Z.T @ (y - mu)
        try:
            step = np.linalg.solve(information, gradient)
        except np.linalg.LinAlgError as error:
            raise ModelError("singular information matrix (collinear columns?)") from error
        size = 1.0
        while True:
            trial = beta + size * step
            value = deviance(trial)
            if value <= current + 1e-12 or size < 1e-6:
                break
            size /= 2
        beta, previous, current = trial, current, value
        if np.max(np.abs(size * step)) < tolerance or abs(previous - current) < tolerance:
            break
    eta = Z @ beta
    mu = 1 / (1 + np.exp(-eta))
    information = Z.T @ (Z * (mu * (1 - mu))[:, None])
    try:
        bread = np.linalg.inv(information)
    except np.linalg.LinAlgError as error:
        raise ModelError("singular information matrix (collinear columns?)") from error
    return beta, mu, bread


def cluster_covariance(
    X: np.ndarray, y: np.ndarray, mu: np.ndarray, bread: np.ndarray, clusters: list[np.ndarray]
) -> tuple[np.ndarray, int]:
    """Multiway cluster-robust covariance (Cameron, Gelbach and Miller 2011).

    For two clusterings A and B: ``V = V_A + V_B - V_{A x B}``, each ``V_C = c_C bread M_C
    bread`` with ``M_C`` the sum over clusters of the outer products of the summed score
    contributions and ``c_C = G / (G - 1)`` (G clusters). One clustering gives the usual
    one-way covariance. Negative variances on the diagonal (possible for the multiway form)
    are clipped at zero.

    Returns
    -------
    covariance : numpy.ndarray
        ``[1 + features, 1 + features]``.
    clipped : int
        Diagonal entries clipped.
    """
    Z = np.column_stack([np.ones(len(y)), X])
    scores = Z * (y - mu)[:, None]

    def meat(code: np.ndarray) -> np.ndarray:
        code = pd.factorize(code)[0]
        groups = int(code.max()) + 1
        summed = np.column_stack(
            [np.bincount(code, weights=scores[:, j], minlength=groups) for j in range(Z.shape[1])]
        )
        factor = groups / (groups - 1) if groups > 1 else 1.0
        return factor * summed.T @ summed

    if len(clusters) == 1:
        total = meat(clusters[0])
    elif len(clusters) == 2:
        a, b = (np.asarray(c, np.int64) for c in clusters)
        both = a * (int(b.max()) + 1) + b  # gene x RBP intersections
        total = meat(a) + meat(b) - meat(both)
    else:
        raise ModelError("one or two clusterings")
    covariance = bread @ total @ bread
    diagonal = np.diag(covariance).copy()
    clipped = int((diagonal < 0).sum())
    if clipped:
        np.fill_diagonal(covariance, np.maximum(diagonal, 0))
    return covariance, clipped


def coefficient_table(
    names: list[str], beta: np.ndarray, covariance: np.ndarray, confidence: float
) -> pd.DataFrame:
    """Estimate, SE, interval, odds ratio and Wald p of each coefficient (intercept first)."""
    se = np.sqrt(np.diag(covariance))
    z = stats.norm.ppf(0.5 + confidence / 2)
    terms = ["intercept", *names]
    table = pd.DataFrame(
        {
            "term": terms,
            "estimate": beta,
            "se": se,
            "low": beta - z * se,
            "high": beta + z * se,
            "odds_ratio": np.exp(beta),
            "p": m.wald_p(beta, se),
        }
    )
    return table


def combined_effects(
    names: list[str],
    beta: np.ndarray,
    covariance: np.ndarray,
    base_terms: list[str],
    factor: str,
    levels: list[str],
    confidence: float,
) -> pd.DataFrame:
    """Effect of each term at every factor level: the main effect (reference level) plus the
    level's interaction, with its interval from the covariance."""
    index = {name: k + 1 for k, name in enumerate(names)}
    z = stats.norm.ppf(0.5 + confidence / 2)
    rows = []
    for term in base_terms:
        if term not in index:
            continue
        for level in levels:
            vector = np.zeros(len(beta))
            vector[index[term]] = 1
            interaction = f"{term}:{factor}={level}"
            if interaction in index:
                vector[index[interaction]] = 1
            elif level != levels[0]:
                pass  # no interaction with this term: the same effect at every level
            estimate = float(vector @ beta)
            se = float(np.sqrt(max(vector @ covariance @ vector, 0)))
            rows.append(
                {
                    "term": term,
                    "level": level,
                    "estimate": estimate,
                    "se": se,
                    "low": estimate - z * se,
                    "high": estimate + z * se,
                    "p": float(m.wald_p(np.array(estimate), np.array(se))),
                    "interaction": interaction in index,
                }
            )
    return pd.DataFrame(rows)


def _binary_rows(
    X: np.ndarray, y: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """A fractional outcome as two weighted binary rows (only where it is fractional)."""
    whole = (y == 0) | (y == 1)
    frac = ~whole
    rows = np.r_[np.flatnonzero(whole), np.flatnonzero(frac), np.flatnonzero(frac)]
    labels = np.r_[y[whole], np.ones(frac.sum()), np.zeros(frac.sum())]
    weights = np.r_[np.ones(whole.sum()), y[frac], 1 - y[frac]]
    return X[rows], labels.astype(int), weights, rows


def _log_loss(y: np.ndarray, p: np.ndarray) -> float:
    p = np.clip(p, 1e-12, 1 - 1e-12)
    return float(-np.sum(y * np.log(p) + (1 - y) * np.log(1 - p)))


def outcome_auroc(y: np.ndarray, p: np.ndarray) -> float:
    """AUROC of predictions ``p`` for the outcome ``y`` (a tie counts half as each)."""
    values = np.r_[p, p]
    labels = np.r_[np.ones(len(y), int), np.zeros(len(y), int)]
    weights = np.r_[y, 1 - y]
    return float(m.weighted_auroc(values, labels, weights))


def l2_logistic(X: np.ndarray, y: np.ndarray, c: float) -> Any:
    """L2-penalised logistic regression (scikit-learn, lbfgs) on a fractional outcome."""
    from sklearn.linear_model import LogisticRegression

    Xb, yb, wb, _ = _binary_rows(X, y)
    model = LogisticRegression(C=c, max_iter=500, tol=1e-6)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        model.fit(Xb, yb, sample_weight=wb)
    return model


def grouped_cv(
    X: np.ndarray,
    y: np.ndarray,
    groups: np.ndarray,
    c: float,
    folds: int,
    seed: int,
) -> dict[str, float]:
    """Out-of-fold AUROC, log loss and deviance explained of the L2 model, folds by group.

    The null model of a fold predicts the training rows' mean outcome. ``deviance_explained``:
    1 - (model log loss) / (null log loss), out of fold.
    """
    from sklearn.model_selection import GroupKFold

    n_groups = len(np.unique(groups))
    k = min(folds, n_groups)
    if k < 2:
        raise ModelError("grouped cross-validation needs two groups")
    splitter = GroupKFold(n_splits=k, shuffle=True, random_state=seed)
    predicted = np.zeros(len(y))
    null = np.zeros(len(y))
    for train, test in splitter.split(X, y, groups):
        if X.shape[1]:
            model = l2_logistic(X[train], y[train], c)
            predicted[test] = model.predict_proba(X[test])[:, 1]
        else:
            predicted[test] = y[train].mean()
        null[test] = y[train].mean()
    model_loss, null_loss = _log_loss(y, predicted), _log_loss(y, null)
    return {
        "folds": k,
        "auroc": outcome_auroc(y, predicted),
        "log_loss": model_loss / len(y),
        "null_log_loss": null_loss / len(y),
        "deviance_explained": 1 - model_loss / null_loss if null_loss > 0 else np.nan,
    }


def choose_penalty(
    X: np.ndarray, y: np.ndarray, groups: np.ndarray, grid: list[float], folds: int, seed: int
) -> tuple[float, pd.DataFrame]:
    """The ``C`` of ``grid`` with the lowest out-of-fold log loss (folds grouped by ``groups``)."""
    rows = []
    for c in grid:
        rows.append({"C": float(c)} | grouped_cv(X, y, groups, float(c), folds, seed))
    table = pd.DataFrame(rows)
    best = float(table.loc[table["log_loss"].idxmin(), "C"])
    return best, table


def shallow_tree(
    raw: pd.DataFrame,
    y: np.ndarray,
    groups: dict[str, np.ndarray],
    depth: int,
    min_leaf: float,
    folds: int,
    seed: int,
) -> dict[str, Any]:
    """A depth-limited decision tree of the outcome on the raw features.

    Categorical columns become indicators. ``min_leaf``: the smallest leaf as a share of the
    rows. Returns the fitted tree, its feature names, the rules as text (with the weighted
    wrong / right mass of each leaf), one row per leaf (rows, mean outcome) and per grouping of
    ``groups`` (name to group codes, e.g. gene and RBP) the out-of-fold AUROC
    (``cv_auroc_<name>``). Features constant within a group (protein features within an RBP)
    can only generalise to held-out groups if folds keep each group whole.
    """
    from sklearn.model_selection import GroupKFold
    from sklearn.tree import DecisionTreeClassifier, export_text

    data = pd.get_dummies(raw, dtype=float)
    names = list(data.columns)
    X = data.to_numpy(float)
    Xb, yb, wb, _ = _binary_rows(X, y)
    leaf = max(int(min_leaf * len(y)), 1)
    tree = DecisionTreeClassifier(max_depth=depth, min_samples_leaf=leaf, random_state=seed)
    tree.fit(Xb, yb, sample_weight=wb)
    leaves = tree.apply(X)
    leaf_rows = (
        pd.DataFrame({"leaf": leaves, "correct": y})
        .groupby("leaf")
        .agg(rows=("correct", "size"), mean_correct=("correct", "mean"))
        .reset_index()
    )
    out: dict[str, Any] = {
        "tree": tree,
        "names": names,
        "rules": export_text(tree, feature_names=names, show_weights=True, decimals=3),
        "leaves": leaf_rows,
    }
    for grouping, codes in groups.items():
        k = min(folds, len(np.unique(codes)))
        if k < 2:
            out[f"cv_auroc_{grouping}"] = np.nan
            continue
        predicted = np.zeros(len(y))
        splitter = GroupKFold(n_splits=k, shuffle=True, random_state=seed)
        for train, test in splitter.split(X, y, codes):
            Xt, yt, wt, _ = _binary_rows(X[train], y[train])
            model = DecisionTreeClassifier(
                max_depth=depth, min_samples_leaf=leaf, random_state=seed
            )
            model.fit(Xt, yt, sample_weight=wt)
            predicted[test] = model.predict_proba(X[test])[:, 1]
        out[f"cv_auroc_{grouping}"] = outcome_auroc(y, predicted)
    return out
