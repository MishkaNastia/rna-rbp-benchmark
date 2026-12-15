"""Step 5 of the linear probing experiment: evaluation and statistics of the probes.

Reads ``<results_dir>/<RBP>/<feature set>/{metrics.json, predictions.parquet}`` (step 4) and
writes tables, figures and ``report.md`` to ``<summary_dir>``:

1. **Per RBP and feature set:** test AUROC with a 95 % percentile CI from resampling whole
   test genes (``bootstrap.resamples`` draws). The draws are made once per RBP and shared by
   all its feature sets, so per-RBP differences between feature sets get paired CIs too.
2. **Across RBPs:** mean test AUROC with a t-interval (df = RBPs - 1); RBPs are the unit.
3. **Contrasts** (paired over RBPs): mean - target per model; each embedding - one-hot; each
   embedding - 4-mer (the protocol's 20). Also, as an exploratory addition, every pair of
   encoders on the same vector (12). Per contrast: mean difference, t-interval, paired t-test,
   Wilcoxon signed-rank test, Holm-adjusted p within its family, and how many RBPs favour
   each side.
4. **Leakage sensitivity:** test AUROC again without the test windows that share sequence
   with a train window of the same RBP (``shares_train_sequence``), and the change.
5. **Fits:** selected C, grid extensions, limits, refits and convergence of every probe.
"""

from __future__ import annotations

import json
import zlib
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score

MODELS = {
    "dnabert2": "DNABERT-2",
    "rna_fm": "RNA-FM",
    "rinalmo_mega": "RiNALMo-mega",
    "hydra_rna": "HydraRNA",
}
BASELINE_NAMES = {"onehot": "one-hot", "kmer4": "4-mer"}
# The palette lives in src/analysis/style.py so that a model has the same colour in every
# figure of the project; these names are kept for the plot functions below.
from src.analysis.style import (
    BASELINE_COLOR,
    GRID,
    MODEL_COLORS,
    TEXT,
    TEXT_2,
)


def label(feature_set: str) -> str:
    """Readable name of a feature set, e.g. ``"RNA-FM target"``."""
    if feature_set in BASELINE_NAMES:
        return BASELINE_NAMES[feature_set]
    model, _, vector = feature_set.rpartition("_")
    return f"{MODELS[model]} {vector}"


def color(feature_set: str) -> str:
    """Colour of a feature set: its model's, grey for the baselines."""
    model = feature_set.rpartition("_")[0]
    return MODEL_COLORS.get(model, BASELINE_COLOR)


def collect(
    results_dir: str | Path | Sequence[str | Path],
    rbps: Sequence[str],
    feature_sets: Sequence[str],
) -> tuple[pd.DataFrame, dict[tuple[str, str], pd.DataFrame], list[tuple[str, str]]]:
    """Metrics and test predictions of every finished probe.

    ``results_dir`` may be several folders (the first 15's and the extension's); a probe is
    read from the first that holds it.

    Returns
    -------
    probes : pandas.DataFrame
        One row per finished probe: fit and AUROC fields of ``metrics.json``.
    predictions : dict
        ``(rbp, feature_set)`` -> test predictions (only converged probes have them).
    missing : list
        ``(rbp, feature_set)`` without ``metrics.json``.
    """
    dirs = [results_dir] if isinstance(results_dir, (str, Path)) else list(results_dir)
    rows, predictions, missing = [], {}, []
    for rbp in rbps:
        for feature_set in feature_sets:
            folders = (Path(d) / rbp / feature_set for d in dirs)
            folder = next((f for f in folders if (f / "metrics.json").exists()), None)
            if folder is None:
                missing.append((rbp, feature_set))
                continue
            m = json.loads((folder / "metrics.json").read_text())
            selected = m["refit"] or m["selected_fit"]
            rows.append(
                {
                    "rbp": rbp,
                    "feature_set": feature_set,
                    "dim": m["dim"],
                    "n_train": m["n"]["train"],
                    "n_val": m["n"]["val"],
                    "n_test": m["n"]["test"],
                    "C": m["C"],
                    "C_exponent": m["C_exponent"],
                    "C_extended": m["C_extended"],
                    "C_at_limit": m["C_at_limit"],
                    "refit": m["refit"] is not None,
                    "converged": m["converged"],
                    "n_iter": selected["n_iter"],
                    "fits": m["fits"],
                    "train_auroc": m["train_auroc"],
                    "val_auroc": m["val_auroc"],
                    "test_auroc": m["test_auroc"],
                    "seconds": m["seconds"]["total"],
                    **sweep_counts(folder / "sweep.csv"),
                }
            )
            if (folder / "predictions.parquet").exists():
                predictions[(rbp, feature_set)] = pd.read_parquet(folder / "predictions.parquet")
    return pd.DataFrame(rows), predictions, missing


def sweep_counts(path: Path) -> dict[str, int]:
    """Fits of a probe's C search (``sweep.csv``) and how many did not converge."""
    if not path.exists():
        return {"sweep_fits": 0, "sweep_not_converged": 0}
    sweep = pd.read_csv(path)
    return {
        "sweep_fits": len(sweep),
        "sweep_not_converged": int((~sweep["converged"].astype(bool)).sum()),
    }


def gene_counts(genes: np.ndarray, resamples: int, rng: np.random.Generator) -> np.ndarray:
    """How often each gene is drawn in each resample, ``[resamples, genes]``.

    Each resample draws as many genes as there are, with replacement.
    """
    n = len(genes)
    draws = rng.integers(0, n, size=(resamples, n))
    counts = np.zeros((resamples, n), dtype=np.float64)
    np.add.at(counts, (np.repeat(np.arange(resamples), n), draws.ravel()), 1.0)
    return counts


def weighted_auroc(scores: np.ndarray, labels: np.ndarray, weights: np.ndarray) -> np.ndarray:
    """AUROC under row weights, for many weight vectors at once.

    Equals :func:`sklearn.metrics.roc_auc_score` with ``sample_weight`` (ties count one half):
    a row of weight k counts as k copies of it.

    Parameters
    ----------
    scores, labels : numpy.ndarray
        ``[n]``; labels 0/1.
    weights : numpy.ndarray
        ``[n]`` or ``[resamples, n]``.

    Returns
    -------
    numpy.ndarray
        ``[resamples]`` (a scalar array for 1-D weights); NaN where a class has no weight.
    """
    weights = np.atleast_2d(weights)
    order = np.argsort(scores, kind="mergesort")
    s, y, w = scores[order], labels[order].astype(bool), weights[:, order]
    starts = np.flatnonzero(np.r_[True, s[1:] != s[:-1]])
    pos = np.add.reduceat(np.where(y, w, 0.0), starts, axis=1)
    neg = np.add.reduceat(np.where(y, 0.0, w), starts, axis=1)
    below = np.cumsum(neg, axis=1) - neg
    with np.errstate(invalid="ignore", divide="ignore"):
        auc = (pos * (below + 0.5 * neg)).sum(axis=1) / (pos.sum(axis=1) * neg.sum(axis=1))
    return auc if auc.shape[0] > 1 else auc.reshape(())


def rbp_bootstrap(
    tables: Mapping[str, pd.DataFrame], resamples: int, seed: int | Sequence[int]
) -> tuple[pd.DataFrame, dict[str, dict[str, np.ndarray]]]:
    """Test AUROC of one RBP's feature sets, full and without shared-sequence windows.

    Parameters
    ----------
    tables : mapping of feature set to predictions
        Test predictions with ``site_id``, ``gene_id``, ``label``, ``score`` and
        ``shares_train_sequence``; every table must hold the same rows in the same order.
    resamples, seed : int
        Gene bootstrap; one set of draws for all feature sets.

    Returns
    -------
    table : pandas.DataFrame
        Per feature set: ``auroc``, ``ci_low``, ``ci_high``, ``auroc_clean`` and its CI,
        ``clean_change`` (clean - full) and its CI, window and gene counts.
    draws : dict
        Feature set -> ``{"full": [resamples], "clean": [resamples]}`` bootstrap AUROCs.
    """
    reference = next(iter(tables.values()))
    for name, frame in tables.items():
        if not frame["site_id"].equals(reference["site_id"]):
            raise ValueError(f"{name}: test rows differ from the other feature sets")
    gene_index, genes = pd.factorize(reference["gene_id"])
    counts = gene_counts(np.asarray(genes), resamples, np.random.default_rng(seed))
    weights = counts[:, gene_index]
    clean = ~reference["shares_train_sequence"].to_numpy(bool)
    labels = reference["label"].to_numpy()
    rows, draws = [], {}
    for name, frame in tables.items():
        scores = frame["score"].to_numpy(np.float64)
        full = weighted_auroc(scores, labels, weights)
        kept = weighted_auroc(scores, labels, weights * clean)
        draws[name] = {"full": full, "clean": kept}
        point = float(roc_auc_score(labels, scores))
        point_clean = float(roc_auc_score(labels[clean], scores[clean]))
        rows.append(
            {
                "feature_set": name,
                "auroc": point,
                **interval(full, "ci"),
                "auroc_clean": point_clean,
                **interval(kept, "clean_ci"),
                "clean_change": point_clean - point,
                **interval(kept - full, "clean_change_ci"),
                "test_windows": len(labels),
                "test_genes": len(genes),
                "removed_windows": int((~clean).sum()),
                "removed_positives": int(((~clean) & (labels == 1)).sum()),
            }
        )
    return pd.DataFrame(rows), draws


def rbp_seed(seed: int, rbp: str) -> list[int]:
    """Seed of an RBP's gene bootstrap: the configured seed and the CRC-32 of its name.

    It depends on the RBP only, not on which RBPs are summarised together, so an RBP's CIs are
    the same in the first 15's summary and in the 63's.
    """
    return [int(seed), zlib.crc32(rbp.encode())]


def interval(values: np.ndarray, prefix: str, level: float = 0.95) -> dict[str, float]:
    """Percentile interval of bootstrap values, ignoring NaN."""
    tail = (1 - level) / 2 * 100
    low, high = np.nanpercentile(values, [tail, 100 - tail])
    return {f"{prefix}_low": float(low), f"{prefix}_high": float(high)}


def t_interval(values: Sequence[float], level: float = 0.95) -> dict[str, float]:
    """Mean, SD and t-interval of values over RBPs (df = n - 1)."""
    x = np.asarray(values, dtype=np.float64)
    x = x[~np.isnan(x)]
    n = len(x)
    mean = float(x.mean()) if n else float("nan")
    sd = float(x.std(ddof=1)) if n > 1 else float("nan")
    half = float(stats.t.ppf(0.5 + level / 2, n - 1) * sd / np.sqrt(n)) if n > 1 else float("nan")
    return {"n": n, "mean": mean, "sd": sd, "t_low": mean - half, "t_high": mean + half}


def holm(p_values: Sequence[float]) -> np.ndarray:
    """Holm-Bonferroni adjusted p-values (NaN kept as NaN)."""
    p = np.asarray(p_values, dtype=np.float64)
    adjusted = np.full_like(p, np.nan)
    valid = np.flatnonzero(~np.isnan(p))
    order = valid[np.argsort(p[valid])]
    m, running = len(order), 0.0
    for rank, index in enumerate(order):
        running = max(running, min(1.0, (m - rank) * p[index]))
        adjusted[index] = running
    return adjusted


def fisher_interval(rho: float, n: int, z: float = 1.96) -> dict[str, float]:
    """Confidence interval of a Spearman correlation from Fisher's z transform.

    The standard error of ``arctanh(rho)`` is ``sqrt(1.06 / (n - 3))`` for Spearman's rho
    (Fieller's approximation), against ``sqrt(1 / (n - 3))`` for Pearson's r.

    Parameters
    ----------
    rho : float
        The observed Spearman correlation.
    n : int
        The number of pairs it was computed from.
    z : float, default 1.96
        The normal quantile of the interval, 1.96 for 95 %.

    Returns
    -------
    dict
        ``ci_low`` and ``ci_high``, back-transformed with ``tanh``, hence within -1 and 1.
    """
    half_width = z * float(np.sqrt(1.06 / (n - 3)))
    return {
        "ci_low": float(np.tanh(np.arctanh(rho) - half_width)),
        "ci_high": float(np.tanh(np.arctanh(rho) + half_width)),
    }


def rank_residuals(frame: pd.DataFrame, controls: Sequence[str]) -> pd.DataFrame:
    """Rank every numeric column and remove what the control columns explain.

    Each numeric column of ``frame`` is replaced by its ranks and regressed by least squares
    on an intercept and the ranks of ``controls``; the residuals are returned. A Pearson
    correlation between two of them is a partial Spearman correlation given the controls
    (:func:`partial_spearman`).

    Parameters
    ----------
    frame : pandas.DataFrame
        One row per unit (here per RBP). Non-numeric columns are dropped.
    controls : sequence of str
        Numeric columns of ``frame`` to remove from all of them.

    Returns
    -------
    pandas.DataFrame
        The residual ranks, with the rows and the numeric columns of ``frame``. The control
        columns are kept too; their residuals are 0 up to rounding.
    """
    ranks = frame.select_dtypes("number").rank()
    design = np.column_stack([np.ones(len(ranks)), ranks[list(controls)].to_numpy()])
    coefficients = np.linalg.lstsq(design, ranks.to_numpy(), rcond=None)[0]
    return ranks - design @ coefficients


def partial_spearman(
    x_residuals: Sequence[float], y_residuals: Sequence[float], n_controls: int
) -> dict[str, float]:
    """Partial Spearman correlation of two residual-rank columns, with its t-test.

    Parameters
    ----------
    x_residuals, y_residuals : sequence of float
        Two columns of :func:`rank_residuals`, from the same frame.
    n_controls : int
        How many control columns were removed; the test has ``n - 2 - n_controls`` degrees of
        freedom.

    Returns
    -------
    dict
        ``rho`` (the correlation of the residuals), ``p`` (two-sided t-test) and ``df``.
    """
    x = np.asarray(x_residuals, dtype=np.float64)
    y = np.asarray(y_residuals, dtype=np.float64)
    df = len(x) - 2 - n_controls
    rho = float(np.corrcoef(x, y)[0, 1])
    t = rho * np.sqrt(df / (1 - rho**2))
    return {"rho": rho, "p": float(2 * stats.t.sf(abs(t), df)), "df": df}


def variance_decomposition(
    values: pd.DataFrame, row_name: str = "rbp", column_name: str = "feature_set"
) -> pd.DataFrame:
    """Split the variance of a complete two-way table between its rows, columns and residual.

    An additive two-way decomposition without replication: the sum of squares of the row
    means, of the column means and of what is left (the interaction, which cannot be told
    apart from noise with one value per cell).

    Parameters
    ----------
    values : pandas.DataFrame
        One value per cell, rows by columns, with no missing value (here the 63 RBPs by the
        10 feature sets).
    row_name, column_name : str
        Names of the two factors in the returned ``source`` column.

    Returns
    -------
    pandas.DataFrame
        One row per source (the two factors, the residual and the total) with ``df``,
        ``sum_sq``, ``share`` of the total sum of squares and ``mean_sq``.

    Raises
    ------
    ValueError
        If ``values`` has a missing value.
    """
    if values.isna().to_numpy().any():
        raise ValueError("variance_decomposition needs a table without missing values")
    table = values.to_numpy(dtype=np.float64)
    n_rows, n_columns = table.shape
    grand = table.mean()
    total = float(((table - grand) ** 2).sum())
    rows = float(n_columns * ((table.mean(axis=1) - grand) ** 2).sum())
    columns = float(n_rows * ((table.mean(axis=0) - grand) ** 2).sum())
    sources = [
        (row_name, n_rows - 1, rows),
        (column_name, n_columns - 1, columns),
        ("residual", (n_rows - 1) * (n_columns - 1), total - rows - columns),
        ("total", n_rows * n_columns - 1, total),
    ]
    out = pd.DataFrame(sources, columns=["source", "df", "sum_sq"])
    out["share"] = out["sum_sq"] / total
    out["mean_sq"] = out["sum_sq"] / out["df"]
    return out


def contrast_list(feature_sets: Sequence[str]) -> list[dict[str, str]]:
    """The protocol's 20 contrasts and the 12 exploratory encoder pairs, as present."""
    present = set(feature_sets)
    models = [m for m in MODELS if f"{m}_target" in present or f"{m}_mean" in present]
    out = []
    for m in models:
        out.append({"family": "mean - target", "a": f"{m}_mean", "b": f"{m}_target"})
    for base in ("onehot", "kmer4"):
        for m in models:
            for vector in ("target", "mean"):
                out.append(
                    {
                        "family": f"embedding - {BASELINE_NAMES[base]}",
                        "a": f"{m}_{vector}",
                        "b": base,
                    }
                )
    for vector in ("target", "mean"):
        for i, m1 in enumerate(models):
            for m2 in models[i + 1 :]:
                out.append(
                    {
                        "family": f"encoder vs encoder, {vector} (exploratory)",
                        "a": f"{m1}_{vector}",
                        "b": f"{m2}_{vector}",
                    }
                )
    return [c for c in out if c["a"] in present and c["b"] in present]


def contrasts(
    per_rbp: pd.DataFrame,
    draws: Mapping[str, Mapping[str, Mapping[str, np.ndarray]]],
    feature_sets: Sequence[str],
    level: float = 0.95,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Paired contrasts over RBPs, with per-RBP bootstrap CIs.

    Parameters
    ----------
    per_rbp : pandas.DataFrame
        ``rbp``, ``feature_set``, ``auroc`` (from :func:`rbp_bootstrap`).
    draws : mapping
        ``rbp`` -> feature set -> ``{"full": ...}`` bootstrap AUROCs.
    feature_sets : sequence of str

    Returns
    -------
    summary : pandas.DataFrame
        One row per contrast.
    by_rbp : pandas.DataFrame
        One row per contrast and RBP: difference and its bootstrap CI.
    """
    wide = per_rbp.pivot(index="rbp", columns="feature_set", values="auroc")
    summary, by_rbp = [], []
    for c in contrast_list(feature_sets):
        a, b = c["a"], c["b"]
        both = wide[[a, b]].dropna()
        d = (both[a] - both[b]).to_numpy()
        row = {**c, "a_label": label(a), "b_label": label(b), **t_interval(d, level)}
        if len(d) > 1 and np.any(d != 0):
            row["t_p"] = float(stats.ttest_1samp(d, 0.0).pvalue)
            row["wilcoxon_p"] = float(stats.wilcoxon(d).pvalue)
        else:
            row["t_p"] = row["wilcoxon_p"] = float("nan")
        row["rbps_a_better"] = int((d > 0).sum())
        row["rbps_b_better"] = int((d < 0).sum())
        favours_a = favours_b = 0
        for rbp in both.index:
            diff = draws[rbp][a]["full"] - draws[rbp][b]["full"]
            ci = interval(diff, "ci", level)
            if ci["ci_low"] > 0:
                favours_a += 1
            elif ci["ci_high"] < 0:
                favours_b += 1
            by_rbp.append(
                {
                    "family": c["family"],
                    "a": a,
                    "b": b,
                    "rbp": rbp,
                    "difference": float(both.loc[rbp, a] - both.loc[rbp, b]),
                    **ci,
                }
            )
        row["rbps_ci_favours_a"] = favours_a
        row["rbps_ci_favours_b"] = favours_b
        summary.append(row)
    summary = pd.DataFrame(summary)
    if len(summary):
        summary["holm_p"] = np.nan
        for rows in summary.groupby("family").groups.values():
            summary.loc[rows, "holm_p"] = holm(summary.loc[rows, "t_p"])
    return summary, pd.DataFrame(by_rbp)


def _style(ax, xlabel: str) -> None:
    ax.set_xlabel(xlabel, color=TEXT)
    ax.tick_params(colors=TEXT_2, length=0)
    ax.tick_params(axis="y", labelcolor=TEXT)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(TEXT_2)
    ax.grid(axis="x", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)


def plot_auroc(per_rbp: pd.DataFrame, means: pd.DataFrame, path: Path) -> None:
    """Dot plot: per-RBP test AUROC (small dots) and the mean with its t-interval."""
    import matplotlib.pyplot as plt

    order = list(means["feature_set"])[::-1]
    fig, ax = plt.subplots(figsize=(7.2, 0.42 * len(order) + 1.3))
    rng = np.random.default_rng(0)
    for y, fs in enumerate(order):
        values = per_rbp.loc[per_rbp["feature_set"] == fs, "auroc"]
        jitter = rng.uniform(-0.13, 0.13, len(values))
        filled = not fs.endswith("_mean")
        ax.scatter(values, y + jitter, s=16, color=color(fs), alpha=0.45, linewidths=0, zorder=2)
        m = means.set_index("feature_set").loc[fs]
        ax.plot(
            [m["t_low"], m["t_high"]],
            [y, y],
            color=TEXT,
            linewidth=2,
            zorder=3,
            solid_capstyle="round",
        )
        ax.scatter(
            [m["mean"]],
            [y],
            s=70,
            zorder=4,
            linewidths=2,
            edgecolors=color(fs),
            facecolors=color(fs) if filled else "white",
        )
        ax.annotate(
            f"{m['mean']:.3f}",
            (m["t_high"], y),
            xytext=(6, 0),
            textcoords="offset points",
            va="center",
            fontsize=8,
            color=TEXT,
        )
    ax.set_yticks(range(len(order)), [label(fs) for fs in order], color=TEXT)
    ax.axvline(0.5, color=TEXT_2, linewidth=0.8, linestyle=(0, (2, 2)))
    _style(ax, "Test AUROC (dots: RBPs; marker and bar: mean, 95 % t-interval)")
    ax.set_title(
        "Linear probes on frozen embeddings vs sequence baselines",
        loc="left",
        color=TEXT,
        fontsize=11,
    )
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def plot_heatmap(per_rbp: pd.DataFrame, feature_sets: Sequence[str], path: Path) -> None:
    """RBP x feature-set heatmap of test AUROC, values printed in the cells."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap

    ramp = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]
    cmap = LinearSegmentedColormap.from_list("blue", ramp)
    wide = per_rbp.pivot(index="rbp", columns="feature_set", values="auroc")
    wide = wide[[fs for fs in feature_sets if fs in wide.columns]]
    wide = wide.loc[wide.mean(axis=1).sort_values(ascending=False).index]
    values = wide.to_numpy()
    low, high = np.nanmin(values), np.nanmax(values)
    fig, ax = plt.subplots(figsize=(0.82 * wide.shape[1] + 2.2, 0.36 * wide.shape[0] + 1.8))
    image = ax.imshow(values, cmap=cmap, vmin=low, vmax=high, aspect="auto")
    for (i, j), v in np.ndenumerate(values):
        if np.isnan(v):
            ax.text(j, i, "n/a", ha="center", va="center", fontsize=7, color=TEXT_2)
            continue
        dark = (v - low) / (high - low + 1e-12) > 0.55
        ax.text(
            j, i, f"{v:.3f}", ha="center", va="center", fontsize=7, color="white" if dark else TEXT
        )
    ax.set_xticks(
        range(wide.shape[1]),
        [label(fs) for fs in wide.columns],
        rotation=40,
        ha="right",
        color=TEXT,
        fontsize=8,
    )
    ax.set_yticks(range(wide.shape[0]), wide.index, color=TEXT, fontsize=8)
    ax.tick_params(length=0)
    ax.set_xticks(np.arange(-0.5, wide.shape[1]), minor=True)
    ax.set_yticks(np.arange(-0.5, wide.shape[0]), minor=True)
    ax.grid(which="minor", color="white", linewidth=2)
    ax.tick_params(which="minor", length=0)
    for side in ax.spines.values():
        side.set_visible(False)
    bar = fig.colorbar(image, ax=ax, fraction=0.03, pad=0.02)
    bar.set_label("Test AUROC", color=TEXT)
    bar.outline.set_visible(False)
    ax.set_title(
        "Test AUROC per RBP (rows sorted by their mean)", loc="left", color=TEXT, fontsize=11
    )
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def plot_forest(
    table: pd.DataFrame,
    by_rbp: pd.DataFrame,
    path: Path,
    title: str,
    xlabel: str,
    value: str = "mean",
    low: str = "t_low",
    high: str = "t_high",
) -> None:
    """Forest plot of paired differences: per-RBP dots and the mean with its t-interval."""
    import matplotlib.pyplot as plt

    rows = table.reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(7.6, 0.34 * len(rows) + 1.4))
    rng = np.random.default_rng(0)
    families = list(dict.fromkeys(rows["family"]))
    ticks, names, y = [], [], 0.0
    for family in families[::-1]:
        part = rows[rows["family"] == family].iloc[::-1]
        for _, r in part.iterrows():
            dots = by_rbp[(by_rbp["a"] == r["a"]) & (by_rbp["b"] == r["b"])]["difference"]
            ax.scatter(
                dots,
                y + rng.uniform(-0.12, 0.12, len(dots)),
                s=10,
                color=color(r["a"]),
                alpha=0.4,
                linewidths=0,
                zorder=2,
            )
            ax.plot(
                [r[low], r[high]], [y, y], color=TEXT, linewidth=2, zorder=3, solid_capstyle="round"
            )
            ax.scatter(
                [r[value]],
                [y],
                s=46,
                color=color(r["a"]),
                zorder=4,
                edgecolors="white",
                linewidths=1.5,
            )
            ticks.append(y)
            names.append(f"{r['a_label']} − {r['b_label']}")
            y += 1
        ax.text(
            0.0,
            y - 0.25,
            family,
            transform=ax.get_yaxis_transform(),
            fontsize=8.5,
            color=TEXT,
            fontweight="bold",
            va="bottom",
            ha="left",
        )
        y += 1.0
    ax.axvline(0, color=TEXT_2, linewidth=0.9)
    ax.set_yticks(ticks, names, color=TEXT, fontsize=8)
    ax.set_ylim(-0.8, y - 0.4)
    _style(ax, xlabel)
    ax.set_title(title, loc="left", color=TEXT, fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def plot_leakage(per_rbp: pd.DataFrame, leak: pd.DataFrame, path: Path) -> None:
    """Change in test AUROC when the shared-sequence windows are removed.

    ``leak`` is :func:`summarise`'s leakage table (``feature_set``, ``label``, ``mean`` and its
    t-interval), one row per feature set; the dots are the RBPs' ``clean_change``.
    """
    import matplotlib.pyplot as plt

    rows = leak.reset_index(drop=True).iloc[::-1]
    fig, ax = plt.subplots(figsize=(7.2, 0.4 * len(rows) + 1.3))
    rng = np.random.default_rng(0)
    for y, (_, r) in enumerate(rows.iterrows()):
        feature_set = r["feature_set"]
        d = per_rbp.loc[per_rbp["feature_set"] == feature_set, "clean_change"]
        ax.scatter(
            d,
            y + rng.uniform(-0.12, 0.12, len(d)),
            s=14,
            color=color(feature_set),
            alpha=0.45,
            linewidths=0,
            zorder=2,
        )
        ax.plot(
            [r["t_low"], r["t_high"]],
            [y, y],
            color=TEXT,
            linewidth=2,
            zorder=3,
            solid_capstyle="round",
        )
        ax.scatter(
            [r["mean"]],
            [y],
            s=50,
            color=color(feature_set),
            zorder=4,
            edgecolors="white",
            linewidths=1.5,
        )
    ax.axvline(0, color=TEXT_2, linewidth=0.9)
    ax.set_yticks(range(len(rows)), list(rows["label"]), color=TEXT, fontsize=8.5)
    _style(ax, "Test AUROC without shared-sequence windows − full test AUROC")
    ax.set_title(
        "Leakage sensitivity: windows overlapping a train window removed",
        loc="left",
        color=TEXT,
        fontsize=11,
    )
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def summarise(
    results_dir: str | Path,
    summary_dir: str | Path,
    rbps: Sequence[str],
    feature_sets: Sequence[str],
    bootstrap: Mapping[str, Any],
    overlaps: pd.DataFrame | None = None,
    subsets: Mapping[str, Sequence[str]] | None = None,
    title: str = "Linear probing of frozen encoders on HepG2 eCLIP: results",
) -> dict[str, Any]:
    """Build every table and figure of step 5 and write ``report.md``.

    Parameters
    ----------
    results_dir : str or Path, or a sequence of them
        Probe results (:func:`collect`).
    summary_dir : str or Path
    rbps, feature_sets : sequence of str
    bootstrap : mapping
        ``resamples``, ``seed``, ``level``.
    overlaps : pandas.DataFrame, optional
        Step 1's ``split_overlaps.csv``, to compare the removed-window counts with.
    subsets : mapping of str to RBP lists, optional
        Named sets of RBPs (the first 15, the other 48): means and contrasts are also given
        within each, so a later set can replicate an earlier one.
    title : str
        Heading of ``report.md``.

    Returns
    -------
    dict
        Counts written to ``summary.json``.
    """
    out = Path(summary_dir)
    (out / "figures").mkdir(parents=True, exist_ok=True)
    level = bootstrap["level"]
    probes, predictions, missing = collect(results_dir, rbps, feature_sets)
    probes.to_csv(out / "probes.csv", index=False)

    tables, draws = [], {}
    for rbp in rbps:
        mine = {fs: predictions[(rbp, fs)] for fs in feature_sets if (rbp, fs) in predictions}
        if not mine:
            continue
        seed = rbp_seed(bootstrap["seed"], rbp)
        table, draws[rbp] = rbp_bootstrap(mine, bootstrap["resamples"], seed)
        tables.append(table.assign(rbp=rbp))
    per_rbp = pd.concat(tables, ignore_index=True)
    first = ["rbp", "feature_set"]
    per_rbp = per_rbp[first + [c for c in per_rbp.columns if c not in first]]
    check = per_rbp.merge(probes[["rbp", "feature_set", "test_auroc"]], on=first)
    if not np.allclose(check["auroc"], check["test_auroc"]):
        raise ValueError("test AUROC from predictions differs from metrics.json")
    if subsets:
        subset_of = {rbp: name for name, members in subsets.items() for rbp in members}
        per_rbp["subset"] = per_rbp["rbp"].map(subset_of)
    per_rbp.to_csv(out / "auroc_per_rbp.csv", index=False)

    means = []
    for fs in feature_sets:
        part = per_rbp[per_rbp["feature_set"] == fs]
        if len(part):
            means.append(
                {
                    "feature_set": fs,
                    "label": label(fs),
                    **t_interval(part["auroc"], level),
                    "median": float(part["auroc"].median()),
                    "min": float(part["auroc"].min()),
                    "max": float(part["auroc"].max()),
                }
            )
    means = pd.DataFrame(means).sort_values("mean", ascending=False, ignore_index=True)
    means.to_csv(out / "auroc_mean.csv", index=False)

    present = [fs for fs in feature_sets if fs in set(per_rbp["feature_set"])]
    summary, by_rbp = contrasts(per_rbp, draws, present, level)
    summary.to_csv(out / "contrasts.csv", index=False)
    by_rbp.to_csv(out / "contrasts_per_rbp.csv", index=False)

    leak = []
    for fs in feature_sets:
        part = per_rbp[per_rbp["feature_set"] == fs]
        if len(part):
            leak.append(
                {
                    "feature_set": fs,
                    "label": label(fs),
                    **t_interval(part["clean_change"], level),
                    "mean_clean_auroc": float(part["auroc_clean"].mean()),
                    "rbps_lower_when_clean": int((part["clean_change"] < 0).sum()),
                }
            )
    leak = pd.DataFrame(leak)
    leak.to_csv(out / "leakage.csv", index=False)
    removed = per_rbp.drop_duplicates("rbp")[
        ["rbp", "test_windows", "removed_windows", "removed_positives"]
    ]
    removed = removed.assign(removed_share=removed["removed_windows"] / removed["test_windows"])
    if overlaps is not None:
        step1 = overlaps[(overlaps["earlier"] == "train") & (overlaps["later"] == "test")]
        step1 = step1.set_index("RBP")
        removed["step1_shared_sequence"] = removed["rbp"].map(
            step1["later_windows_shared_sequence"]
        )
    removed.to_csv(out / "leakage_removed_windows.csv", index=False)

    fits = (
        probes.groupby("feature_set")
        .agg(
            probes=("rbp", "size"),
            converged=("converged", "sum"),
            refit=("refit", "sum"),
            C_extended=("C_extended", "sum"),
            C_at_limit=("C_at_limit", "sum"),
            C_min=("C", "min"),
            C_median=("C", "median"),
            C_max=("C", "max"),
            max_iter_used=("n_iter", "max"),
            sweep_fits=("sweep_fits", "sum"),
            sweep_not_converged=("sweep_not_converged", "sum"),
            mean_val_auroc=("val_auroc", "mean"),
            mean_train_auroc=("train_auroc", "mean"),
            minutes=("seconds", lambda s: s.sum() / 60),
        )
        .reindex([fs for fs in feature_sets if fs in set(probes["feature_set"])])
    )
    counts = [
        "probes",
        "converged",
        "refit",
        "C_extended",
        "C_at_limit",
        "max_iter_used",
        "sweep_fits",
        "sweep_not_converged",
    ]
    fits[counts] = fits[counts].astype(int)
    fits.to_csv(out / "fits.csv")

    figures = out / "figures"
    plot_auroc(per_rbp, means, figures / "auroc_by_feature_set.png")
    plot_heatmap(per_rbp, feature_sets, figures / "auroc_heatmap.png")
    protocol = summary[~summary["family"].str.contains("exploratory")]
    if len(protocol):
        plot_forest(
            protocol,
            by_rbp,
            figures / "contrasts.png",
            "Paired differences in test AUROC (protocol contrasts)",
            "Difference in test AUROC (dots: RBPs; bar: mean, 95 % t-interval)",
        )
    explore = summary[summary["family"].str.contains("exploratory")]
    if len(explore):
        plot_forest(
            explore,
            by_rbp,
            figures / "contrasts_encoders.png",
            "Encoder vs encoder (exploratory)",
            "Difference in test AUROC (dots: RBPs; bar: mean, 95 % t-interval)",
        )
    plot_leakage(per_rbp, leak, figures / "leakage.png")

    info = {
        "probes_finished": len(probes),
        "probes_expected": len(rbps) * len(feature_sets),
        "probes_converged": int(probes["converged"].sum()) if len(probes) else 0,
        "missing": [f"{r}/{f}" for r, f in missing],
        "bootstrap": dict(bootstrap),
    }
    (out / "summary.json").write_text(json.dumps(info, indent=2) + "\n")
    by_subset = None
    if subsets:
        subset_means, subset_contrasts = [], []
        for name, members in subsets.items():
            part = per_rbp[per_rbp["rbp"].isin(members)]
            for fs in present:
                values = part.loc[part["feature_set"] == fs, "auroc"]
                subset_means.append(
                    {
                        "subset": name,
                        "feature_set": fs,
                        "label": label(fs),
                        **t_interval(values, level),
                    }
                )
            table, _ = contrasts(part, draws, present, level)
            subset_contrasts.append(table.assign(subset=name))
        by_subset = (pd.DataFrame(subset_means), pd.concat(subset_contrasts, ignore_index=True))
        by_subset[0].to_csv(out / "auroc_mean_by_subset.csv", index=False)
        by_subset[1].to_csv(out / "contrasts_by_subset.csv", index=False)
    write_markdown(out, info, means, summary, leak, removed, fits, per_rbp, by_subset, title)
    return info


def _fmt(x: float, digits: int = 3) -> str:
    return "n/a" if x is None or (isinstance(x, float) and np.isnan(x)) else f"{x:.{digits}f}"


def _p(x: float) -> str:
    if x is None or np.isnan(x):
        return "n/a"
    return f"{x:.1e}" if x < 1e-3 else f"{x:.3f}"


def _subset_lines(by_subset: tuple[pd.DataFrame, pd.DataFrame]) -> list[str]:
    """Markdown: mean AUROC and the protocol contrasts within each set of RBPs."""
    means, table = by_subset
    names = list(dict.fromkeys(means["subset"]))
    lines = [
        "## Within each set of RBPs",
        "",
        "The same statistics within each set: a later set is an independent replication.",
        "",
        "| feature set | " + " | ".join(f"{n}: mean (95 % t-interval)" for n in names) + " |",
        "|---|" + "---|" * len(names),
    ]
    for fs in dict.fromkeys(means["feature_set"]):
        cells = []
        for n in names:
            r = means[(means["subset"] == n) & (means["feature_set"] == fs)].iloc[0]
            cells.append(f"{_fmt(r['mean'])} ({_fmt(r['t_low'])}–{_fmt(r['t_high'])}), n={r['n']}")
        lines.append(f"| {label(fs)} | " + " | ".join(cells) + " |")
    lines += [
        "",
        "| family | a − b | " + " | ".join(f"{n}: mean (95 % t), Holm p" for n in names) + " |",
        "|---|---|" + "---|" * len(names),
    ]
    protocol = table[~table["family"].str.contains("exploratory")]
    for (family, a, b), rows in protocol.groupby(["family", "a", "b"], sort=False):
        cells = []
        for n in names:
            r = rows[rows["subset"] == n]
            if not len(r):
                cells.append("n/a")
                continue
            r = r.iloc[0]
            cells.append(
                f"{_fmt(r['mean'], 4)} ({_fmt(r['t_low'], 4)} to {_fmt(r['t_high'], 4)}), "
                f"{_p(r['holm_p'])}"
            )
        lines.append(f"| {family} | {label(a)} − {label(b)} | " + " | ".join(cells) + " |")
    return [*lines, ""]


def write_markdown(
    out: Path,
    info: Mapping[str, Any],
    means: pd.DataFrame,
    summary: pd.DataFrame,
    leak: pd.DataFrame,
    removed: pd.DataFrame,
    fits: pd.DataFrame,
    per_rbp: pd.DataFrame,
    by_subset: tuple[pd.DataFrame, pd.DataFrame] | None = None,
    title: str = "Linear probing of frozen encoders on HepG2 eCLIP: results",
) -> None:
    """``report.md``: the tables of step 5 in words and numbers (figures linked)."""
    lines = [
        f"# {title}",
        "",
        (
            f"Probes finished: {info['probes_finished']} of {info['probes_expected']}; converged: "
            f"{info['probes_converged']}. Missing: {', '.join(info['missing']) or 'none'}."
        ),
        "",
        (
            "Test AUROC per probe; 95 % CIs per RBP from "
            f"{info['bootstrap']['resamples']} resamples of whole test genes (seed "
            f"[{info['bootstrap']['seed']}, CRC-32 of the RBP's name], shared by an RBP's feature "
            "sets, so the same RBP gets the same draws in every summary). Across RBPs: "
            "mean with a t-interval (df = RBPs - 1)."
        ),
        "",
        "## Mean test AUROC over RBPs",
        "",
        "![](figures/auroc_by_feature_set.png)",
        "",
        "| feature set | RBPs | mean | 95 % t-interval | SD | median | min | max |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for _, r in means.iterrows():
        lines.append(
            f"| {r['label']} | {r['n']} | {_fmt(r['mean'])} | {_fmt(r['t_low'])}–"
            f"{_fmt(r['t_high'])} | {_fmt(r['sd'])} | {_fmt(r['median'])} | {_fmt(r['min'])} | "
            f"{_fmt(r['max'])} |"
        )
    lines += [
        "",
        "Per RBP (with bootstrap CIs): `auroc_per_rbp.csv`.",
        "",
        "![](figures/auroc_heatmap.png)",
        "",
        "## Paired contrasts",
        "",
        (
            "Difference a − b in test AUROC over RBPs. p: paired t-test; Holm within each "
            "family; Wilcoxon signed-rank as a check. 'RBPs' counts a > b / a < b; 'CI' counts "
            "RBPs whose gene-bootstrap CI of the difference excludes 0 on each side."
        ),
        "",
        "![](figures/contrasts.png)",
        "",
        "| family | a − b | mean | 95 % t-interval | p | Holm p | Wilcoxon p | RBPs | CI |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    for _, r in summary.iterrows():
        lines.append(
            f"| {r['family']} | {r['a_label']} − {r['b_label']} | {_fmt(r['mean'], 4)} | "
            f"{_fmt(r['t_low'], 4)} to {_fmt(r['t_high'], 4)} | {_p(r['t_p'])} | "
            f"{_p(r['holm_p'])} | {_p(r['wilcoxon_p'])} | {r['rbps_a_better']}/"
            f"{r['rbps_b_better']} | {r['rbps_ci_favours_a']}/{r['rbps_ci_favours_b']} |"
        )
    lines += [
        "",
        "![](figures/contrasts_encoders.png)",
        "",
        *(_subset_lines(by_subset) if by_subset is not None else []),
        "## Leakage sensitivity",
        "",
        (
            "Test AUROC recomputed without the test windows within 201 nt of a train window "
            "of the same RBP on the same strand (they share genomic sequence through "
            "overlapping genes)."
        ),
        "",
        "![](figures/leakage.png)",
        "",
        (
            "| feature set | mean change (clean − full) | 95 % t-interval | mean clean AUROC | "
            "RBPs lower when clean |"
        ),
        "|---|---|---|---|---|",
    ]
    for _, r in leak.iterrows():
        lines.append(
            f"| {r['label']} | {_fmt(r['mean'], 4)} | {_fmt(r['t_low'], 4)} to "
            f"{_fmt(r['t_high'], 4)} | {_fmt(r['mean_clean_auroc'])} | "
            f"{r['rbps_lower_when_clean']}/{r['n']} |"
        )
    has_step1 = "step1_shared_sequence" in removed
    lines += [
        "",
        "| RBP | test windows | removed | removed positives | share |"
        + (" step 1 count |" if has_step1 else ""),
        "|---|---|---|---|---|" + ("---|" if has_step1 else ""),
    ]
    for _, r in removed.iterrows():
        extra = (
            f" {int(r['step1_shared_sequence'])} |"
            if has_step1 and not pd.isna(r["step1_shared_sequence"])
            else ""
        )
        lines.append(
            f"| {r['rbp']} | {r['test_windows']} | {r['removed_windows']} | "
            f"{r['removed_positives']} | {r['removed_share']:.2%} |{extra}"
        )
    lines += [
        "",
        "## Fits",
        "",
        (
            "| feature set | probes | converged | refit | C extended | C at limit | C min | "
            "C median | C max | most iterations | all fits | fits not converged | "
            "mean train AUROC | mean val AUROC | CPU minutes |"
        ),
        "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for fs, r in fits.iterrows():
        lines.append(
            f"| {label(fs)} | {r['probes']:.0f} | {r['converged']:.0f} | {r['refit']:.0f} | "
            f"{r['C_extended']:.0f} | {r['C_at_limit']:.0f} | {r['C_min']:g} | "
            f"{r['C_median']:g} | {r['C_max']:g} | {r['max_iter_used']:.0f} | "
            f"{r['sweep_fits']:.0f} | {r['sweep_not_converged']:.0f} | "
            f"{_fmt(r['mean_train_auroc'])} | "
            f"{_fmt(r['mean_val_auroc'])} | {r['minutes']:.1f} |"
        )
    lines += [
        "",
        (
            "Tables: `probes.csv`, `auroc_per_rbp.csv`, `auroc_mean.csv`, `contrasts.csv`, "
            "`contrasts_per_rbp.csv`, `leakage.csv`, `leakage_removed_windows.csv`, "
            "`fits.csv`."
        ),
        "",
    ]
    (out / "report.md").write_text("\n".join(lines))
