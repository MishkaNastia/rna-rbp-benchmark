"""Figures of the failure-mode analysis (static PNG and PDF; every figure has its CSV table).

Colours follow the reference palette of the repository's earlier figures: categorical slots
1-3 (blue, orange, aqua) for the compared runs in fixed order, gray for a reference run,
a diverging blue-gray-red scale centred on chance (0.5) for AUROC and concordance, and a
one-hue blue ramp for rates. Ink, gridlines and axes use the palette's text and chrome tokens.
"""

from __future__ import annotations

import functools
import textwrap
from collections.abc import Callable, Sequence
from pathlib import Path
from typing import Any, TypeVar

import matplotlib
import numpy as np
import pandas as pd
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LinearSegmentedColormap, Normalize, TwoSlopeNorm
from matplotlib.figure import Figure

INK, MUTED, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
SERIES = ("#257de0", "#f47230", "#00b894")  # categorical slots 1-3 (validated all-pairs)
REFERENCE = "#8f8f8f"  # a run shown for context, not compared
CLASS_COLORS = {"positive": "#257de0", "negative": "#f47230"}
DIVERGING = LinearSegmentedColormap.from_list("chance", ["#ec4647", "#efefef", "#257de0"])
SEQUENTIAL = LinearSegmentedColormap.from_list(
    "rate", ["#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"]
)
# Applied per figure (matplotlib.rc_context), so importing this module changes no global state:
# figures are plain Figure objects drawn by the Agg and PDF canvases, never pyplot windows.
STYLE = {
    "font.family": "sans-serif",
    "font.size": 8,
    "axes.edgecolor": AXIS,
    "axes.labelcolor": MUTED,
    "axes.titlecolor": INK,
    "xtick.color": MUTED,
    "ytick.color": MUTED,
    "text.color": INK,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "legend.frameon": False,
}
_F = TypeVar("_F", bound=Callable[..., Any])


def _styled(function: _F) -> _F:
    """Draw ``function``'s figure under :data:`STYLE`."""

    @functools.wraps(function)
    def wrapper(*args: Any, **kwargs: Any) -> Any:
        with matplotlib.rc_context(STYLE):
            return function(*args, **kwargs)

    return wrapper  # type: ignore[return-value]


def _subplots(
    *args: Any,
    figsize: tuple[float, float] | None = None,
    layout: str | None = None,
    **kwargs: Any,
) -> Any:
    """``pyplot.subplots`` without pyplot: a new :class:`Figure` and its axes."""
    fig = Figure(figsize=figsize, layout=layout)
    return fig, fig.subplots(*args, **kwargs)


def _pct(confidence: float) -> str:
    """``0.95`` as ``95 %`` (figure notes follow ``baseline.confidence``)."""
    return f"{confidence * 100:g} %"


def _finish(fig: Figure, note: str | None = None) -> None:
    """Fix the layout and put ``note`` under everything drawn (axes, tick labels, colorbars).

    A layout engine (constrained layout) is run once and switched off, so the measured
    positions are the saved ones; ``tight_layout`` must be applied before. The note is placed
    by measuring the drawn extent, so it never overlaps rotated tick labels; ``_save`` crops
    with ``bbox_inches="tight"`` and keeps it.
    """
    canvas = FigureCanvasAgg(fig)  # attaches itself to the figure
    engine = fig.get_layout_engine()
    if engine is not None:
        engine.execute(fig)
        fig.set_layout_engine("none")
    if not note:
        return
    renderer = canvas.get_renderer()
    boxes = [ax.get_tightbbox(renderer) for ax in fig.axes if ax.get_visible() and ax.axison]
    bottom = min((box.y0 for box in boxes if box is not None), default=0.0)
    gap = 4 / 72  # inches between the lowest drawn element and the note
    y = bottom / fig.bbox.height - gap / fig.get_figheight()
    fig.text(0.01, y, note, color=MUTED, fontsize=6, va="top")


def _save(fig: Figure, out: Path, name: str) -> list[Path]:
    """Write ``name``.png (200 dpi) and ``name``.pdf."""
    out.mkdir(parents=True, exist_ok=True)
    paths = [out / f"{name}.png", out / f"{name}.pdf"]
    fig.savefig(paths[0], dpi=200, bbox_inches="tight")
    fig.savefig(paths[1], bbox_inches="tight")
    return paths


def run_colors(runs: Sequence[str], reference: Sequence[str]) -> dict[str, str]:
    """Fixed colours: the compared runs take slots 1-3 in order, reference runs are gray."""
    colors, slot = {}, 0
    for run in runs:
        if run in reference:
            colors[run] = REFERENCE
        else:
            colors[run] = SERIES[slot % len(SERIES)]
            slot += 1
    return colors


def _experiment_label(rbp: str, cell_line: str) -> str:
    return f"{rbp} ({cell_line})"


@_styled
def heatmap(
    metrics: pd.DataFrame,
    intervals: pd.DataFrame,
    metric: str,
    runs: Sequence[str],
    labels: dict[str, str],
    out: Path,
    name: str,
    fdr: float,
    diverging: bool,
    title: str,
    scale_label: str | None = None,
) -> list[Path]:
    """Experiments x runs, one panel per cell line; a dot marks BH q < ``fdr`` (if tested).

    Rows are sorted by the mean of ``metric`` over ``runs`` (highest first); ``scale_label``
    names the colour scale (default: the metric).
    """
    wide = metrics.pivot_table(index=["cell_line", "rbp"], columns="run", values=metric)[list(runs)]
    q = None
    tested = intervals[(intervals["metric"] == metric) & intervals["q"].notna()]
    if len(tested):
        q = tested.pivot_table(index=["cell_line", "rbp"], columns="run", values="q")[list(runs)]
    cell_lines = sorted(wide.index.get_level_values(0).unique())
    heights = [int((wide.index.get_level_values(0) == c).sum()) for c in cell_lines]
    fig, axes = _subplots(
        1,
        len(cell_lines),
        figsize=(2.6 + 0.55 * len(runs) * len(cell_lines), 0.12 * max(heights) + 1.6),
        layout="constrained",
        squeeze=False,
    )
    if diverging:
        spread = float(np.nanmax(np.abs(wide.to_numpy() - 0.5)))
        spread = max(spread, 0.05)
        norm, cmap = TwoSlopeNorm(0.5, 0.5 - spread, 0.5 + spread), DIVERGING
    else:
        norm, cmap = Normalize(0, 1), SEQUENTIAL
    image = None
    for ax, cell_line in zip(axes[0], cell_lines, strict=True):
        part = wide.loc[cell_line]
        part = part.loc[part.mean(axis=1).sort_values(ascending=False).index]
        image = ax.imshow(
            part.to_numpy(), aspect="auto", cmap=cmap, norm=norm, interpolation="nearest"
        )
        ax.set_xticks(range(len(runs)), [labels.get(r, r) for r in runs], rotation=45, ha="right")
        ax.set_yticks(range(len(part)), part.index, fontsize=5)
        ax.tick_params(length=0)
        ax.set_title(f"{cell_line} ({len(part)} RBPs)", fontsize=8)
        for spine in ax.spines.values():
            spine.set_visible(False)
        if q is not None:
            qq = q.loc[cell_line].reindex(part.index).to_numpy()
            rows, cols = np.nonzero(qq < fdr)
            ax.scatter(cols, rows, s=2, color=INK, linewidths=0)
    cbar = fig.colorbar(image, ax=axes[0].tolist(), shrink=0.4, pad=0.02)
    cbar.outline.set_visible(False)
    cbar.ax.tick_params(colors=MUTED, length=0)
    cbar.set_label(scale_label or metric.replace("_", " "), color=MUTED, fontsize=7)
    fig.suptitle(title, x=0.01, ha="left", fontsize=9)
    _finish(fig, f"dot: BH q < {fdr} against 0.5" if q is not None else None)
    return _save(fig, out, name)


@_styled
def forest(
    intervals: pd.DataFrame,
    metric: str,
    runs: Sequence[str],
    labels: dict[str, str],
    colors: dict[str, str],
    out: Path,
    name: str,
    fdr: float,
    null: float = 0.5,
    confidence: float = 0.95,
) -> list[Path]:
    """Per experiment estimate and interval, one column per run (one x scale); filled: BH q <
    ``fdr``."""
    part = intervals[(intervals["metric"] == metric) & intervals["run"].isin(runs)]
    order = part.groupby(["rbp", "cell_line"])["estimate"].mean().sort_values(ascending=True).index
    position = {key: k for k, key in enumerate(order)}
    fig, axes = _subplots(
        1,
        len(runs),
        figsize=(2.0 * len(runs) + 1.5, 0.075 * len(order) + 1.5),
        sharex=True,
        sharey=True,
        squeeze=False,
    )
    for ax, run in zip(axes[0], runs, strict=True):
        mine = part[part["run"] == run]
        y = np.array(
            [position[(r, c)] for r, c in zip(mine["rbp"], mine["cell_line"], strict=True)]
        )
        ax.hlines(y, mine["low"], mine["high"], color=colors[run], linewidth=0.6, alpha=0.7)
        sig = (mine["q"] < fdr).to_numpy()
        ax.scatter(mine["estimate"][sig], y[sig], s=6, color=colors[run], linewidths=0, zorder=3)
        ax.scatter(
            mine["estimate"][~sig],
            y[~sig],
            s=6,
            facecolors="white",
            edgecolors=colors[run],
            linewidths=0.5,
            zorder=3,
        )
        ax.axvline(null, color=AXIS, linewidth=0.8, zorder=0)
        ax.set_title(labels.get(run, run), fontsize=8)
        ax.grid(axis="x", color=GRID, linewidth=0.5)
        ax.set_xlabel(metric.replace("_", " "))
    axes[0][0].set_yticks(range(len(order)), [_experiment_label(*k) for k in order], fontsize=4)
    axes[0][0].set_ylim(-1, len(order))
    fig.tight_layout()
    _finish(
        fig,
        f"filled: BH q < {fdr} against {null}; lines: {_pct(confidence)} gene-bootstrap interval",
    )
    return _save(fig, out, name)


@_styled
def score_distributions(
    histograms: pd.DataFrame, runs: Sequence[str], labels: dict[str, str], out: Path, name: str
) -> list[Path]:
    """Pooled densities of probability and margin, positives vs negatives, one column per run."""
    pooled = histograms.groupby(["run", "score", "class", "left", "right"], as_index=False)[
        "count"
    ].sum()
    fig, axes = _subplots(2, len(runs), figsize=(2.3 * len(runs), 4.2), squeeze=False)
    for col, run in enumerate(runs):
        for row, score in enumerate(("probability", "margin")):
            ax = axes[row][col]
            for cls, color in CLASS_COLORS.items():
                h = pooled[
                    (pooled["run"] == run) & (pooled["score"] == score) & (pooled["class"] == cls)
                ].sort_values("left")
                if h.empty:
                    continue
                width = (h["right"] - h["left"]).to_numpy()
                density = h["count"].to_numpy() / h["count"].sum() / width
                edges = np.r_[h["left"].to_numpy(), h["right"].iloc[-1]]  # last bin drawn too
                ax.stairs(density, edges, color=color, linewidth=1.2, label=cls)
            ax.set_xlabel(score)
            ax.grid(axis="y", color=GRID, linewidth=0.5)
            if row == 0:
                ax.set_title(labels.get(run, run), fontsize=8)
                if score == "probability":
                    ax.axvline(0.5, color=AXIS, linewidth=0.8)
            else:
                ax.axvline(0.0, color=AXIS, linewidth=0.8)
    axes[0][0].legend(fontsize=7)
    axes[0][0].set_ylabel("density")
    axes[1][0].set_ylabel("density")
    fig.tight_layout()
    _finish(fig, "margin: the end bins also hold the scores beyond the run's 0.1 and 99.9 % points")
    return _save(fig, out, name)


def ecdf_by_experiment(
    ecdf: pd.DataFrame,
    score: str,
    runs: Sequence[str],
    labels: dict[str, str],
    out: Path,
    name: str,
    per_page: int = 10,
) -> Path:
    """Multi-page PDF: per experiment (rows) and run (columns), the empirical CDF of ``score``
    for positives and negatives.

    Margin panels each span their own experiment's 1st to 99th percentile (runs and
    experiments sit on very different margin scales); probability panels span [0, 1], so that
    where the scores sit (calibration) stays visible. The vertical gap between the two curves
    at a score is the difference in the share of each class below it: no gap means no
    discrimination; the positive curve to the right means positives score higher.
    """
    out.mkdir(parents=True, exist_ok=True)
    path = out / f"{name}.pdf"
    data = ecdf[ecdf["score"] == score]
    keys = sorted(data[["rbp", "cell_line"]].drop_duplicates().itertuples(index=False))
    grouped = {key: part for key, part in data.groupby(["run", "rbp", "cell_line", "class"])}
    rule = 0.5 if score == "probability" else 0.0
    with matplotlib.rc_context(STYLE), PdfPages(path) as pdf:
        for first in range(0, len(keys), per_page):
            page = keys[first : first + per_page]
            fig, axes = _subplots(
                len(page),
                len(runs),
                figsize=(2.0 * len(runs), 1.1 * len(page) + 0.4),
                squeeze=False,
            )
            for i, (rbp, cell_line) in enumerate(page):
                for j, run in enumerate(runs):
                    ax = axes[i][j]
                    lows, highs = [], []
                    for cls, color in CLASS_COLORS.items():
                        part = grouped.get((run, rbp, cell_line, cls))
                        if part is None or part["value"].isna().all():
                            continue
                        part = part.sort_values("p")
                        ax.plot(part["value"], part["p"], color=color, linewidth=0.9)
                        lows.append(part.loc[part["p"] >= 0.01, "value"].iloc[0])
                        highs.append(part.loc[part["p"] <= 0.99, "value"].iloc[-1])
                    if score == "probability":
                        ax.set_xlim(0.0, 1.0)
                    elif lows and max(highs) > min(lows):
                        pad = 0.05 * (max(highs) - min(lows))
                        ax.set_xlim(min(lows) - pad, max(highs) + pad)
                    ax.axvline(rule, color=AXIS, linewidth=0.6, zorder=0)
                    ax.set_ylim(0, 1)
                    ax.set_yticks([0, 1])
                    ax.tick_params(labelsize=5)
                    if i == 0:
                        ax.set_title(labels.get(run, run), fontsize=7)
                    if j == 0:
                        ax.set_ylabel(
                            _experiment_label(rbp, cell_line),
                            fontsize=6,
                            rotation=0,
                            ha="right",
                            va="center",
                        )
            height = fig.get_figheight()
            fig.tight_layout(rect=(0, 0.25 / height, 1, 1))  # 0.25 in kept free for the note
            fig.text(
                0.01,
                0.08 / height,
                f"empirical CDF of the {score}: blue positives, orange negatives; gray line: "
                "original rule",
                color=MUTED,
                fontsize=6,
            )
            pdf.savefig(fig)
    return path


@_styled
def confusion_matrices(
    metrics: pd.DataFrame, runs: Sequence[str], labels: dict[str, str], out: Path, name: str
) -> list[Path]:
    """Per run, all experiments summed: rows true class, columns predicted (original rule)."""
    fig, axes = _subplots(1, len(runs), figsize=(1.9 * len(runs), 2.2), squeeze=False)
    for k, (ax, run) in enumerate(zip(axes[0], runs, strict=True)):
        mine = metrics[metrics["run"] == run][["tn", "fp", "fn", "tp"]].sum()
        table = np.array([[mine["tn"], mine["fp"]], [mine["fn"], mine["tp"]]], dtype=float)
        rates = table / table.sum(axis=1, keepdims=True)
        ax.imshow(rates, cmap=SEQUENTIAL, vmin=0, vmax=1)
        for i in range(2):
            for j in range(2):
                ink = "#ffffff" if rates[i, j] > 0.55 else INK
                ax.text(
                    j,
                    i,
                    f"{rates[i, j]:.2f}\n{int(table[i, j]):,}",
                    ha="center",
                    va="center",
                    fontsize=6,
                    color=ink,
                )
        ax.set_xticks([0, 1], ["pred. 0", "pred. 1"])
        ax.set_yticks([0, 1], ["true 0", "true 1"] if k == 0 else ["", ""])
        ax.tick_params(length=0)
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.set_title(labels.get(run, run), fontsize=7)
    fig.tight_layout()
    _finish(fig, "share of the true class (rows sum to 1) and count; 0: negative, 1: positive")
    return _save(fig, out, name)


@_styled
def concordance_levels(
    summary: pd.DataFrame,
    levels: Sequence[str],
    runs: Sequence[str],
    labels: dict[str, str],
    colors: dict[str, str],
    out: Path,
    name: str,
    confidence: float = 0.95,
) -> list[Path]:
    """Mean over RBPs of the concordance at each level, per run, with the t interval over RBPs
    (the interval of the RBP-level tests; none with too few RBPs)."""
    fig, ax = _subplots(figsize=(1.1 * len(levels) + 1.5, 3.0))
    width = 0.8 / max(len(runs), 1)
    for k, run in enumerate(runs):
        rows = summary[
            (summary["kind"] == "run") & (summary["name"] == run) & (summary["group"] == "all")
        ].set_index("metric")
        x = np.arange(len(levels)) - 0.4 + width * (k + 0.5)
        values = [rows.loc[f"concordance_{lv}"] for lv in levels]
        mean = np.array([v["mean"] for v in values])
        low = np.array([v["rbps_low"] for v in values], float)
        high = np.array([v["rbps_high"] for v in values], float)
        ax.errorbar(
            x,
            mean,
            yerr=[mean - low, high - mean],
            fmt="o",
            color=colors[run],
            markersize=4,
            elinewidth=1,
            capsize=0,
            label=labels.get(run, run),
        )
    ax.axhline(0.5, color=AXIS, linewidth=0.8, zorder=0)
    ax.set_xticks(range(len(levels)), [lv.replace("_", " x ") for lv in levels])
    ax.set_ylabel("concordance (mean over RBPs)")
    ax.grid(axis="y", color=GRID, linewidth=0.5)
    ax.legend(fontsize=6, loc="best")
    fig.tight_layout()
    _finish(fig, f"bars: {_pct(confidence)} t interval over RBPs (each RBP once)")
    return _save(fig, out, name)


@_styled
def error_decomposition(
    metrics: pd.DataFrame,
    runs: Sequence[str],
    labels: dict[str, str],
    colors: dict[str, str],
    out: Path,
    name: str,
) -> list[Path]:
    """Per experiment, threshold location (fraction predicted positive) against balanced
    accuracy, one panel per run.

    With as many positives as negatives, TPR = BA + (f - 1/2) and TNR = BA - (f - 1/2): left of
    f = 0.5 the errors are mostly false negatives, right of it mostly false positives, whatever
    the ranking; height above 0.5 is discrimination at the original rule.
    """
    fig, axes = _subplots(
        1, len(runs), figsize=(2.3 * len(runs), 2.5), sharex=True, sharey=True, squeeze=False
    )
    for ax, run in zip(axes[0], runs, strict=True):
        mine = metrics[metrics["run"] == run]
        ax.scatter(
            mine["predicted_positive"],
            mine["balanced_accuracy"],
            s=8,
            color=colors[run],
            alpha=0.8,
            linewidths=0,
        )
        ax.axvline(0.5, color=AXIS, linewidth=0.8, zorder=0)
        ax.axhline(0.5, color=AXIS, linewidth=0.8, zorder=0)
        left = int((mine["predicted_positive"] < 0.5).sum())
        ax.set_xlim(0, 1)
        ax.set_xlabel("fraction predicted positive (f)")
        ax.set_title(f"{labels.get(run, run)}\nf < 0.5 in {left}/{len(mine)}", fontsize=7)
        ax.grid(color=GRID, linewidth=0.5)
    axes[0][0].set_ylabel("balanced accuracy")
    fig.tight_layout()
    _finish(
        fig,
        "left of f = 0.5 most errors are false negatives, right of it false positives "
        "(TPR = BA + f - 1/2, TNR = BA - f + 1/2)",
    )
    return _save(fig, out, name)


@_styled
def feature_panels(
    summary: pd.DataFrame,
    metric: str,
    runs: Sequence[str],
    labels: dict[str, str],
    colors: dict[str, str],
    out: Path,
    name: str,
    min_rbps: int = 2,
    confidence: float = 0.95,
) -> list[Path]:
    """One panel per feature: the mean over RBPs of ``metric`` per stratum and run, with the
    RBP interval (t over RBPs).

    A stratum is drawn for a run only if at least ``min_rbps`` RBPs have the metric there
    (strata holding nearly one class have it in a few RBPs only); strata drawn for no run are
    left out of the panel. All strata and their RBP counts: ``strata_summary.csv``.
    """
    part = summary[(summary["metric"] == metric) & summary["run"].isin(runs)]
    part = part[(part["rbps"] >= min_rbps) & part["mean"].notna()]
    features = list(dict.fromkeys(part["feature"]))
    if not features:
        return []
    cols = 3
    rows = int(np.ceil(len(features) / cols))
    fig, axes = _subplots(rows, cols, figsize=(3.3 * cols, 2.3 * rows), squeeze=False)
    width = 0.8 / max(len(runs), 1)
    for i, feature in enumerate(features):
        ax = axes[i // cols][i % cols]
        mine = part[part["feature"] == feature]
        strata = mine.drop_duplicates("stratum").sort_values("order")["stratum"].tolist()
        for k, run in enumerate(runs):
            rows_run = mine[mine["run"] == run].set_index("stratum").reindex(strata)
            x = np.arange(len(strata)) - 0.4 + width * (k + 0.5)
            mean = rows_run["mean"].to_numpy(float)
            low = rows_run["rbps_low"].to_numpy(float)
            high = rows_run["rbps_high"].to_numpy(float)
            ax.errorbar(
                x,
                mean,
                yerr=[mean - low, high - mean],
                fmt="o",
                color=colors[run],
                markersize=3,
                elinewidth=0.8,
                capsize=0,
                label=labels.get(run, run),
            )
        if metric in ("auroc", "concordance_cell"):
            ax.axhline(0.5, color=AXIS, linewidth=0.8, zorder=0)
        ax.set_xticks(range(len(strata)), strata, rotation=30, ha="right", fontsize=6)
        ax.set_title(feature.replace("_", " "), fontsize=7)
        ax.grid(axis="y", color=GRID, linewidth=0.5)
    for j in range(len(features), rows * cols):
        axes[j // cols][j % cols].axis("off")
    axes[0][0].set_ylabel(f"{metric.replace('_', ' ')} (mean over RBPs)")
    entries: dict[str, Any] = {}  # every run drawn in any panel, in the order of ``runs``
    for ax in axes.flat:
        for handle, label in zip(*ax.get_legend_handles_labels(), strict=True):
            entries.setdefault(label, handle)
    names = [labels.get(r, r) for r in runs if labels.get(r, r) in entries]
    handles = [entries[n] for n in names]
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.3 / fig.get_figheight()))  # 0.3 in for the legend
    fig.legend(
        handles,
        names,
        loc="upper center",
        ncol=len(names),
        fontsize=7,
        bbox_to_anchor=(0.5, 1.0),
    )
    _finish(
        fig,
        f"mean over RBPs (each RBP once) with the {_pct(confidence)} t interval over RBPs; "
        f"strata with the metric in fewer than {min_rbps} RBPs are not drawn",
    )
    return _save(fig, out, name)


@_styled
def class_changes(
    categories: pd.DataFrame,
    comparisons: Sequence[str],
    labels: dict[str, str],
    out: Path,
    name: str,
    fdr: float = 0.05,
) -> list[Path]:
    """Per experiment, change in TPR against change in TNR between two runs (one scale).

    Points on the line dTPR = -dTNR keep the balanced accuracy: the same ranking cut at another
    score (threshold or calibration shift). Colour: AUROC significantly up (blue), down (red),
    not significantly changed (gray).
    """
    fig, axes = _subplots(1, len(comparisons), figsize=(2.8 * len(comparisons), 2.8), squeeze=False)
    shown = categories[categories["comparison"].isin(comparisons)]
    lim = float(np.nanmax(np.abs(shown[["delta_tnr", "delta_tpr"]].to_numpy()))) * 1.05 or 1
    for ax, comparison in zip(axes[0], comparisons, strict=True):
        mine = categories[categories["comparison"] == comparison]
        color = np.select(
            [mine["ranking_change"] == "better", mine["ranking_change"] == "worse"],
            ["#257de0", "#ec4647"],
            "#b5b5b5",
        )
        ax.scatter(mine["delta_tnr"], mine["delta_tpr"], s=9, c=color, linewidths=0, alpha=0.9)
        ax.plot([-lim, lim], [lim, -lim], color=AXIS, linewidth=0.8, zorder=0)
        ax.axhline(0, color=GRID, linewidth=0.6, zorder=0)
        ax.axvline(0, color=GRID, linewidth=0.6, zorder=0)
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        a, b = comparison.split(" - ")
        ax.set_title(f"{labels.get(a, a)}\nminus {labels.get(b, b)}", fontsize=7)
        ax.set_xlabel("change in specificity (TNR)")
    axes[0][0].set_ylabel("change in sensitivity (TPR)")
    fig.tight_layout()
    _finish(
        fig,
        f"blue: AUROC up, red: down (BH q < {fdr}), gray: no significant "
        "change; line: balanced accuracy unchanged",
    )
    return _save(fig, out, name)


@_styled
def pair_deltas(
    pairs: pd.DataFrame,
    runs: Sequence[str],
    labels: dict[str, str],
    colors: dict[str, str],
    out: Path,
    name: str,
) -> list[Path]:
    """Margin of the positive minus margin of the negative over the two-site cells, divided by
    the SD of the run's margins in the experiment (runs have different margin scales)."""
    fig, axes = _subplots(1, len(runs), figsize=(2.2 * len(runs), 2.2), squeeze=False)
    for ax, run in zip(axes[0], runs, strict=True):
        d = pairs.loc[pairs["run"] == run, "delta_std"].to_numpy(float)
        d = d[np.isfinite(d)]
        if not len(d):
            continue
        lo, hi = np.quantile(d, [0.005, 0.995])
        ax.hist(np.clip(d, lo, hi), bins=60, color=colors[run], alpha=0.85)
        ax.axvline(0, color=INK, linewidth=0.8)
        ax.text(
            0.03,
            0.95,
            f"> 0: {np.mean(d > 0):.3f}\n= 0: {np.mean(d == 0):.3f}",
            transform=ax.transAxes,
            va="top",
            fontsize=6,
            color=MUTED,
        )
        ax.set_title(labels.get(run, run), fontsize=7)
        ax.set_xlabel("margin difference / SD")
        ax.set_yticks([])
    fig.tight_layout()
    _finish(
        fig,
        "per two-site cell: margin of the positive minus margin of the negative, divided by the "
        "SD of the run's margins in the experiment; values beyond the 0.5th and 99.5th "
        "percentiles are counted in the edge bins",
    )
    return _save(fig, out, name)


@_styled
def length_trend(
    summary: pd.DataFrame,
    runs: Sequence[str],
    lengths: Sequence[int],
    out: Path,
    name: str,
    confidence: float = 0.95,
) -> list[Path]:
    """Mean over RBPs of AUROC and within-cell concordance against the window length."""
    fig, ax = _subplots(figsize=(3.8, 2.6))
    for metric, color, text in (
        ("auroc", SERIES[0], "AUROC"),
        ("concordance_cell", SERIES[1], "within-cell concordance"),
    ):
        rows = (
            summary[
                (summary["kind"] == "run")
                & (summary["metric"] == metric)
                & (summary["group"] == "all")
            ]
            .set_index("name")
            .reindex(runs)
        )
        mean = rows["mean"].to_numpy()
        ax.fill_between(
            lengths, rows["fixed_low"], rows["fixed_high"], color=color, alpha=0.15, linewidth=0
        )
        ax.plot(lengths, mean, color=color, linewidth=2, marker="o", markersize=4, label=text)
    ax.axhline(0.5, color=AXIS, linewidth=0.8, zorder=0)
    ax.set_xticks(lengths, [str(L) for L in lengths])
    ax.set_xlabel("window length (nt)")
    ax.set_ylabel("mean over RBPs")
    ax.grid(axis="y", color=GRID, linewidth=0.5)
    ax.legend(fontsize=6, loc="upper left")
    fig.tight_layout()
    _finish(fig, f"bands: {_pct(confidence)} interval over the same RBPs (gene bootstrap)")
    return _save(fig, out, name)


@_styled
def pooled_strata(
    table: pd.DataFrame,
    metric: str,
    runs: Sequence[str],
    labels: dict[str, str],
    colors: dict[str, str],
    out: Path,
    name: str,
    xlabel: str,
    null: float | None = None,
    confidence: float = 0.95,
) -> list[Path]:
    """One row of points per feature stratum: ``metric`` pooled over experiments per run, with
    its RBP-bootstrap interval (``<metric>_low``/``_high``); strata in feature order."""
    part = table[table["run"].isin(runs) & table[metric].notna()]
    if part.empty:
        return []
    keys = part.drop_duplicates(["feature", "stratum"]).sort_values(["feature", "order"])
    rows = [(f, s) for f, s in zip(keys["feature"], keys["stratum"], strict=True)]
    height = 0.9 + 0.22 * len(rows)
    fig, ax = _subplots(figsize=(5.6, height))
    offsets = np.linspace(-0.3, 0.3, max(len(runs), 1)) if len(runs) > 1 else np.zeros(1)
    position = {key: len(rows) - 1 - i for i, key in enumerate(rows)}
    for k, run in enumerate(runs):
        mine = part[part["run"] == run]
        y = np.array(
            [position[(f, s)] for f, s in zip(mine["feature"], mine["stratum"], strict=True)]
        )
        x = mine[metric].to_numpy(float)
        low = mine[f"{metric}_low"].to_numpy(float)
        high = mine[f"{metric}_high"].to_numpy(float)
        ax.errorbar(
            x,
            y + offsets[k] * 0.8,
            xerr=[x - low, high - x],
            fmt="o",
            ms=3,
            lw=1,
            color=colors[run],
            label=labels.get(run, run),
        )
    if null is not None:
        ax.axvline(null, color=AXIS, lw=0.8, zorder=0)
    ax.set_yticks(
        [position[key] for key in rows],
        [f"{f.replace('_', ' ')}: {s}" for f, s in rows],
    )
    ax.set_ylim(-0.8, len(rows) - 0.2)
    ax.set_xlabel(xlabel)
    ax.grid(axis="x", color=GRID, lw=0.6)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=len(runs), fontsize=7)
    fig.tight_layout()
    _finish(
        fig,
        "pooled over experiments (site pairs within each experiment only); "
        f"{_pct(confidence)} interval: bootstrap over RBPs",
    )
    return _save(fig, out, name)


@_styled
def continuous_forest(
    summary: pd.DataFrame,
    statistics: Sequence[str],
    runs: Sequence[str],
    labels: dict[str, str],
    colors: dict[str, str],
    out: Path,
    name: str,
    titles: dict[str, str],
    confidence: float = 0.95,
) -> list[Path]:
    """One panel per statistic: the mean over RBPs per feature and run with the t interval
    over RBPs; the null value as a vertical line."""
    part = summary[summary["run"].isin(runs) & summary["statistic"].isin(statistics)]
    part = part[part["mean"].notna()]
    if part.empty:
        return []
    features = list(dict.fromkeys(part["feature"]))
    panels = [s for s in statistics if s in set(part["statistic"])]
    fig, axes = _subplots(
        1, len(panels), figsize=(2.6 * len(panels) + 1.6, 0.6 + 0.28 * len(features)), squeeze=False
    )
    offsets = np.linspace(-0.25, 0.25, max(len(runs), 1)) if len(runs) > 1 else np.zeros(1)
    for p, stat in enumerate(panels):
        ax = axes[0][p]
        mine = part[part["statistic"] == stat]
        for k, run in enumerate(runs):
            rows = mine[mine["run"] == run].set_index("feature").reindex(features)
            y = np.arange(len(features))[::-1] + offsets[k]
            x = rows["mean"].to_numpy(float)
            low = rows["low"].to_numpy(float) if "low" in rows else np.full(len(x), np.nan)
            high = rows["high"].to_numpy(float) if "high" in rows else np.full(len(x), np.nan)
            ax.errorbar(
                x,
                y,
                xerr=[np.nan_to_num(x - low), np.nan_to_num(high - x)],
                fmt="o",
                ms=3,
                lw=1,
                color=colors[run],
                label=labels.get(run, run) if p == 0 else None,
            )
        null = float(mine["null"].iloc[0])
        ax.axvline(null, color=AXIS, lw=0.8, zorder=0)
        ax.set_title(titles.get(stat, stat), fontsize=8)
        ax.set_yticks(
            np.arange(len(features))[::-1],
            [f.replace("_", " ") for f in features] if p == 0 else [],
        )
        ax.grid(axis="x", color=GRID, lw=0.6)
    handles, names = axes[0][0].get_legend_handles_labels()
    fig.legend(handles, names, loc="upper center", ncol=len(runs), fontsize=7)
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.3 / (0.6 + 0.28 * len(features))))
    _finish(fig, f"mean over RBPs (each RBP once) with the {_pct(confidence)} t interval over RBPs")
    return _save(fig, out, name)


@_styled
def rbp_scatter(
    table: pd.DataFrame,
    x: str,
    y: str,
    runs: Sequence[str],
    labels: dict[str, str],
    colors: dict[str, str],
    out: Path,
    name: str,
    xlabel: str,
    ylabel: str,
    hline: float | None,
) -> list[Path]:
    """One panel per run: one point per RBP (``x`` against ``y``), Spearman rho in the title;
    filled points: the RBP's exact protein sequence is in the run's training set."""
    runs = [r for r in runs if r in set(table["run"])]
    if not runs:
        return []
    fig, axes = _subplots(1, len(runs), figsize=(2.4 * len(runs), 2.4), squeeze=False, sharey=True)
    for k, run in enumerate(runs):
        ax = axes[0][k]
        part = table[table["run"] == run]
        exact = part["exact_sequence"].astype(bool).to_numpy()
        xs, ys = part[x].to_numpy(float), part[y].to_numpy(float)
        ax.scatter(
            xs[~exact], ys[~exact], s=10, facecolors="none", edgecolors=colors[run], linewidths=0.8
        )
        ax.scatter(xs[exact], ys[exact], s=10, color=colors[run])
        ok = np.isfinite(xs) & np.isfinite(ys)
        title = labels.get(run, run)
        if ok.sum() >= 5 and np.ptp(xs[ok]) > 0:
            rho = pd.Series(xs[ok]).corr(pd.Series(ys[ok]), method="spearman")
            title += f"\nSpearman rho = {rho:.2f} ({int(ok.sum())} RBPs)"
        if hline is not None:
            ax.axhline(hline, color=AXIS, lw=0.8, zorder=0)
        ax.set_title(title, fontsize=8)
        # one label per panel, wrapped to the panel's width so neighbours never overlap
        ax.set_xlabel(textwrap.fill(xlabel, 30), fontsize=8)
        if k == 0:
            ax.set_ylabel(ylabel)
        ax.grid(color=GRID, lw=0.5)
    fig.tight_layout()
    _finish(fig, "one point per RBP; filled: exact protein sequence in the run's training set")
    return _save(fig, out, name)


# ---------------------------------------------------------------------------------------------
# P5 (pairs_combine)
# ---------------------------------------------------------------------------------------------


@_styled
def agreement_matrix(
    summary: pd.DataFrame,
    runs: Sequence[str],
    labels: dict[str, str],
    out: Path,
    name: str,
) -> list[Path]:
    """Runs x runs: kappa of the agreement on the pairs and the Spearman correlations of the
    pair score differences and of the cell-centred margins (means over RBPs), one panel each."""
    runs = list(runs)
    panels = [
        ("agreement", "kappa", "kappa on the pairs\n(0: independent errors)"),
        ("correlation", "pair_difference", "Spearman of the pair\nscore differences"),
        ("correlation", "cell_centred", "Spearman of the\ncell-centred margins"),
    ]
    panels = [
        p for p in panels if ((summary["kind"] == p[0]) & (summary["statistic"] == p[1])).any()
    ]
    if not panels:
        return []
    n = len(runs)
    fig, axes = _subplots(
        1, len(panels), figsize=(2.3 * len(panels) + 0.6, 0.4 * n + 1.4), squeeze=False
    )
    names = [labels.get(r, r) for r in runs]
    for ax, (kind, statistic, title) in zip(axes[0], panels, strict=True):
        part = summary[(summary["kind"] == kind) & (summary["statistic"] == statistic)]
        matrix = np.full((n, n), np.nan)
        for _, row in part.iterrows():
            if row["run_a"] in runs and row["run_b"] in runs:
                i, j = runs.index(row["run_a"]), runs.index(row["run_b"])
                matrix[i, j] = matrix[j, i] = row["mean"]
        spread = max(float(np.nanmax(np.abs(matrix))) if np.isfinite(matrix).any() else 0, 0.05)
        ax.imshow(
            matrix,
            cmap=DIVERGING,
            norm=TwoSlopeNorm(0.0, -spread, spread),
            interpolation="nearest",
        )
        for i in range(n):
            for j in range(n):
                if np.isfinite(matrix[i, j]):
                    ax.text(j, i, f"{matrix[i, j]:.2f}", ha="center", va="center", fontsize=6)
        ax.set_xticks(range(n), names, rotation=45, ha="right")
        ax.set_yticks(range(n), names if ax is axes[0][0] else [])
        ax.tick_params(length=0)
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.set_title(title, fontsize=8)
    fig.tight_layout()
    _finish(fig, "mean over RBPs (each RBP once: the mean of its cell lines)")
    return _save(fig, out, name)


@_styled
def category_bars(
    summary: pd.DataFrame,
    categories: Sequence[str],
    out: Path,
    name: str,
    confidence: float = 0.95,
) -> list[Path]:
    """Per category of the three encoders: the observed and the expected share of pairs
    (independent errors), and their difference with its interval over RBPs."""
    part = summary[summary["kind"] == "category"]
    if part.empty:
        return []
    get = {
        stat: part[part["statistic"] == stat].set_index("category").reindex(categories)
        for stat in ("observed", "expected", "excess")
    }
    fig, axes = _subplots(1, 2, figsize=(7.2, 2.6))
    y = np.arange(len(categories))[::-1]
    names = [c.replace("_", " ") for c in categories]
    ax = axes[0]
    ax.barh(y + 0.18, get["observed"]["mean"], height=0.36, color=SERIES[0], label="observed")
    ax.barh(y - 0.18, get["expected"]["mean"], height=0.36, color=REFERENCE, label="expected")
    ax.set_yticks(y, names)
    ax.set_xlabel("share of pairs")
    ax.grid(axis="x", color=GRID, lw=0.6)
    ax.legend(fontsize=7, loc="lower right")
    ax = axes[1]
    excess = get["excess"]
    x = excess["mean"].to_numpy(float)
    low = excess["low"].to_numpy(float) if "low" in excess else np.full(len(x), np.nan)
    high = excess["high"].to_numpy(float) if "high" in excess else np.full(len(x), np.nan)
    ax.errorbar(
        x,
        y,
        xerr=[np.nan_to_num(x - low), np.nan_to_num(high - x)],
        fmt="o",
        ms=3,
        lw=1,
        color=SERIES[0],
    )
    ax.axvline(0, color=AXIS, lw=0.8, zorder=0)
    ax.set_yticks(y, [])
    ax.set_xlabel("observed - expected")
    ax.grid(axis="x", color=GRID, lw=0.6)
    fig.tight_layout()
    _finish(
        fig,
        "means over RBPs; expected: errors independent at each encoder's accuracy in the "
        f"experiment; {_pct(confidence)} t interval over RBPs",
    )
    return _save(fig, out, name)


@_styled
def binned_lines(
    pooled: pd.DataFrame,
    runs: Sequence[str],
    labels: dict[str, str],
    colors: dict[str, str],
    out: Path,
    name: str,
    confidence: float = 0.95,
) -> list[Path]:
    """One panel per binned variable: the pooled within-experiment concordance per bin and run,
    with its RBP-bootstrap interval."""
    if pooled.empty or "concordance" not in pooled:
        return []
    variables = list(dict.fromkeys(pooled["binned"]))
    cols = min(4, len(variables))
    rows = int(np.ceil(len(variables) / cols))
    fig, axes = _subplots(rows, cols, figsize=(2.3 * cols, 2.0 * rows + 0.4), squeeze=False)
    offsets = np.linspace(-0.15, 0.15, len(runs)) if len(runs) > 1 else np.zeros(1)
    for k, variable in enumerate(variables):
        ax = axes[k // cols][k % cols]
        part = pooled[pooled["binned"] == variable]
        strata = part.drop_duplicates("order").sort_values("order")
        for j, run in enumerate(runs):
            sub = part[part["run"] == run].set_index("order").reindex(strata["order"])
            x = np.arange(len(strata)) + offsets[j]
            yv = sub["concordance"].to_numpy(float)
            lo, hi = sub["low"].to_numpy(float), sub["high"].to_numpy(float)
            ax.errorbar(
                x,
                yv,
                yerr=[np.nan_to_num(yv - lo), np.nan_to_num(hi - yv)],
                fmt="-o",
                ms=2.5,
                lw=0.9,
                color=colors.get(run, REFERENCE),
                label=labels.get(run, run) if k == 0 else None,
            )
        ax.axhline(0.5, color=AXIS, lw=0.8, zorder=0)
        ax.set_xticks(
            range(len(strata)), strata["stratum"].astype(str), rotation=45, ha="right", fontsize=6
        )
        ax.set_title(variable.replace("_", " "), fontsize=8)
        ax.grid(axis="y", color=GRID, lw=0.5)
        if k % cols == 0:
            ax.set_ylabel("within-cell concordance")
    for k in range(len(variables), rows * cols):
        axes[k // cols][k % cols].set_visible(False)
    handles, names = axes[0][0].get_legend_handles_labels()
    fig.legend(handles, names, loc="upper center", ncol=len(runs), fontsize=7)
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.35 / (2.0 * rows + 0.4)))
    _finish(
        fig,
        "pooled over experiments (pairs within a cell only); "
        f"{_pct(confidence)} interval: bootstrap over RBPs",
    )
    return _save(fig, out, name)


@_styled
def effect_forest(
    effects: pd.DataFrame, out: Path, name: str, confidence: float = 0.95
) -> list[Path]:
    """One panel per model: each term's log-odds per SD at every level of the model's factor
    (encoder or window length), with its cluster-robust interval."""
    if effects.empty:
        return []
    models = list(dict.fromkeys(effects["model"]))
    terms_max = max(effects[effects["model"] == mo]["term"].nunique() for mo in models)
    fig, axes = _subplots(
        1, len(models), figsize=(3.6 * len(models) + 1.2, 0.6 + 0.24 * terms_max), squeeze=False
    )
    for ax, model in zip(axes[0], models, strict=True):
        part = effects[effects["model"] == model]
        terms = list(dict.fromkeys(part["term"]))
        levels = list(dict.fromkeys(part["level"]))
        if len(levels) <= len(SERIES):
            palette = list(SERIES[: len(levels)])
        else:
            palette = [SEQUENTIAL(v) for v in np.linspace(0.25, 1.0, len(levels))]
        varies = part.groupby("term")["interaction"].any().reindex(terms).fillna(False)
        offsets = np.linspace(-0.3, 0.3, len(levels)) if len(levels) > 1 else np.zeros(1)
        position = dict(zip(terms, np.arange(len(terms))[::-1], strict=True))
        for j, level in enumerate(levels):
            mine = [t for t in terms if varies[t] or j == 0]
            sub = part[part["level"] == level].set_index("term").reindex(mine)
            yv = np.array([position[t] + (offsets[j] if varies[t] else 0.0) for t in mine])
            x = sub["estimate"].to_numpy(float)
            lo, hi = sub["low"].to_numpy(float), sub["high"].to_numpy(float)
            shared = ~varies.reindex(mine).to_numpy(bool)
            for keep, color, label in (
                (~shared, palette[j], str(level)),
                (shared, INK, "all levels (no interaction)" if j == 0 else None),
            ):
                if keep.any():
                    ax.errorbar(
                        x[keep],
                        yv[keep],
                        xerr=[np.nan_to_num((x - lo)[keep]), np.nan_to_num((hi - x)[keep])],
                        fmt="o",
                        ms=2.5,
                        lw=0.9,
                        color=color,
                        label=label,
                    )
        ax.axvline(0, color=AXIS, lw=0.8, zorder=0)
        ax.set_yticks(np.arange(len(terms))[::-1], [t.replace("_", " ") for t in terms], fontsize=6)
        ax.set_xlabel("log-odds of a correctly ranked pair per SD")
        ax.set_title(model, fontsize=8)
        ax.grid(axis="x", color=GRID, lw=0.6)
        handles, names = ax.get_legend_handles_labels()
        order = sorted(range(len(names)), key=lambda k: names[k].startswith("all levels"))
        ax.legend(
            [handles[k] for k in order],
            [names[k] for k in order],
            fontsize=6,
            loc="upper left",
            bbox_to_anchor=(1.0, 1.0),
        )
    fig.tight_layout()
    _finish(
        fig,
        f"main effect plus interaction at each level; {_pct(confidence)} two-way cluster-robust "
        "(gene, RBP) interval",
    )
    return _save(fig, out, name)


@_styled
def tree_panels(trees: Sequence[tuple[str, dict[str, Any]]], out: Path, name: str) -> list[Path]:
    """The shallow trees, one panel each (leaf colour: share of correctly ranked pairs)."""
    from sklearn.tree import plot_tree

    if not trees:
        return []
    fig = Figure(figsize=(11, 3.6 * len(trees)))
    FigureCanvasAgg(fig)
    axes = fig.subplots(len(trees), 1, squeeze=False)
    for ax, (level, tree) in zip(axes[:, 0], trees, strict=True):
        plot_tree(
            tree["tree"],
            feature_names=[n.replace("_", " ") for n in tree["names"]],
            class_names=["wrong", "right"],
            filled=True,
            impurity=False,
            proportion=True,
            rounded=True,
            fontsize=5,
            ax=ax,
        )
        ax.set_title(
            f"{level} (out-of-fold AUROC, folds by gene {tree['cv_auroc_gene']:.3f}, by RBP "
            f"{tree['cv_auroc_rbp']:.3f})",
            fontsize=8,
        )
    _finish(fig, "value: weighted share of wrong / right pairs in the node (a tie counts half)")
    return _save(fig, out, name)
