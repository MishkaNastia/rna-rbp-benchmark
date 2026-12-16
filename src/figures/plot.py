"""Plot stage: the tracked CSVs in ``figures/`` -> the PNGs.

Reads nothing else: no storage root, no checkpoint, no GPU. Every figure uses the one palette
and the one set of model names of :mod:`src.analysis.style`.
"""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src.analysis.style import (
    BASELINE_COLOR,
    FILL_ALPHA,
    LABEL_COLORS,
    MODEL_LABELS,
    MODEL_ORDER,
    PAPER_STYLE,
    TEXT,
    TEXT_2,
    dark,
    light,
    use_paper_style,
    use_style,
)

if TYPE_CHECKING:
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure
    from omegaconf import DictConfig

#: Model label (as the CSVs spell it) -> its colour; the one palette of src.analysis.style.
COLORS: dict[str, str] = LABEL_COLORS

#: Probing feature set -> the name every figure and table uses.
PROBE_LABELS: dict[str, str] = {
    "rna_fm_target": "RNA-FM",
    "rinalmo_mega_target": "RiNALMo-mega",
    "hydra_rna_target": "HydraRNA",
    "dnabert2_target": "DNABERT-2",
    "onehot": "one-hot",
}


def _read(cfg: DictConfig, name: str) -> pd.DataFrame:
    """Read one of the tracked CSVs of ``figures/``."""
    return pd.read_csv(Path(cfg.figures.dir) / name)


def _save(cfg: DictConfig, figure: Figure, name: str, data: pd.DataFrame | None = None) -> None:
    """Write ``<name>.png`` (and ``<name>.csv``, the exact values drawn) into ``figures.dir``.

    Parameters
    ----------
    cfg : omegaconf.DictConfig
        ``conf/figures.yaml``: ``figures.dir`` and ``figures.dpi``.
    figure : matplotlib.figure.Figure
        The figure; closed once written.
    name : str
        File stem, e.g. ``fig1a_coral_validation_accuracy``.
    data : pandas.DataFrame, optional
        The values the figure draws, one row per mark, written next to the PNG.
    """
    directory = Path(cfg.figures.dir)
    path = directory / f"{name}.png"
    figure.savefig(path, dpi=int(cfg.figures.dpi))
    plt.close(figure)
    if data is not None:
        data.to_csv(directory / f"{name}.csv", index=False)
    print(f"{path.name:<44} {path.stat().st_size // 1024:>5} KB")


def _paper_figure(cfg: DictConfig, width: float | None = None) -> tuple[Figure, Axes]:
    """One standalone axes in the paper style, ``figures.size`` unless ``width`` is given."""
    use_paper_style()
    size = cfg.figures.size
    figure, ax = plt.subplots(
        figsize=(float(width or size.width), float(size.height)), layout="constrained"
    )
    return figure, ax


def _bars(ax: Axes, labels: list[str], values: list[float], colors: list[str]) -> None:
    """Vertical bars with a thin darker outline and the value printed above each bar."""
    x = np.arange(len(labels))
    bars = ax.bar(
        x, values, width=0.62, color=colors, edgecolor=[dark(c) for c in colors], linewidth=0.6
    )
    ax.bar_label(bars, fmt="%.3f", fontsize=6, padding=1.5, color=TEXT_2)
    ax.set_xticks(x, labels)
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.55, len(labels) - 0.45)


def _color(label: str) -> str:
    """Colour of a model label."""
    return COLORS.get(label, BASELINE_COLOR)


#: CORAL validation metrics, as the CSV names them -> the axis label.
VALIDATION_METRICS: dict[str, str] = {"accuracy": "Accuracy", "f1": "F1", "mcc": "MCC"}


def plot_coral_validation(cfg: DictConfig) -> None:
    """Figure 1: validation metrics of the four retrained heads, and of the released checkpoint.

    One figure per metric for the four retrained heads (fold 256, each run at its epoch of best
    validation MCC), and one figure for the released checkpoint on its own fold (2161), which is
    never drawn on the same axes: the folds differ and that fold overlaps its training data. No
    error bars: each head is a single run, so there is no distribution to draw. The fold and
    overlap details go in the caption (``figures/CAPTIONS.md``).

    Parameters
    ----------
    cfg : omegaconf.DictConfig
        ``conf/figures.yaml``.
    """
    table = _read(cfg, "fig1_coral_validation.csv")
    table["epoch"] = table.epoch.astype("Int64")  # the released checkpoint has none
    columns = ["model", "fold", "split", "epoch", "metric", "value"]
    retrained = table[(table.panel == "A") & table.is_selected & (table.split == "validation")]
    models = [m for m in (MODEL_LABELS[k] for k in MODEL_ORDER) if m in set(retrained.model)]

    for metric, axis_label in VALIDATION_METRICS.items():
        rows = (
            retrained[retrained.metric == metric]
            .set_index("model")
            .loc[models]
            .reset_index()[columns]
        )
        figure, ax = _paper_figure(cfg)
        _bars(ax, models, rows.value.tolist(), [_color(m) for m in models])
        ax.set_ylim(0, 1)
        ax.set_ylabel(axis_label)
        _save(cfg, figure, f"fig1a_coral_validation_{metric}", rows)

    released = table[(table.panel == "B") & table.metric.isin(list(VALIDATION_METRICS))]
    rows = released.set_index("metric").loc[list(VALIDATION_METRICS)].reset_index()[columns]
    figure, ax = _paper_figure(cfg, width=float(cfg.figures.size.narrow_width))
    color = _color("CORAL (released)")
    _bars(ax, list(VALIDATION_METRICS.values()), rows.value.tolist(), [color] * len(rows))
    ax.set_ylim(0, 1)
    ax.set_ylabel("Score")
    _save(cfg, figure, "fig1b_released_coral_validation", rows)


#: Probing metrics drawn as violins: column in the per-RBP CSV -> (that CSV, the axis label).
PROBE_METRICS: dict[str, tuple[str, str]] = {
    "auroc": ("fig2_linear_probing.csv", "AUROC"),
    "macro_f1": ("fig2_linear_probing_metrics.csv", "Macro F1"),
    "mcc": ("fig2_linear_probing_metrics.csv", "MCC"),
}


def _probe_means(cfg: DictConfig) -> pd.DataFrame:
    """The mean over RBPs of every probing metric, as the summary CSVs record it.

    Returns
    -------
    pandas.DataFrame
        ``feature_set``, ``metric``, ``mean``: AUROC from ``fig2_linear_probing_summary.csv``,
        the thresholded metrics from ``fig2_linear_probing_metrics_mean.csv``.
    """
    auroc = _read(cfg, "fig2_linear_probing_summary.csv")[["feature_set", "mean"]]
    thresholded = _read(cfg, "fig2_linear_probing_metrics_mean.csv")
    return pd.concat(
        [auroc.assign(metric="auroc"), thresholded[["feature_set", "metric", "mean"]]],
        ignore_index=True,
    )


def plot_linear_probing(cfg: DictConfig) -> None:
    """Figure 2: one violin figure per metric, and each embedding against one-hot.

    Each violin is the distribution over the RBPs of one feature set's per-RBP test score
    (one probe per RBP); the dots are the RBPs and the horizontal line is the mean over RBPs,
    read from the summary CSVs, not recomputed here.

    Parameters
    ----------
    cfg : omegaconf.DictConfig
        ``conf/figures.yaml``.
    """
    means = _probe_means(cfg)
    for metric, (source, axis_label) in PROBE_METRICS.items():
        per_rbp = _read(cfg, source)
        order = [f for f in PROBE_LABELS if f in set(per_rbp.feature_set)]
        drawn = per_rbp[["rbp", "feature_set", metric]].rename(columns={metric: "value"})
        drawn = drawn.assign(
            label=drawn.feature_set.map(PROBE_LABELS),
            metric=metric,
            feature_order=drawn.feature_set.map({f: i for i, f in enumerate(order)}),
        )
        drawn = drawn.merge(
            means[means.metric == metric].drop(columns="metric"), on="feature_set", how="left"
        ).rename(columns={"mean": "mean_over_rbps"})
        drawn = drawn.sort_values(["feature_order", "rbp"]).drop(columns="feature_order")
        drawn = drawn[["rbp", "feature_set", "label", "metric", "value", "mean_over_rbps"]]

        figure, ax = _paper_figure(cfg)
        _violins(ax, [drawn[drawn.feature_set == f] for f in order])
        # Five names do not fit side by side in one column: slanted, anchored at the tick.
        ax.set_xticks(
            range(len(order)),
            [PROBE_LABELS[f] for f in order],
            rotation=30,
            ha="right",
            rotation_mode="anchor",
        )
        ax.tick_params(axis="x", length=0)
        ax.set_ylabel(axis_label)
        _save(cfg, figure, f"fig2a_linear_probing_{metric}", drawn.reset_index(drop=True))
    _plot_probes_against_onehot(cfg)


def _violins(ax: Axes, groups: list[pd.DataFrame]) -> None:
    """One violin per group: light fill, dark outline, one dark dot per row, a line at the mean.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Target axes; group ``i`` is drawn at ``x = i``.
    groups : list of pandas.DataFrame
        Each with ``label`` (one value), ``value`` (one row per observation) and
        ``mean_over_rbps`` (one value).
    """
    rng = np.random.default_rng(0)  # the jitter only; fixed so the PNG is reproducible
    parts = ax.violinplot(
        [g.value.to_numpy() for g in groups],
        positions=range(len(groups)),
        widths=0.75,
        showextrema=False,
    )
    for i, (body, group) in enumerate(zip(parts["bodies"], groups, strict=True)):
        color = _color(str(group.label.iloc[0]))
        body.set_facecolor(light(color))
        body.set_alpha(FILL_ALPHA)
        body.set_edgecolor(dark(color))
        body.set_linewidth(0.6)
        values = group.value.to_numpy()
        ax.scatter(
            i + rng.uniform(-0.1, 0.1, values.size),
            values,
            s=2.5,
            color=dark(color),
            alpha=0.85,
            linewidths=0,
            zorder=3,
        )
        mean = float(group.mean_over_rbps.iloc[0])
        ax.hlines(mean, i - 0.24, i + 0.24, color=TEXT, linewidth=1.1, zorder=4)
    ax.set_xlim(-0.6, len(groups) - 0.4)


def _plot_probes_against_onehot(cfg: DictConfig) -> None:
    """Figure 2b: each frozen embedding against one-hot, 2 x 2 panels, one dot per RBP.

    The model is named inside its own panel, in its own colour; no titles and no table (the
    paired contrasts stay in ``fig2_linear_probing_contrasts.csv`` and the caption).

    Parameters
    ----------
    cfg : omegaconf.DictConfig
        ``conf/figures.yaml``.
    """
    per_rbp = _read(cfg, "fig2_linear_probing.csv")
    auroc = per_rbp.pivot(index="rbp", columns="feature_set", values="auroc")
    encoders = [f for f in PROBE_LABELS if f != "onehot" and f in auroc.columns]
    low, high = float(auroc.min().min()) - 0.01, float(auroc.max().max()) + 0.01
    ticks = np.arange(np.ceil(low * 10) / 10, high, 0.1)  # the same ticks on both axes

    use_paper_style()
    width = float(cfg.figures.size.width)
    columns = 2
    figure, grid = plt.subplots(
        -(-len(encoders) // columns),
        columns,
        figsize=(width, width),
        sharex=True,
        sharey=True,
        layout="constrained",
    )
    rows = []
    for ax, feature in zip(np.ravel(grid), encoders, strict=False):
        label = PROBE_LABELS[feature]
        color = _color(label)
        ax.plot([low, high], [low, high], color=TEXT_2, linewidth=0.6, linestyle="--", zorder=1)
        ax.scatter(
            auroc["onehot"],
            auroc[feature],
            s=5,
            color=color,
            edgecolors=dark(color),
            linewidths=0.3,
            zorder=2,
        )
        ax.text(0.05, 0.95, label, transform=ax.transAxes, ha="left", va="top", color=dark(color))
        ax.set_xlim(low, high)
        ax.set_ylim(low, high)
        ax.set_aspect("equal")
        ax.set_xticks(ticks)
        ax.set_yticks(ticks)
        ax.grid(True, axis="both")
        rows.append(
            pd.DataFrame(
                {
                    "rbp": auroc.index,
                    "feature_set": feature,
                    "label": label,
                    "onehot_auroc": auroc["onehot"].to_numpy(),
                    "embedding_auroc": auroc[feature].to_numpy(),
                }
            ).assign(difference=lambda d: d.embedding_auroc - d.onehot_auroc)
        )
    figure.supxlabel("One-hot AUROC", fontsize=PAPER_STYLE["axes.labelsize"])
    figure.supylabel("Embedding AUROC", fontsize=PAPER_STYLE["axes.labelsize"])
    _save(cfg, figure, "fig2b_linear_probing_vs_onehot", pd.concat(rows, ignore_index=True))


#: Zero-shot metrics drawn, as the CSV names them -> the axis label. The other 14 metrics of
#: ``fig3_zero_shot_length.csv`` (calibration, rates, probabilities) stay in the CSV.
ZERO_SHOT_METRICS: dict[str, str] = {
    "auroc": "AUROC",
    "auprc": "AUPRC",
    "macro_f1": "Macro F1",
    "mcc": "MCC",
}

#: Columns of the zero-shot CSV written next to each figure.
ZERO_SHOT_COLUMNS: list[str] = [
    "run",
    "arm",
    "label",
    "encoder",
    "length",
    "metric",
    "group",
    "rbps",
    "mean",
    "rbps_low",
    "rbps_high",
    "wilcoxon_p",
    "source",
]


def _zero_shot_display(arm: str, encoder: str) -> str:
    """The name a zero-shot arm carries in the figures, which is also its colour key."""
    return "CORAL (released)" if arm == "pretrained_dnabert2" else encoder


def _interval(
    ax: Axes, x: np.ndarray, rows: pd.DataFrame, color: str, label: str | None = None
) -> None:
    """Means as points joined by a line, with the 95 % interval as a darker error bar."""
    ax.errorbar(
        x,
        rows["mean"],
        yerr=[rows["mean"] - rows.rbps_low, rows.rbps_high - rows["mean"]],
        fmt="-o",
        color=color,
        markerfacecolor=color,
        markeredgecolor=dark(color),
        markeredgewidth=0.5,
        ecolor=dark(color),
        elinewidth=0.7,
        capsize=1.5,
        capthick=0.7,
        label=label,
        zorder=3,
    )


def _chance(ax: Axes, cfg: DictConfig, metric: str) -> None:
    """The dashed chance line of ``metric``, when ``figures.zero_shot.chance`` defines one."""
    chance = cfg.figures.zero_shot.chance.get(metric)
    if chance is not None:
        ax.axhline(float(chance), color=TEXT_2, linewidth=0.6, linestyle="--", zorder=1)


def plot_zero_shot_length(cfg: DictConfig) -> None:
    """Figure 3: zero-shot CORAL on eCLIP, one figure per metric for each of two experiments.

    ``fig3a_zero_shot_length_<metric>``: the released checkpoint at five window lengths over the
    same sites, and the CORAL head on frozen RNA-FM at the lengths it was scored at.
    ``fig3b_zero_shot_encoders_<metric>``: every evaluated arm at 1,001 nt, P2 runs only (the
    same 1,170,006 sites). Points are the mean over RBPs (per RBP and cell line, then over cell
    lines, then over RBPs, as the CSV records it); bars are the 95 % intervals over RBPs.

    Parameters
    ----------
    cfg : omegaconf.DictConfig
        ``conf/figures.yaml``.
    """
    table = _read(cfg, "fig3_zero_shot_length.csv")
    table = table[table.group == "all"].copy()
    table["display"] = [
        _zero_shot_display(a, e) for a, e in zip(table.arm, table.encoder, strict=True)
    ]
    lengths = [int(x) for x in cfg.figures.zero_shot.lengths]
    length_arms = {"pretrained_dnabert2": "CORAL (released)", "frozen_rna_fm": "RNA-FM"}
    frozen = [MODEL_LABELS[k] for k in MODEL_ORDER]

    for metric, axis_label in ZERO_SHOT_METRICS.items():
        rows = table[table.metric == metric]

        # Window length: one line per arm that was scored at more than one width.
        drawn = rows[rows.arm.isin(list(length_arms))].sort_values(["arm", "length"])
        figure, ax = _paper_figure(cfg)
        _chance(ax, cfg, metric)
        # The two arms share 201 and 1,001 nt: each is nudged sideways so the bars stay apart.
        for (arm, display), nudge in zip(length_arms.items(), (-12, 12), strict=True):
            series = drawn[drawn.arm == arm]
            if not series.empty:
                x = series.length.to_numpy() + nudge
                _interval(ax, x, series, _color(display), display)
        ax.set_xticks(lengths, [f"{x:,}" for x in lengths])
        ax.set_xlim(lengths[0] - 60, lengths[-1] + 60)
        ax.set_xlabel("Window length (nt)")
        ax.set_ylabel(axis_label)
        ax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2)
        _save(cfg, figure, f"fig3a_zero_shot_length_{metric}", drawn[ZERO_SHOT_COLUMNS])

        # Encoder comparison at 1,001 nt, P2 runs only: frozen heads in the fixed model order,
        # then the released checkpoint.
        at_1001 = rows[(rows.length == 1001) & rows.source.str.startswith("P2")]
        order = [d for d in [*frozen, "CORAL (released)"] if d in set(at_1001.display)]
        at_1001 = at_1001.set_index("display").loc[order].reset_index()
        figure, ax = _paper_figure(cfg)
        _chance(ax, cfg, metric)
        for i, display in enumerate(order):
            _interval(ax, np.array([i]), at_1001.iloc[[i]], _color(display))
        ax.set_xticks(range(len(order)), [d.replace(" (", "\n(") for d in order])
        ax.tick_params(axis="x", length=0)
        ax.set_xlim(-0.5, len(order) - 0.5)
        ax.set_ylabel(axis_label)
        _save(cfg, figure, f"fig3b_zero_shot_encoders_{metric}", at_1001[ZERO_SHOT_COLUMNS])


def plot_sequence_context(cfg: DictConfig) -> None:
    """Figure 4: paired AUROC differences between a wider encoder input and the 201-nt control."""
    use_style()
    differences = _read(cfg, "fig4_sequence_context_differences.csv")
    rows = differences[
        (differences.cell_line == "all")
        & (differences.subset == "all")
        & (differences.metric == "auroc")
        & differences.name.str.contains(" - window")
    ].copy()
    rows["arm"] = [CONTEXT_LABELS.get(n, n) for n in rows.name]
    rows["encoder"] = ["RNA-FM" if e.startswith("RNA-FM") else "HydraRNA" for e in rows.experiment]
    order = {name: i for i, name in enumerate(cfg.figures.context.experiments)}
    rows = rows.sort_values(
        ["experiment", "mean"], key=lambda c: c.map(order) if c.name == "experiment" else c
    )

    figure, ax = plt.subplots(figsize=(8.8, 0.42 * len(rows) + 1.6))
    for i, (_, r) in enumerate(rows.iterrows()):
        color = _color(r.encoder)
        ax.plot([r.ci_low, r.ci_high], [i, i], color=color, linewidth=1.6, solid_capstyle="butt")
        for x in (r.ci_low, r.ci_high):
            ax.plot([x, x], [i - 0.12, i + 0.12], color=color, linewidth=1.2)
        ax.plot(r["mean"], i, "o", markersize=6, color=color, zorder=3)
        ax.text(
            0.062,
            i,
            f"{r['mean']:+.4f}  [{r.ci_low:+.4f}, {r.ci_high:+.4f}]   p = {r.wilcoxon_p:.2g}",
            va="center",
            fontsize=7,
            color=TEXT_2,
        )
    ax.axvline(0.0, color=TEXT_2, linewidth=0.9, linestyle="--")
    ax.set_yticks(
        range(len(rows)), [f"{r.experiment}\n{r.arm}" for _, r in rows.iterrows()], fontsize=7.5
    )
    ax.set_xlabel("AUROC difference against the 201 nt window, paired over RBPs")
    ax.set_xlim(-0.03, 0.115)
    ax.set_xticks(np.arange(-0.02, 0.05, 0.01))
    ax.set_title(
        "Wider encoder input, same 201-nt readout\n"
        "95 % CI over RBPs; each experiment has its own site subset",
        loc="left",
    )
    ax.grid(axis="y", visible=False)
    ax.invert_yaxis()
    figure.tight_layout()
    _save(cfg, figure, "fig4_sequence_context")


#: Difference name in the context summaries -> what figure 4 calls it.
CONTEXT_LABELS: dict[str, str] = {
    "context - window": "201 nt read from 1,001 nt",
    "whole_window - window": "1,001 nt window",
    "context_1001 - window_201": "201 nt read from 1,001 nt",
    "context_4095 - window_201": "201 nt read from 4,095 nt",
    "context_10239 - window_201": "201 nt read from 10,239 nt",
    "full_context - window_201": "201 nt read from the whole pre-mRNA",
}
