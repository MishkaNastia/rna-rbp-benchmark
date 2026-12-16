#!/usr/bin/env python
"""Draw the per-RBP held-out metrics of several MuSIC models as one heat map.

Of the five headline numbers in a ``heldout_scores.json`` only four exist per RBP
(AUROC, AUPRC, balanced accuracy, F1 macro); ``auroc_pooled_all_windows`` is a
single number over every window at once and has no per-RBP counterpart, so it is
not drawn here. That gives ``4 x 63`` cells per model.

Colour encodes magnitude, so each metric gets its own one-hue sequential ramp,
light to dark. A metric's scale is shared by every model, which is the whole
point: a column that is visibly darker in one block means that model is better
at that metric, read directly off the colour. Scales are *not* shared between
metrics -- AUROC and balanced accuracy occupy different ranges, and forcing one
scale on both would make the model look worse at a metric merely because that
metric is bounded lower.

It reads ``final_report/music/data/per_rbp.csv``, which is committed, rather than
the git-ignored ``results/`` tree, so the figure rebuilds from a bare clone with
no lab access. Regenerate that CSV with ``final_report/music/make_tables.py``
after any new scoring run.

Usage
-----
    python scripts/vhohenesche/music/plot_per_rbp_heatmap.py
"""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, Normalize, to_rgb

# The four per-RBP metrics, in the order they are drawn inside each model block.
METRICS: tuple[tuple[str, str], ...] = (
    ("auroc", "AUROC"),
    ("auprc", "AUPRC"),
    ("balanced_accuracy", "bal. acc."),
    ("f1_macro", "F1 macro"),
)

# Slots 1, 2, 3 and 7 of the reference categorical palette. Hue carries which
# metric a column is, but every column also has its name written above it, so
# identity never rests on colour alone.
METRIC_HUE: dict[str, str] = {
    "auroc": "#257de0",  # blue
    "auprc": "#f47230",  # orange
    "balanced_accuracy": "#00b894",  # aqua
    "f1_macro": "#6a4ce2",  # violet
}

TEXT_PRIMARY = "#191919"
TEXT_SECONDARY = "#666666"
SURFACE = "#ffffff"


def ramp(hex_colour: str) -> LinearSegmentedColormap:
    """Build a light-to-dark sequential colormap from one hue.

    Parameters
    ----------
    hex_colour
        The hue at full strength, as ``#rrggbb``.

    Returns
    -------
    LinearSegmentedColormap
        A ramp running from a near-surface tint through the hue to a dark shade.
    """
    base = np.array(to_rgb(hex_colour))
    light = base + (np.ones(3) - base) * 0.90
    dark = base * 0.52
    return LinearSegmentedColormap.from_list(f"seq_{hex_colour}", [light, base, dark])


def load_table(path: Path) -> list[tuple[str, dict[str, dict[str, float]]]]:
    """Read ``per_rbp.csv`` into one ``(model, per_rbp)`` pair per model.

    Model order follows first appearance in the file, which ``make_tables.py``
    writes in the order the models should be drawn.

    Parameters
    ----------
    path
        The CSV written by ``final_report/music/make_tables.py``.

    Returns
    -------
    list
        ``(model label, {rbp: {metric: value}})`` pairs.
    """
    by_model: dict[str, dict[str, dict[str, float]]] = defaultdict(dict)
    with path.open(newline="") as fh:
        for row in csv.DictReader(fh):
            by_model[row["model"]][row["rbp"]] = {key: float(row[key]) for key, _ in METRICS}
    return list(by_model.items())


def build_matrix(
    models: list[tuple[str, dict[str, dict[str, float]]]],
) -> tuple[list[str], np.ndarray]:
    """Assemble the value matrix, rows sorted best-mean first.

    Parameters
    ----------
    models
        ``(label, per_rbp)`` pairs, in the order the blocks are drawn.

    Returns
    -------
    rbps
        RBP names, best mean first.
    values
        ``(n_rbp, n_model * 4)`` array of metric values.
    """
    shared = set.intersection(*(set(per_rbp) for _, per_rbp in models))
    missing = set.union(*(set(per_rbp) for _, per_rbp in models)) - shared
    if missing:
        raise ValueError(f"RBPs absent from at least one model: {sorted(missing)}")

    names = sorted(shared)
    values = np.array(
        [[per_rbp[r][key] for _, per_rbp in models for key, _ in METRICS] for r in names]
    )
    order = np.argsort(-values.mean(axis=1))
    return [names[i] for i in order], values[order]


def draw(
    rbps: list[str],
    values: np.ndarray,
    model_labels: list[str],
    out: Path,
    dpi: int,
) -> None:
    """Render the heat map to ``out``.

    Parameters
    ----------
    rbps
        Row labels, already ordered.
    values
        ``(n_rbp, n_model * 4)`` metric values.
    model_labels
        One label per block of four columns.
    out
        Destination PNG.
    dpi
        Output resolution.
    """
    n_rbp, n_col = values.shape
    n_metric = len(METRICS)
    n_model = len(model_labels)

    # One scale per metric, shared across models: collect each metric's columns.
    norms: dict[str, Normalize] = {}
    for m, (key, _) in enumerate(METRICS):
        cols = [b * n_metric + m for b in range(n_model)]
        block = values[:, cols]
        norms[key] = Normalize(vmin=block.min(), vmax=block.max())

    fig_w = 1.9 + n_col * 0.78 + 1.5
    fig_h = 1.9 + n_rbp * 0.235
    fig = plt.figure(figsize=(fig_w, fig_h), dpi=dpi, facecolor=SURFACE)
    ax = fig.add_axes([1.9 / fig_w, 0.45 / fig_h, (n_col * 0.78) / fig_w, (n_rbp * 0.235) / fig_h])
    ax.set_facecolor(SURFACE)

    for j in range(n_col):
        key = METRICS[j % n_metric][0]
        cmap, norm = ramp(METRIC_HUE[key]), norms[key]
        for i in range(n_rbp):
            v = values[i, j]
            # A 2px surface gap between cells, as the mark spec asks, so adjacent
            # fills never touch and the grid reads without drawn gridlines.
            ax.add_patch(
                plt.Rectangle(
                    (j + 0.02, i + 0.02),
                    0.96,
                    0.96,
                    facecolor=cmap(norm(v)),
                    edgecolor="none",
                )
            )
            ax.text(
                j + 0.5,
                i + 0.5,
                f"{v:.3f}",
                ha="center",
                va="center",
                fontsize=7.1,
                color="#ffffff" if norm(v) > 0.58 else TEXT_PRIMARY,
            )

    ax.set_xlim(0, n_col)
    ax.set_ylim(n_rbp, 0)

    ax.set_yticks(np.arange(n_rbp) + 0.5)
    ax.set_yticklabels(rbps, fontsize=8, color=TEXT_PRIMARY)
    ax.set_xticks([])
    for side in ("top", "right", "bottom", "left"):
        ax.spines[side].set_visible(False)
    ax.tick_params(length=0)

    # Metric names above each column, with that column's own mean underneath, so
    # the block totals are readable without a separate summary row.
    for j in range(n_col):
        label = METRICS[j % n_metric][1]
        ax.text(
            j + 0.5,
            -0.5,
            f"{label}\n{values[:, j].mean():.3f}",
            ha="center",
            va="bottom",
            fontsize=7.6,
            color=TEXT_PRIMARY,
            linespacing=1.5,
        )

    # Model name over each block of four columns, with a rule under it.
    for b, label in enumerate(model_labels):
        lo, hi = b * n_metric, (b + 1) * n_metric
        ax.text(
            (lo + hi) / 2,
            -2.35,
            label,
            ha="center",
            va="bottom",
            fontsize=10.5,
            color=TEXT_PRIMARY,
            fontweight="bold",
        )
        ax.plot(
            [lo + 0.06, hi - 0.06],
            [-2.0, -2.0],
            color=TEXT_SECONDARY,
            linewidth=1.0,
            clip_on=False,
        )

    ax.text(
        0,
        -3.5,
        "Held-out AUROC and friends, per RBP -- 515,398 windows, 63 RBPs, "
        "classes balanced within each RBP",
        ha="left",
        va="bottom",
        fontsize=11,
        color=TEXT_PRIMARY,
    )
    ax.text(
        0,
        n_rbp + 1.3,
        "Rows sorted by each RBP's mean over all 12 cells, best at the top. "
        "Colour is per metric and shared across the three models, so a darker "
        "column means a better model; scales differ between metrics.",
        ha="left",
        va="top",
        fontsize=8,
        color=TEXT_SECONDARY,
    )

    # One colour bar per metric, stacked down the right margin.
    bar_x = (1.9 + n_col * 0.78 + 0.35) / fig_w
    bar_h = 0.13
    for m, (key, label) in enumerate(METRICS):
        cax = fig.add_axes([bar_x, 0.62 - m * (bar_h + 0.045), 0.1 / fig_w, bar_h])
        bar = fig.colorbar(
            plt.cm.ScalarMappable(norm=norms[key], cmap=ramp(METRIC_HUE[key])), cax=cax
        )
        cax.set_title(label, fontsize=8, color=TEXT_PRIMARY, pad=6)
        cax.tick_params(labelsize=7, colors=TEXT_SECONDARY, length=2)
        bar.outline.set_visible(False)

    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=dpi, facecolor=SURFACE, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    """Parse arguments, load the metric table and draw the figure."""
    repo = Path(__file__).resolve().parents[3]
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--table",
        type=Path,
        default=repo / "final_report/music/data/per_rbp.csv",
        help="the committed per-RBP metric table",
    )
    ap.add_argument(
        "--out",
        type=Path,
        default=repo / "final_report/music/figs/per_rbp_metrics.png",
    )
    ap.add_argument("--dpi", type=int, default=130)
    args = ap.parse_args()

    if not args.table.exists():
        raise SystemExit(f"missing {args.table}; run final_report/music/make_tables.py first")
    models = load_table(args.table)
    rbps, values = build_matrix(models)
    draw(rbps, values, [label for label, _ in models], args.out, args.dpi)
    print(f"{len(rbps)} RBPs x {values.shape[1]} columns -> {args.out}")


if __name__ == "__main__":
    main()
