#!/usr/bin/env python
"""Draw the RBP-averaged MuSIC metrics as one small table.

The companion figure (``plot_per_rbp_heatmap.py``) gives all 63 RBPs; this is
the summary of it: one row per model, one column per metric that is an average
over RBPs.

Four of the five headline numbers qualify. ``auroc_pooled_all_windows`` does
not -- it is a single AUROC over every window at once, so the large RBPs weigh
more, and it is not an average over RBPs at all. It is printed under the table
as a reference rather than given a column of its own, so the table stays one
kind of number.

Colour follows the same per-metric ramps as the big figure, normalised down each
column, so the two read as one pair.

It reads ``final_report/music/data/headline.csv``, which is committed; rebuild
that with ``final_report/music/make_tables.py``.

Usage
-----
    python scripts/vhohenesche/music/plot_summary_table.py
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import Normalize
from plot_per_rbp_heatmap import METRIC_HUE, SURFACE, TEXT_PRIMARY, TEXT_SECONDARY, ramp

# The headline columns that are averages over RBPs, with the per-RBP metric key
# whose hue they borrow, so this table and the heat map agree on colour.
SUMMARY_METRICS: tuple[tuple[str, str, str], ...] = (
    ("avg_auroc_over_rbps", "auroc", "AUROC"),
    ("avg_auprc_over_rbps", "auprc", "AUPRC"),
    ("avg_balanced_accuracy_over_rbps", "balanced_accuracy", "balanced acc."),
    ("avg_f1_macro_over_rbps", "f1_macro", "F1 macro"),
)


def load_headline(path: Path) -> tuple[list[str], np.ndarray, dict[str, float]]:
    """Read the real-model rows of ``headline.csv``.

    Parameters
    ----------
    path
        The CSV written by ``final_report/music/make_tables.py``.

    Returns
    -------
    models
        Model labels, in file order.
    values
        ``(n_model, 4)`` array of RBP-averaged metrics.
    pooled
        Maps model label to its pooled AUROC, for the footnote.
    """
    models: list[str] = []
    rows: list[list[float]] = []
    pooled: dict[str, float] = {}
    with path.open(newline="") as fh:
        for row in csv.DictReader(fh):
            if row["variant"] != "real":
                continue
            models.append(row["model"])
            rows.append([float(row[key]) for key, _, _ in SUMMARY_METRICS])
            pooled[row["model"]] = float(row["auroc_pooled_all_windows"])
    if not models:
        raise SystemExit(f"no rows with variant=real in {path}")
    return models, np.array(rows), pooled


def draw(
    models: list[str],
    values: np.ndarray,
    pooled: dict[str, float],
    out: Path,
    dpi: int,
) -> None:
    """Render the summary table to ``out``.

    Parameters
    ----------
    models
        Row labels.
    values
        ``(n_model, 4)`` metric values.
    pooled
        Pooled AUROC per model, printed as a footnote.
    out
        Destination PNG.
    dpi
        Output resolution.
    """
    n_row, n_col = values.shape
    cell_w, cell_h = 1.55, 0.62
    fig_w = 1.55 + n_col * cell_w + 0.3
    fig_h = 1.5 + n_row * cell_h + 0.75

    fig = plt.figure(figsize=(fig_w, fig_h), dpi=dpi, facecolor=SURFACE)
    ax = fig.add_axes(
        [1.55 / fig_w, 0.75 / fig_h, (n_col * cell_w) / fig_w, (n_row * cell_h) / fig_h]
    )
    ax.set_facecolor(SURFACE)

    for j, (_, hue_key, _) in enumerate(SUMMARY_METRICS):
        col = values[:, j]
        # Normalised down the column, with a little headroom so the best cell is
        # not pinned at the darkest step and the worst not at the lightest.
        pad = (col.max() - col.min()) * 0.35 or 0.01
        norm = Normalize(vmin=col.min() - pad, vmax=col.max() + pad)
        cmap = ramp(METRIC_HUE[hue_key])
        for i in range(n_row):
            ax.add_patch(
                plt.Rectangle(
                    (j + 0.015, i + 0.03),
                    0.97,
                    0.94,
                    facecolor=cmap(norm(col[i])),
                    edgecolor="none",
                )
            )
            ax.text(
                j + 0.5,
                i + 0.5,
                f"{col[i]:.4f}",
                ha="center",
                va="center",
                fontsize=12,
                color="#ffffff" if norm(col[i]) > 0.58 else TEXT_PRIMARY,
            )

    ax.set_xlim(0, n_col)
    ax.set_ylim(n_row, 0)
    ax.set_yticks(np.arange(n_row) + 0.5)
    ax.set_yticklabels(models, fontsize=11, color=TEXT_PRIMARY)
    ax.set_xticks([])
    for side in ("top", "right", "bottom", "left"):
        ax.spines[side].set_visible(False)
    ax.tick_params(length=0)

    for j, (_, _, label) in enumerate(SUMMARY_METRICS):
        ax.text(
            j + 0.5,
            -0.12,
            label,
            ha="center",
            va="bottom",
            fontsize=10.5,
            color=TEXT_PRIMARY,
        )

    ax.text(
        0,
        -0.75,
        "MuSIC on the held-out split: metrics averaged over the 63 RBPs",
        ha="left",
        va="bottom",
        fontsize=12.5,
        color=TEXT_PRIMARY,
    )
    ax.text(
        0,
        n_row + 0.32,
        "515,398 windows, classes balanced within each RBP. Every RBP weighs the "
        "same here;\npooling all windows instead gives "
        + ", ".join(f"{m} {v:.4f}" for m, v in pooled.items())
        + ".\nBalanced accuracy and F1 are taken at a 0.5 threshold; AUROC and "
        "AUPRC need none.",
        ha="left",
        va="top",
        fontsize=8.5,
        color=TEXT_SECONDARY,
        linespacing=1.6,
    )

    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=dpi, facecolor=SURFACE, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    """Parse arguments, load the headline table and draw the figure."""
    repo = Path(__file__).resolve().parents[3]
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--table",
        type=Path,
        default=repo / "final_report/music/data/headline.csv",
        help="the committed headline metric table",
    )
    ap.add_argument(
        "--out",
        type=Path,
        default=repo / "final_report/music/figs/summary_metrics.png",
    )
    ap.add_argument("--dpi", type=int, default=200)
    args = ap.parse_args()

    if not args.table.exists():
        raise SystemExit(f"missing {args.table}; run final_report/music/make_tables.py first")
    models, values, pooled = load_headline(args.table)
    draw(models, values, pooled, args.out, args.dpi)
    print(f"{len(models)} models x {values.shape[1]} metrics -> {args.out}")


if __name__ == "__main__":
    main()
