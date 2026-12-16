"""Validation performance of the four CORAL RNA-encoder variants on CORAL's own fold.

Reads the vendored ``data/metrics_<encoder>.csv`` (copies of the four runs' ``metrics.csv``)
and writes the plotting table and the figure into ``results/``. CPU only, seconds, no cluster
access. Run from the repository root:

    python appendix/coral_validation/plot.py
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
RESULTS = HERE / "results"

# RNA encoder -> its vendored metrics file. All four runs share every training argument except
# the RNA backbone (``data/arguments_<encoder>.txt``) and are validated on the same val.csv.
SOURCES = {
    "DNABERT-2": DATA / "metrics_dnabert2.csv",
    "RNA-FM": DATA / "metrics_rna_fm.csv",
    "RiNALMo": DATA / "metrics_rinalmo_mega.csv",
    "HydraRNA": DATA / "metrics_hydra_rna.csv",
}

# Okabe-Ito: colourblind-safe and distinct in greyscale.
COLOURS = {"Accuracy": "#0072B2", "F1": "#D55E00", "MCC": "#009E73"}
METRICS = {"Accuracy": "accuracy", "F1": "f1", "MCC": "mcc"}


def collect() -> pd.DataFrame:
    """Return one row per encoder, metric and epoch of the validation phase.

    Returns
    -------
    pandas.DataFrame
        Columns ``encoder``, ``metric``, ``epoch``, ``value``, ``selected_epoch``,
        ``is_selected`` and ``source``.
    """
    rows = []
    for encoder, path in SOURCES.items():
        table = pd.read_csv(path)
        validation = table[table["phase"] == "validation"]
        # Epoch selection criterion of these runs: maximum validation MCC.
        selected = int(validation.loc[validation["mcc"].idxmax(), "epoch"])
        for label, column in METRICS.items():
            for epoch, value in zip(validation["epoch"], validation[column], strict=True):
                rows.append(
                    {
                        "encoder": encoder,
                        "metric": label,
                        "epoch": int(epoch),
                        "value": float(value),
                        "selected_epoch": selected,
                        "is_selected": int(epoch) == selected,
                        "source": path.name,
                    }
                )
    return pd.DataFrame(rows)


def plot(data: pd.DataFrame) -> plt.Figure:
    """Draw the grouped bar chart: one bar per encoder and metric, at the selected epoch.

    Parameters
    ----------
    data
        Table from :func:`collect`.

    Returns
    -------
    matplotlib.figure.Figure
        The figure, ready to be saved.
    """
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.size": 7,
            "axes.labelsize": 7.5,
            "axes.linewidth": 0.6,
            "xtick.labelsize": 7,
            "ytick.labelsize": 7,
            "legend.fontsize": 6.5,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
        }
    )
    fig, ax = plt.subplots(figsize=(3.3, 2.1))
    width = 0.26
    offsets = {"Accuracy": -width, "F1": 0.0, "MCC": width}

    for position, encoder in enumerate(SOURCES):
        for metric, offset in offsets.items():
            values = data[(data["encoder"] == encoder) & (data["metric"] == metric)]
            x = position + offset
            # One bar per encoder and metric: the value at the selected epoch.
            selected = values.loc[values["is_selected"], "value"].iloc[0]
            ax.bar(x, selected, width=width * 0.9, color=COLOURS[metric], linewidth=0, zorder=2)

    ax.set_xticks(range(len(SOURCES)))
    ax.set_xticklabels(SOURCES)
    ax.set_xlim(-0.55, len(SOURCES) - 0.45)
    ax.set_ylim(0, 0.9)
    ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8])
    ax.set_xlabel("RNA encoder")
    ax.set_ylabel("Validation score")
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(length=2.5, width=0.6)

    handles = [plt.Rectangle((0, 0), 1, 1, color=COLOURS[m], label=m) for m in COLOURS]
    ax.legend(
        handles=handles,
        frameon=False,
        ncol=3,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.26),
        handletextpad=0.3,
        columnspacing=0.9,
        borderaxespad=0.0,
    )
    fig.tight_layout(pad=0.3)
    return fig


def main() -> None:
    """Write the plotting table and the figure in three formats into ``results/``."""
    RESULTS.mkdir(exist_ok=True)
    data = collect()
    data.to_csv(RESULTS / "coral_validation_comparison.csv", index=False)
    figure = plot(data)
    figure.savefig(RESULTS / "coral_validation_comparison.pdf")
    figure.savefig(RESULTS / "coral_validation_comparison.svg")
    figure.savefig(RESULTS / "coral_validation_comparison.png", dpi=600)
    plt.close(figure)


if __name__ == "__main__":
    main()
