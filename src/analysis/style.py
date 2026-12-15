"""One figure style for the analysis notebooks, and the palette the pipeline's figures use.

Keeping the palette here means a model has the same colour and the same name in every figure
of the project, whether it was drawn by a pipeline stage or by a notebook.
"""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:  # pragma: no cover - import only for type checking
    import pandas as pd
    from matplotlib.figure import Figure

# Categorical slots 1-4 of the dataviz reference palette (validated: adjacent colour-vision
# deficiency dE >= 11.8, normal-vision dE >= 23.8). Contrast falls below 3:1 for three of them,
# so every mark must also be named in the figure, never identified by colour alone.
MODEL_COLORS: dict[str, str] = {
    "dnabert2": "#257de0",
    "rna_fm": "#f47230",
    "rinalmo_mega": "#00b894",
    "hydra_rna": "#f2a600",
}
BASELINE_COLOR = "#666666"
TEXT, TEXT_2, GRID = "#191919", "#666666", "#e6e6e6"

#: Models in the order every figure and table lists them.
MODEL_ORDER: tuple[str, ...] = ("rna_fm", "rinalmo_mega", "hydra_rna", "dnabert2")

#: Readable model names.
MODEL_LABELS: dict[str, str] = {
    "rna_fm": "RNA-FM",
    "rinalmo_mega": "RiNALMo-mega",
    "hydra_rna": "HydraRNA",
    "dnabert2": "DNABERT-2",
}

#: rcParams for a notebook figure: no top or right spine, light grid, muted secondary text.
STYLE: dict[str, Any] = {
    "figure.dpi": 110,
    "savefig.dpi": 200,
    "savefig.bbox": "tight",
    "font.size": 9,
    "axes.titlesize": 10,
    "axes.labelsize": 9,
    "axes.labelcolor": TEXT,
    "axes.edgecolor": TEXT_2,
    "axes.titlecolor": TEXT,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "axes.axisbelow": True,
    "grid.color": GRID,
    "grid.linewidth": 0.6,
    "legend.frameon": False,
    "xtick.color": TEXT_2,
    "ytick.color": TEXT_2,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
}


def use_style() -> None:
    """Apply :data:`STYLE` to the current matplotlib session."""
    import matplotlib.pyplot as plt

    plt.rcParams.update(STYLE)


def model_color(name: str) -> str:
    """Colour of a model, or the baseline grey for anything else."""
    return MODEL_COLORS.get(name, BASELINE_COLOR)


def save_figure(figure: Figure, name: str, out_dir: str | Path) -> list[Path]:
    """Write ``figure`` as ``<name>.png`` and ``<name>.pdf`` and return both paths."""
    directory = Path(out_dir)
    directory.mkdir(parents=True, exist_ok=True)
    paths = [directory / f"{name}.png", directory / f"{name}.pdf"]
    for path in paths:
        figure.savefig(path)
    return paths


def save_table(table: pd.DataFrame, name: str, out_dir: str | Path) -> Path:
    """Write ``table`` as ``<name>.csv`` without its index and return the path."""
    directory = Path(out_dir)
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / f"{name}.csv"
    table.to_csv(path, index=False)
    return path
