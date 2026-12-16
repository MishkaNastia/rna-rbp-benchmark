"""The one palette and the one set of matplotlib settings every figure of the repository uses."""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:  # pragma: no cover - import only for type checking
    import pandas as pd
    from matplotlib.figure import Figure

# Muted scientific palette (decision 2026-12-16): one fixed colour per model in every figure.
# Several sit below 3:1 contrast on white, so every mark is also named in the figure (tick label
# or legend), never identified by colour alone.
MODEL_COLORS: dict[str, str] = {
    "rna_fm": "#58A6A6",  # muted turquoise
    "rinalmo_mega": "#439879",  # muted green
    "hydra_rna": "#E3B352",  # golden yellow
    "dnabert2": "#AD345F",  # muted burgundy
}
ONEHOT_COLOR = "#A5A7AD"  # neutral grey: the positional one-hot baseline
RELEASED_CORAL_COLOR = "#526D91"  # slate blue: the released CORAL checkpoint
BASELINE_COLOR = ONEHOT_COLOR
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

#: Display label (as the figure CSVs spell it) -> its colour.
LABEL_COLORS: dict[str, str] = {
    **{MODEL_LABELS[key]: color for key, color in MODEL_COLORS.items()},
    "one-hot": ONEHOT_COLOR,
    "CORAL (released)": RELEASED_CORAL_COLOR,
}

#: How far :func:`light` moves a colour towards white and :func:`dark` towards black, and the
#: opacity of a fill (violin bodies, confidence bands).
LIGHT_AMOUNT, DARK_AMOUNT, FILL_ALPHA = 0.35, 0.30, 0.55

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

#: rcParams for a paper figure, sized for one column of a two-column page (about 3.25 in):
#: 7 pt sans-serif text, thin axes and ticks, a faint y grid, white background, tight crop.
PAPER_STYLE: dict[str, Any] = {
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.02,
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 7,
    "axes.labelsize": 7,
    "axes.titlesize": 7,
    "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5,
    "legend.fontsize": 6.5,
    "axes.labelcolor": TEXT,
    "axes.edgecolor": TEXT,
    "axes.linewidth": 0.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "axes.grid.axis": "y",
    "axes.axisbelow": True,
    "axes.labelpad": 2.0,
    "grid.color": GRID,
    "grid.linewidth": 0.4,
    "xtick.color": TEXT,
    "ytick.color": TEXT,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.major.size": 2.5,
    "ytick.major.size": 2.5,
    "xtick.major.pad": 2.0,
    "ytick.major.pad": 2.0,
    "lines.linewidth": 1.0,
    "lines.markersize": 3.5,
    "legend.frameon": False,
    "legend.handlelength": 1.2,
    "legend.borderaxespad": 0.2,
    "pdf.fonttype": 42,
}


def use_style() -> None:
    """Apply :data:`STYLE` to the current matplotlib session."""
    import matplotlib.pyplot as plt

    plt.rcParams.update(STYLE)


def use_paper_style() -> None:
    """Reset matplotlib to its defaults, then apply :data:`PAPER_STYLE`."""
    import matplotlib as mpl

    mpl.rcdefaults()
    mpl.rcParams.update(PAPER_STYLE)


def model_color(name: str) -> str:
    """Colour of a model key (``rna_fm``, ...), or the baseline grey for anything else."""
    return MODEL_COLORS.get(name, BASELINE_COLOR)


def label_color(label: str) -> str:
    """Colour of a display label (``RNA-FM``, ``one-hot``, ``CORAL (released)``, ...).

    Raises
    ------
    KeyError
        If ``label`` has no colour, so that a new label cannot silently fall back to grey.
    """
    return LABEL_COLORS[label]


def shade(color: str, amount: float) -> str:
    """Mix ``color`` with white (``amount > 0``) or black (``amount < 0``).

    Parameters
    ----------
    color : str
        ``#rrggbb``.
    amount : float
        In ``[-1, 1]``: the share of white (positive) or black (negative) in the mix.

    Returns
    -------
    str
        The mixed colour as ``#rrggbb``.
    """
    if not -1.0 <= amount <= 1.0:
        raise ValueError(f"amount={amount}: must lie in [-1, 1]")
    channels = [int(color.lstrip("#")[i : i + 2], 16) for i in (0, 2, 4)]
    target = 255 if amount > 0 else 0
    mixed = [round(c + (target - c) * abs(amount)) for c in channels]
    return "#" + "".join(f"{c:02x}" for c in mixed)


def light(color: str) -> str:
    """The lighter version of ``color``, for fills (with :data:`FILL_ALPHA`)."""
    return shade(color, LIGHT_AMOUNT)


def dark(color: str) -> str:
    """The darker version of ``color``, for outlines and individual observations."""
    return shade(color, -DARK_AMOUNT)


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
