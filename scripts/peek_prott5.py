"""Look at the ProtT5 embeddings as text in the terminal: a summary table or an ASCII heatmap.

Run from the repository root, inside the project environment (CPU, no GPU needed; the
login node's bare ``python`` has no numpy, hence the ``pixi run``)::

    pixi run -e default python scripts/peek_prott5.py                  # first 15 proteins
    pixi run -e default python scripts/peek_prott5.py --all            # all of them
    pixi run -e default python scripts/peek_prott5.py --map FUS        # ASCII heatmap of one
    pixi run -e default python scripts/peek_prott5.py --dir other/run  # another output dir

Reads the ``.npz`` files written by ``src/embedding/prott5.py``. Each one holds an
``(L_P, 1024)`` float32 matrix, which ``head`` or ``cat`` cannot show: the table reduces
every protein to a few numbers plus a one-line profile of its per-residue norms, and the
heatmap prints one protein's whole matrix as shading characters.

Unlike the pipeline stages this is an interactive inspection tool, so it takes plain
``--flags`` instead of Hydra overrides and gets the paths from
:func:`src.config.load_config`, as notebooks do; nothing is hard-coded.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import numpy as np

#: Bar characters for the per-residue norm profile, low to high.
SPARK = "▁▂▃▄▅▆▇█"
#: Shading characters for the heatmap, low to high.
SHADE = " ·:-=+*#%@"


def default_output_dir() -> Path:
    """Return the embedding output directory from the Hydra config.

    Returns
    -------
    Path
        ``cfg.embedding.output_dir`` of ``conf/embedding/prott5.yaml``.
    """
    from src.config import load_config

    cfg = load_config(["+embedding=prott5"])
    return Path(cfg.embedding.output_dir)


def load_embedding(output_dir: Path, p_id: str) -> np.ndarray:
    """Load the per-residue matrix stored for one protein.

    Parameters
    ----------
    output_dir : Path
        Directory holding ``embeddings/`` and ``embedding_metadata.csv``.
    p_id : str
        MuSIC protein id, e.g. ``HUMAN_FUS``.

    Returns
    -------
    numpy.ndarray
        Array of shape ``(n_residues, n_dimensions)``.
    """
    with np.load(output_dir / "embeddings" / f"{p_id}_protein_features.npz") as handle:
        return handle[p_id]


def read_metadata(output_dir: Path) -> list[dict[str, str]]:
    """Read the embedding metadata table, one row per embedded protein.

    Parameters
    ----------
    output_dir : Path
        Directory holding ``embedding_metadata.csv``.

    Returns
    -------
    list[dict[str, str]]
        The rows, in file order.

    Raises
    ------
    SystemExit
        If the file is missing, i.e. no embedding run has written to ``output_dir``.
    """
    path = output_dir / "embedding_metadata.csv"
    if not path.exists():
        raise SystemExit(f"No embedding_metadata.csv in {output_dir}: run the embedding first.")
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def scale(values: np.ndarray, levels: int) -> np.ndarray:
    """Map values onto ``range(levels)`` by min-max scaling.

    Parameters
    ----------
    values : numpy.ndarray
        Values to scale.
    levels : int
        Number of output levels, e.g. ``len(SPARK)``.

    Returns
    -------
    numpy.ndarray
        Integer indices in ``[0, levels - 1]``; all zero if the values are constant.
    """
    low, high = float(values.min()), float(values.max())
    if high == low:
        return np.zeros(values.shape, dtype=int)
    return ((values - low) / (high - low) * (levels - 1)).astype(int)


def sparkline(values: np.ndarray, width: int = 24) -> str:
    """Compress a sequence of values into a one-line bar chart.

    Parameters
    ----------
    values : numpy.ndarray
        One-dimensional values, e.g. one norm per residue.
    width : int, default 24
        Number of characters; capped at ``len(values)``.

    Returns
    -------
    str
        A string of :data:`SPARK` block characters.
    """
    chunks = np.array_split(values, min(width, len(values)))
    means = np.array([chunk.mean() for chunk in chunks])
    return "".join(SPARK[index] for index in scale(means, len(SPARK)))


def downsample(matrix: np.ndarray, height: int, width: int) -> np.ndarray:
    """Average a matrix down to at most ``height`` rows and ``width`` columns.

    Parameters
    ----------
    matrix : numpy.ndarray
        Array of shape ``(n_residues, n_dimensions)``.
    height : int
        Maximum number of output rows (residue blocks).
    width : int
        Maximum number of output columns (dimension blocks).

    Returns
    -------
    numpy.ndarray
        Array of shape ``(min(height, n_residues), min(width, n_dimensions))``.
    """
    row_blocks = np.array_split(matrix, min(height, matrix.shape[0]), axis=0)
    row_means = [block.mean(axis=0) for block in row_blocks]
    n_columns = min(width, matrix.shape[1])
    return np.stack(
        [np.array([piece.mean() for piece in np.array_split(row, n_columns)]) for row in row_means]
    )


def print_table(output_dir: Path, limit: int | None) -> None:
    """Print one row per protein: length, value range and a per-residue norm profile.

    Parameters
    ----------
    output_dir : Path
        Directory holding the embeddings.
    limit : int or None
        Number of proteins to show; ``None`` shows all of them.
    """
    rows = read_metadata(output_dir)
    shown = rows if limit is None else rows[:limit]
    print(f"\nProtT5-XL-UniRef50 · {len(rows)} proteins · {output_dir}\n")
    header = f"{'p_id':<22}{'len':>5}{'dim':>6}{'mean':>9}{'std':>8}{'min':>8}{'max':>8}"
    print(f"{header}  per-residue norm")
    print("-" * 100)
    for row in shown:
        matrix = load_embedding(output_dir, row["p_id"])
        norms = np.linalg.norm(matrix, axis=1)
        print(
            f"{row['p_id']:<22}{matrix.shape[0]:>5}{matrix.shape[1]:>6}"
            f"{matrix.mean():>9.4f}{matrix.std():>8.4f}{matrix.min():>8.3f}{matrix.max():>8.3f}"
            f"  {sparkline(norms)}"
        )
    if limit is not None and len(rows) > limit:
        print(f"... {len(rows) - limit} more (use --all)")
    print()


def print_heatmap(output_dir: Path, name: str, width: int = 64, height: int = 24) -> None:
    """Print one protein's matrix as a block of shading characters.

    Parameters
    ----------
    output_dir : Path
        Directory holding the embeddings.
    name : str
        RBP label (``FUS``) or full id (``HUMAN_FUS``).
    width : int, default 64
        Number of columns, i.e. dimension blocks.
    height : int, default 24
        Number of rows, i.e. residue blocks.

    Raises
    ------
    SystemExit
        If no embedding of that name exists in ``output_dir``.
    """
    ids = [row["p_id"] for row in read_metadata(output_dir)]
    p_id = name if name in ids else f"HUMAN_{name}"
    if p_id not in ids:
        raise SystemExit(f"No embedding for {name!r} in {output_dir}. Known ids: {', '.join(ids)}")

    matrix = load_embedding(output_dir, p_id)
    grid = downsample(matrix, height, width)
    low, high = (float(value) for value in np.quantile(grid, [0.02, 0.98]))
    shades = scale(np.clip(grid, low, high), len(SHADE))

    n_columns = grid.shape[1]
    axis = f"dimensions 0 -> {matrix.shape[1] - 1}"
    print(f"\n{p_id}: {matrix.shape[0]} residues x {matrix.shape[1]} dimensions")
    print(f"{'':>10}|{axis:^{n_columns}}|")
    print(f"{'':>10}+{'-' * n_columns}+")
    step = matrix.shape[0] / grid.shape[0]
    for index, line in enumerate(shades):
        label = f"res {int(index * step):>4}"
        print(f"{label:>10}|" + "".join(SHADE[value] for value in line) + "|")
    print(f"{'':>10}+{'-' * n_columns}+")
    print(f"{'':>10} low {SHADE.strip()} high   (clipped to {low:+.2f} .. {high:+.2f})\n")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse the command line.

    Parameters
    ----------
    argv : list of str, optional
        Arguments to parse; ``None`` reads ``sys.argv``.

    Returns
    -------
    argparse.Namespace
        Parsed options.
    """
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--all", action="store_true", help="every protein, not just the first 15")
    parser.add_argument("--map", metavar="RBP", help="ASCII heatmap of one protein, e.g. FUS")
    parser.add_argument(
        "--dir",
        metavar="PATH",
        type=Path,
        help="embedding directory (default: cfg.embedding.output_dir)",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    """Print the table or the heatmap, depending on the flags.

    Parameters
    ----------
    argv : list of str, optional
        Arguments to parse; ``None`` reads ``sys.argv``.
    """
    args = parse_args(argv)
    output_dir = args.dir or default_output_dir()
    if args.map:
        print_heatmap(output_dir, args.map)
    else:
        print_table(output_dir, None if args.all else 15)


if __name__ == "__main__":
    main()
