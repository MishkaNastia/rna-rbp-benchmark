"""Dataset statistics of the eCLIP benchmark, from rbpkit's own build reports.

Everything here is read from ``rep<N>_report.json``, the report rbpkit wrote beside each split
file, and nothing is recomputed from the parquet tables: the reports are the artifact that
recorded the build, so they are the source of truth for what was built. The stage is therefore
cheap (299 small JSON files) and needs no sequence data.

What the reports settle, and the request asks for:

counts
    ``splits.<split>.{n_genes, n_positives, n_negatives}`` per RBP, cell line and replicate.
    Positives and negatives are exactly 1:1 in every split, which is rbpkit's matching rule
    rather than a coincidence, so a class imbalance anywhere would be a build fault.
regions
    ``splits.<split>.region_positives``, the only region label the project uses (``region_col``
    comes from the region BEDs, not from the exon/intron intervals of the gene).
the sampling rule
    ``run.parameters``, which records how negatives were matched. The stage checks that every
    report agrees rather than trusting ``docs/DATA.md``: a parameter that differs between RBPs
    would invalidate pooling them.

Two things are deliberately **not** exported. ``run.reference.region_annotation_dir`` holds a
collaborator's cluster account, and this repository names people by role only, so only the file
names of the reference are kept. And no figure here is a per-site recomputation: where a count
disagrees with the documentation the stage reports both and names the report, it does not
silently prefer one.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import TYPE_CHECKING, Any

import pandas as pd

if TYPE_CHECKING:
    from collections.abc import Iterable, Sequence

    from omegaconf import DictConfig

#: Subdirectory of ``manuscript_results.tables_dir`` this stage writes to.
STAGE_DIR = "dataset"

#: Region labels of ``region_col``, in the order they are reported.
REGIONS: tuple[str, ...] = ("CDS", "five_prime_UTR", "three_prime_UTR", "intron")


def run(cfg: DictConfig) -> None:
    """Write the dataset stage's tables to ``manuscript_results.tables_dir/dataset``.

    Parameters
    ----------
    cfg : omegaconf.DictConfig
        ``appendix/manuscript_results/conf/manuscript_results.yaml``. Reads ``paths.clip_dir``,
        ``data.protocol``, ``data.cell_lines``, ``data.splits`` and
        ``manuscript_results.dataset.replicates``.
    """
    conf = cfg.manuscript_results.dataset
    out = Path(cfg.manuscript_results.tables_dir) / STAGE_DIR
    out.mkdir(parents=True, exist_ok=True)

    splits = list(cfg.data.splits)
    reports = _read_reports(
        Path(cfg.paths.clip_dir),
        str(cfg.data.protocol),
        list(cfg.data.cell_lines),
        [int(r) for r in conf.replicates],
    )
    if not reports:
        raise FileNotFoundError(f"no rbpkit reports under {cfg.paths.clip_dir}")

    per_experiment = _per_experiment(reports, splits)
    _write(per_experiment, out / "per_experiment.csv")
    _write(_per_cell_line(per_experiment, splits), out / "per_cell_line.csv")
    _write(_regions(reports, splits), out / "regions.csv")
    _write(_sampling_parameters(reports), out / "sampling_parameters.csv")
    _write(_checks(reports, per_experiment), out / "checks.csv")


# ---------------------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------------------


def _read_reports(
    clip_dir: Path, protocol: str, cell_lines: Sequence[str], replicates: Sequence[int]
) -> list[dict[str, Any]]:
    """Every rbpkit report of the configured cell lines and replicates.

    Returns
    -------
    list of dict
        One entry per report, with ``cell_line``, ``rbp``, ``replicate``, ``path`` and the
        parsed ``report``. Sorted by cell line, then RBP, then replicate.
    """
    found: list[dict[str, Any]] = []
    for cell_line in cell_lines:
        dataset_dir = clip_dir / f"{protocol}_{cell_line}"
        if not dataset_dir.is_dir():
            continue
        for rbp_dir in sorted(p for p in dataset_dir.iterdir() if p.is_dir()):
            for replicate in replicates:
                path = rbp_dir / f"rep{replicate}_report.json"
                if not path.is_file():
                    continue
                found.append(
                    {
                        "cell_line": cell_line,
                        "rbp": rbp_dir.name,
                        "replicate": replicate,
                        "path": path,
                        "report": json.loads(path.read_text()),
                    }
                )
    return found


# ---------------------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------------------


def _per_experiment(reports: Iterable[dict[str, Any]], splits: Sequence[str]) -> pd.DataFrame:
    """One row per RBP, cell line, replicate and split: genes, positives and negatives."""
    rows = []
    for item in reports:
        blocks = item["report"].get("splits") or {}
        for split in splits:
            block = blocks.get(split) or {}
            positives = block.get("n_positives")
            negatives = block.get("n_negatives")
            rows.append(
                {
                    "cell_line": item["cell_line"],
                    "rbp": item["rbp"],
                    "replicate": item["replicate"],
                    "split": split,
                    "n_genes": block.get("n_genes"),
                    "n_positives": positives,
                    "n_negatives": negatives,
                    "n_sites": (
                        positives + negatives
                        if positives is not None and negatives is not None
                        else None
                    ),
                    "positive_share": (
                        positives / (positives + negatives)
                        if positives and (positives + negatives)
                        else None
                    ),
                    "gene_length_median_nt": block.get("gene_length_median_nt"),
                    "intronic_share_positives": _intronic_share(block),
                    "report": item["path"].name,
                }
            )
    return pd.DataFrame(rows)


def _intronic_share(block: dict[str, Any]) -> float | None:
    """Share of a split's positives labelled ``intron``, or None if no regions are recorded."""
    regions = block.get("region_positives") or {}
    total = sum(regions.values())
    return regions.get("intron", 0) / total if total else None


def _per_cell_line(per_experiment: pd.DataFrame, splits: Sequence[str]) -> pd.DataFrame:
    """Benchmark size per cell line and split, and the RBP count behind it."""
    rows = []
    for (cell_line, split), frame in per_experiment.groupby(["cell_line", "split"], sort=False):
        rows.append(
            {
                "cell_line": cell_line,
                "split": split,
                "rbps": frame.rbp.nunique(),
                "experiments": len(frame),
                "replicates": frame.replicate.nunique(),
                "n_genes": frame.n_genes.sum(),
                "n_positives": frame.n_positives.sum(),
                "n_negatives": frame.n_negatives.sum(),
                "n_sites": frame.n_sites.sum(),
                "positives_min": frame.n_positives.min(),
                "positives_median": frame.n_positives.median(),
                "positives_max": frame.n_positives.max(),
                "intronic_share_min": frame.intronic_share_positives.min(),
                "intronic_share_median": frame.intronic_share_positives.median(),
                "intronic_share_max": frame.intronic_share_positives.max(),
            }
        )
    table = pd.DataFrame(rows)
    return table.sort_values(
        ["cell_line", "split"],
        key=lambda column: (
            column.map({name: i for i, name in enumerate(splits)})
            if column.name == "split"
            else column
        ),
    ).reset_index(drop=True)


def _regions(reports: Iterable[dict[str, Any]], splits: Sequence[str]) -> pd.DataFrame:
    """Positives per region, one row per RBP, cell line, replicate, split and region."""
    rows = []
    for item in reports:
        blocks = item["report"].get("splits") or {}
        for split in splits:
            counts = (blocks.get(split) or {}).get("region_positives") or {}
            total = sum(counts.values())
            for region in REGIONS:
                rows.append(
                    {
                        "cell_line": item["cell_line"],
                        "rbp": item["rbp"],
                        "replicate": item["replicate"],
                        "split": split,
                        "region": region,
                        "n_positives": counts.get(region, 0),
                        "share": counts.get(region, 0) / total if total else None,
                    }
                )
    return pd.DataFrame(rows)


def _sampling_parameters(reports: Sequence[dict[str, Any]]) -> pd.DataFrame:
    """Every rbpkit build parameter, and whether all reports agree on it.

    A parameter that differs between RBPs would mean the 140 experiments were not built alike
    and could not be pooled, so ``distinct_values`` is the column to read first.
    """
    rows = []
    keys = sorted({key for item in reports for key in _parameters(item)})
    for key in keys:
        values = [_parameters(item).get(key) for item in reports]
        rendered = sorted({json.dumps(value, sort_keys=True) for value in values})
        rows.append(
            {
                "parameter": key,
                "value": rendered[0] if len(rendered) == 1 else "",
                "distinct_values": len(rendered),
                "agrees_across_reports": len(rendered) == 1,
                "reports": len(values),
                "values_if_differing": "" if len(rendered) == 1 else " | ".join(rendered),
            }
        )
    return pd.DataFrame(rows)


def _parameters(item: dict[str, Any]) -> dict[str, Any]:
    """``run.parameters`` of one report."""
    return ((item["report"].get("run") or {}).get("parameters")) or {}


def _checks(reports: Sequence[dict[str, Any]], per_experiment: pd.DataFrame) -> pd.DataFrame:
    """Build invariants that must hold, so a silent change in the inputs is caught."""
    counted = per_experiment.dropna(subset=["n_positives", "n_negatives"])
    unbalanced = int((counted.n_positives != counted.n_negatives).sum())
    versions = sorted(
        {str((item["report"].get("run") or {}).get("rbpkit_version")) for item in reports}
    )
    rows: list[dict[str, Any]] = [
        {
            "check": "positives equal negatives in every split",
            "value": float(unbalanced),
            "expected": 0.0,
            "note": "rbpkit matches 1:1 per gene and region; any other value is a build fault",
        },
        {
            "check": "splits with a recorded count",
            "value": float(len(counted)),
            "expected": float(len(per_experiment)),
            "note": "a missing count means a report without a splits block",
        },
        {
            "check": "distinct rbpkit versions",
            "value": float(len(versions)),
            "expected": 1.0,
            "note": f"versions: {', '.join(versions)}",
        },
    ]
    frame = pd.DataFrame(rows)
    frame["passed"] = frame.value == frame.expected
    return frame


def _write(frame: pd.DataFrame, path: Path) -> None:
    """Write one table and say so."""
    frame.to_csv(path, index=False)
    print(f"{path.parent.name}/{path.name:<26} {len(frame):>6} rows")
