#!/usr/bin/env python3
"""Evaluate CORAL eCLIP test-window classification outputs.

Reads the Parquet shards written by ``predict_window_attention_profiles.py``
and reports Accuracy, balanced accuracy, macro-F1, AUROC, and AUPRC from
``interaction_probability`` versus ``label``.  Metrics are written per RBP,
as an unweighted macro-average over RBPs, and pooled over all windows.

Example:
    python scripts/analyze_attention_profile_classification.py \
        --results-dir /path/to/eclip_l201_test_attention_profiles \
        --output-dir results/eclip_l201_classification_metrics
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from sklearn.metrics import (
    accuracy_score,
    average_precision_score,
    balanced_accuracy_score,
    f1_score,
    roc_auc_score,
)


METRICS = ("accuracy", "balanced_accuracy", "f1_macro", "auroc", "auprc")
REQUIRED_COLUMNS = ("label", "interaction_probability", "gene_id")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument(
        "--threshold", type=float, default=0.5,
        help="Fixed probability threshold for Accuracy, balanced accuracy, and macro-F1 (default: 0.5).",
    )
    parser.add_argument(
        "--n-bootstrap", type=int, default=1_000,
        help="Gene-cluster bootstrap replicates for per-RBP 95%% CIs; set to 0 to skip (default: 1000).",
    )
    parser.add_argument("--seed", type=int, default=42)
    return parser.parse_args()


def metric_values(labels: np.ndarray, probabilities: np.ndarray, threshold: float) -> dict[str, float]:
    """Compute requested metrics; labels must contain both binary classes."""
    predictions = probabilities >= threshold
    return {
        "accuracy": float(accuracy_score(labels, predictions)),
        "balanced_accuracy": float(balanced_accuracy_score(labels, predictions)),
        "f1_macro": float(f1_score(labels, predictions, average="macro", labels=[0, 1], zero_division=0)),
        "auroc": float(roc_auc_score(labels, probabilities)),
        "auprc": float(average_precision_score(labels, probabilities)),
    }


def read_rbp(rbp_dir: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    files = sorted(rbp_dir.glob("part-*.parquet"))
    if not files:
        raise ValueError(f"{rbp_dir}: no part-*.parquet files")
    parts = []
    for path in files:
        available = set(pq.ParquetFile(path).schema_arrow.names)
        missing = set(REQUIRED_COLUMNS) - available
        if missing:
            raise ValueError(f"{path}: missing required columns {sorted(missing)}")
        parts.append(pq.read_table(path, columns=list(REQUIRED_COLUMNS)).to_pandas())
    frame = pd.concat(parts, ignore_index=True)
    labels = frame["label"].to_numpy(dtype=np.int8)
    probabilities = frame["interaction_probability"].to_numpy(dtype=float)
    genes = frame["gene_id"].fillna("<missing>").to_numpy(dtype=str)
    if not np.isin(labels, (0, 1)).all() or len(np.unique(labels)) != 2:
        raise ValueError(f"{rbp_dir}: label must contain both binary classes")
    if not np.isfinite(probabilities).all() or ((probabilities < 0) | (probabilities > 1)).any():
        raise ValueError(f"{rbp_dir}: interaction_probability must be finite and in [0, 1]")
    return labels, probabilities, genes


def gene_bootstrap(
    labels: np.ndarray,
    probabilities: np.ndarray,
    genes: np.ndarray,
    threshold: float,
    n_bootstrap: int,
    rng: np.random.Generator,
) -> dict[str, tuple[float, float]]:
    """Percentile CIs after resampling genes, keeping each gene's windows together."""
    if not n_bootstrap:
        return {metric: (np.nan, np.nan) for metric in METRICS}
    unique_genes, inverse = np.unique(genes, return_inverse=True)
    rows_by_gene = [np.flatnonzero(inverse == gene) for gene in range(len(unique_genes))]
    draws = {metric: [] for metric in METRICS}
    for _ in range(n_bootstrap):
        sampled_genes = rng.integers(0, len(unique_genes), size=len(unique_genes))
        rows = np.concatenate([rows_by_gene[gene] for gene in sampled_genes])
        sampled_labels = labels[rows]
        if len(np.unique(sampled_labels)) < 2:
            continue
        for metric, value in metric_values(sampled_labels, probabilities[rows], threshold).items():
            draws[metric].append(value)
    if not all(draws.values()):
        return {metric: (np.nan, np.nan) for metric in METRICS}
    return {
        metric: tuple(float(value) for value in np.percentile(values, [2.5, 97.5]))
        for metric, values in draws.items()
    }


def summary_row(scope: str, rbp: str, labels: np.ndarray, probabilities: np.ndarray, threshold: float) -> dict[str, float | int | str]:
    row: dict[str, float | int | str] = {
        "scope": scope,
        "rbp": rbp,
        "n_windows": len(labels),
        "n_positive": int(labels.sum()),
        "n_negative": int((labels == 0).sum()),
    }
    row.update(metric_values(labels, probabilities, threshold))
    return row


def write_report(table: pd.DataFrame, output: Path, threshold: float, n_bootstrap: int) -> None:
    per_rbp = table.loc[table["scope"] == "per_rbp"]
    aggregate = table.loc[table["scope"] != "per_rbp"]
    lines = [
        "# CORAL eCLIP classification metrics",
        "",
        f"Fixed probability threshold: `{threshold:g}`.",
        f"Per-RBP 95% confidence intervals: gene-cluster bootstrap with {n_bootstrap:,} replicates.",
        "",
        "## Aggregate results",
        "",
        "```csv",
        aggregate.drop(columns=[column for column in aggregate if column.endswith(("_ci_low", "_ci_high"))]).to_csv(index=False, float_format="%.4f").strip(),
        "```",
        "",
        "## Per-RBP results",
        "",
        "```csv",
        per_rbp[["rbp", "n_windows", "n_positive", "n_negative", *METRICS]].to_csv(index=False, float_format="%.4f").strip(),
        "```",
        "",
        "Macro-RBP is the unweighted mean of per-RBP metrics. Pooled-windows treats every test window equally.",
    ]
    (output / "report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    args = parse_args()
    if not 0 < args.threshold < 1:
        raise ValueError("--threshold must be strictly between 0 and 1")
    if args.n_bootstrap < 0:
        raise ValueError("--n-bootstrap must be non-negative")
    rbp_dirs = sorted(path for path in args.results_dir.iterdir() if path.is_dir())
    if not rbp_dirs:
        raise ValueError(f"No RBP directories in {args.results_dir}")

    rng = np.random.default_rng(args.seed)
    rows: list[dict[str, float | int | str]] = []
    all_labels: list[np.ndarray] = []
    all_probabilities: list[np.ndarray] = []
    for rbp_dir in rbp_dirs:
        labels, probabilities, genes = read_rbp(rbp_dir)
        row = summary_row("per_rbp", rbp_dir.name, labels, probabilities, args.threshold)
        for metric, (low, high) in gene_bootstrap(labels, probabilities, genes, args.threshold, args.n_bootstrap, rng).items():
            row[f"{metric}_ci_low"] = low
            row[f"{metric}_ci_high"] = high
        rows.append(row)
        all_labels.append(labels)
        all_probabilities.append(probabilities)

    per_rbp = pd.DataFrame(rows)
    macro = {"scope": "macro_rbp", "rbp": "all", "n_windows": int(per_rbp.n_windows.sum()), "n_positive": int(per_rbp.n_positive.sum()), "n_negative": int(per_rbp.n_negative.sum())}
    macro.update({metric: float(per_rbp[metric].mean()) for metric in METRICS})
    pooled = summary_row("pooled_windows", "all", np.concatenate(all_labels), np.concatenate(all_probabilities), args.threshold)
    table = pd.concat([per_rbp, pd.DataFrame([macro, pooled])], ignore_index=True)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.output_dir / "metrics.csv", index=False)
    write_report(table, args.output_dir, args.threshold, args.n_bootstrap)
    print(f"Wrote {len(per_rbp)} per-RBP rows to {args.output_dir / 'metrics.csv'}")


if __name__ == "__main__":
    main()
