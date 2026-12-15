#!/usr/bin/env python3
"""Evaluate frozen RNA-LM CORAL eCLIP score Parquets with standard metrics."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from analyze_attention_profile_classification import METRICS, gene_bootstrap, summary_row


REQUIRED_COLUMNS = ("label", "gene_id")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--threshold", type=float, default=0.5)
    parser.add_argument("--n-bootstrap", type=int, default=1_000)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument(
        "--probability-column", default="rna_fm_coral_probability",
        help="Probability column emitted by the selected frozen RNA-LM inference run.",
    )
    return parser.parse_args()


def read_rbp(rbp_dir: Path, probability_column: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    path = rbp_dir / "scores.parquet"
    if not path.is_file():
        raise ValueError(f"{rbp_dir}: missing scores.parquet")
    available = set(pq.ParquetFile(path).schema_arrow.names)
    required = set(REQUIRED_COLUMNS) | {probability_column}
    missing = required - available
    if missing:
        raise ValueError(f"{path}: missing required columns {sorted(missing)}")
    frame = pq.read_table(path, columns=[*REQUIRED_COLUMNS, probability_column]).to_pandas()
    labels = frame["label"].to_numpy(dtype=np.int8)
    probabilities = frame[probability_column].to_numpy(dtype=float)
    genes = frame["gene_id"].fillna("<missing>").to_numpy(dtype=str)
    if not np.isin(labels, (0, 1)).all() or len(np.unique(labels)) != 2:
        raise ValueError(f"{rbp_dir}: label must contain both binary classes")
    if not np.isfinite(probabilities).all() or ((probabilities < 0) | (probabilities > 1)).any():
        raise ValueError(f"{rbp_dir}: RNA-FM probabilities must be finite and in [0, 1]")
    return labels, probabilities, genes


def write_report(
    table: pd.DataFrame, output: Path, threshold: float, n_bootstrap: int, probability_column: str,
) -> None:
    aggregate = table.loc[table["scope"] != "per_rbp"].drop(
        columns=[column for column in table if column.endswith(("_ci_low", "_ci_high"))], errors="ignore",
    )
    report = [
        "# Frozen RNA-LM CORAL eCLIP classification metrics", "",
        f"Probability column: `{probability_column}`.",
        f"Fixed probability threshold: `{threshold:g}`.",
        f"Per-RBP 95% confidence intervals: gene-cluster bootstrap with {n_bootstrap:,} replicates.", "",
        "## Aggregate results", "", "```csv",
        aggregate.to_csv(index=False, float_format="%.4f").strip(), "```", "",
        "Macro-RBP is the unweighted mean over RBPs; pooled-windows weights every eCLIP window equally.",
    ]
    (output / "report.md").write_text("\n".join(report) + "\n", encoding="utf-8")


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
    rows, all_labels, all_probabilities = [], [], []
    for rbp_dir in rbp_dirs:
        labels, probabilities, genes = read_rbp(rbp_dir, args.probability_column)
        row = summary_row("per_rbp", rbp_dir.name, labels, probabilities, args.threshold)
        for metric, (low, high) in gene_bootstrap(labels, probabilities, genes, args.threshold, args.n_bootstrap, rng).items():
            row[f"{metric}_ci_low"] = low
            row[f"{metric}_ci_high"] = high
        rows.append(row)
        all_labels.append(labels)
        all_probabilities.append(probabilities)
    per_rbp = pd.DataFrame(rows)
    macro = {"scope": "macro_rbp", "rbp": "all", "n_windows": int(per_rbp.n_windows.sum()),
             "n_positive": int(per_rbp.n_positive.sum()), "n_negative": int(per_rbp.n_negative.sum())}
    macro.update({metric: float(per_rbp[metric].mean()) for metric in METRICS})
    pooled = summary_row("pooled_windows", "all", np.concatenate(all_labels), np.concatenate(all_probabilities), args.threshold)
    table = pd.concat([per_rbp, pd.DataFrame([macro, pooled])], ignore_index=True)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.output_dir / "metrics.csv", index=False)
    write_report(table, args.output_dir, args.threshold, args.n_bootstrap, args.probability_column)
    print(f"Wrote {len(per_rbp)} per-RBP rows to {args.output_dir / 'metrics.csv'}")


if __name__ == "__main__":
    main()
