#!/usr/bin/env python3
"""Summarize CORAL classification metrics across RNA window lengths.

Input directories must be the outputs of
``analyze_attention_profile_classification.py`` (one ``metrics.csv`` per
length). The script preserves per-RBP rows and estimates paired RBP trends per
doubling of RNA sequence length.
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


METRICS = ("accuracy", "balanced_accuracy", "f1_macro", "auroc", "auprc")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--metrics-dir", type=Path, action="append", required=True,
                        help="One eclip_l<length>_test_classification_metrics directory; repeat for each length.")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--n-bootstrap", type=int, default=10_000)
    parser.add_argument("--seed", type=int, default=42)
    return parser.parse_args()


def length_from_path(path: Path) -> int:
    match = re.search(r"eclip_l(\d+)_test_classification_metrics", path.name)
    if not match:
        raise ValueError(f"Cannot infer sequence length from {path.name}; expected eclip_l<length>_test_classification_metrics")
    return int(match.group(1))


def per_rbp_slopes(table: pd.DataFrame, metric: str) -> np.ndarray:
    """One least-squares slope per RBP, measured per doubling in sequence length."""
    slopes = []
    for _, group in table.groupby("rbp"):
        if len(group) != table["length"].nunique():
            continue
        slopes.append(float(np.polyfit(np.log2(group["length"]), group[metric], 1)[0]))
    return np.asarray(slopes)


def bootstrap_mean_ci(values: np.ndarray, n_bootstrap: int, rng: np.random.Generator) -> tuple[float, float]:
    if not len(values) or not n_bootstrap:
        return (np.nan, np.nan)
    sample = rng.integers(0, len(values), size=(n_bootstrap, len(values)))
    means = values[sample].mean(axis=1)
    return tuple(float(x) for x in np.percentile(means, [2.5, 97.5]))


def main() -> None:
    args = parse_args()
    if args.n_bootstrap < 0:
        raise ValueError("--n-bootstrap must be non-negative")
    frames = []
    aggregate = []
    for directory in args.metrics_dir:
        length = length_from_path(directory)
        table = pd.read_csv(directory / "metrics.csv")
        required = {"scope", "rbp", *METRICS}
        if missing := required - set(table):
            raise ValueError(f"{directory / 'metrics.csv'} missing {sorted(missing)}")
        per_rbp = table.loc[table["scope"] == "per_rbp"].copy()
        per_rbp.insert(0, "length", length)
        frames.append(per_rbp)
        aggregate.append(table.loc[table["scope"].isin(["macro_rbp", "pooled_windows"]), ["scope", *METRICS]].assign(length=length))

    per_rbp = pd.concat(frames, ignore_index=True).sort_values(["length", "rbp"])
    complete_rbps = per_rbp.groupby("rbp")["length"].nunique()
    complete_rbps = complete_rbps[complete_rbps == per_rbp["length"].nunique()].index
    paired = per_rbp.loc[per_rbp["rbp"].isin(complete_rbps)].copy()
    rng = np.random.default_rng(args.seed)
    relationships = []
    for metric in METRICS:
        slopes = per_rbp_slopes(paired, metric)
        low, high = bootstrap_mean_ci(slopes, args.n_bootstrap, rng)
        macro_by_length = paired.groupby("length")[metric].mean().sort_index()
        rho, p_value = spearmanr(np.log2(macro_by_length.index), macro_by_length.to_numpy())
        relationships.append({
            "metric": metric,
            "n_paired_rbps": len(slopes),
            "mean_change_per_doubling": float(slopes.mean()),
            "mean_change_ci_low": low,
            "mean_change_ci_high": high,
            "macro_spearman_rho": float(rho),
            "macro_spearman_p_value": float(p_value),
        })

    args.output_dir.mkdir(parents=True, exist_ok=True)
    per_rbp.to_csv(args.output_dir / "per_rbp_by_length.csv", index=False)
    pd.concat(aggregate, ignore_index=True).sort_values(["length", "scope"]).to_csv(args.output_dir / "aggregate_by_length.csv", index=False)
    relationship_table = pd.DataFrame(relationships)
    relationship_table.to_csv(args.output_dir / "length_relationship.csv", index=False)
    report = [
        "# CORAL eCLIP sequence-length comparison",
        "",
        f"Lengths: {', '.join(map(str, sorted(per_rbp['length'].unique())))} nt.",
        f"Paired RBPs: {len(complete_rbps)}.",
        "",
        "`mean_change_per_doubling` is the average within-RBP metric change when sequence length doubles; its 95% CI is bootstrapped over RBPs.",
        "",
        "```csv",
        relationship_table.to_csv(index=False, float_format="%.6f").strip(),
        "```",
    ]
    (args.output_dir / "report.md").write_text("\n".join(report) + "\n", encoding="utf-8")
    print(f"Wrote length comparison for {len(complete_rbps)} RBPs to {args.output_dir}")


if __name__ == "__main__":
    main()
