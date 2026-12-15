#!/usr/bin/env python3
"""Compare CORAL direct and cached-protein prediction CSVs on identical pairs.

This is an inference-parity diagnostic, not a reproduction of the paper's
fold-specific benchmark: it evaluates whichever checkpoint generated both
files. It fails when pair order, labels, or probabilities disagree.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import accuracy_score, average_precision_score, balanced_accuracy_score, f1_score, roc_auc_score


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--direct", type=Path, required=True)
    parser.add_argument("--cached", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    # Equivalent float32 execution paths can differ by about one ULP after
    # cached-state serialization; 2e-6 is still far below decision resolution.
    parser.add_argument("--atol", type=float, default=2e-6)
    return parser.parse_args()


def classification_metrics(frame: pd.DataFrame) -> dict[str, float]:
    labels = frame["true_label"].to_numpy()
    probabilities = frame["interaction_probability"].to_numpy()
    predictions = frame["prediction"].to_numpy()
    return {
        "accuracy": float(accuracy_score(labels, predictions)),
        "balanced_accuracy": float(balanced_accuracy_score(labels, predictions)),
        "f1_macro": float(f1_score(labels, predictions, average="macro", labels=[0, 1], zero_division=0)),
        "auroc": float(roc_auc_score(labels, probabilities)),
        "auprc": float(average_precision_score(labels, probabilities)),
    }


def main() -> None:
    args = parse_args()
    direct = pd.read_csv(args.direct)
    cached = pd.read_csv(args.cached)
    required = {"RNA_id", "Protein_id", "true_label", "prediction", "interaction_probability"}
    for name, frame in (("direct", direct), ("cached", cached)):
        missing = required - set(frame)
        if missing:
            raise ValueError(f"{name} output missing {sorted(missing)}")
    keys = ["RNA_id", "Protein_id", "true_label"]
    if not direct[keys].equals(cached[keys]):
        raise ValueError("direct and cached outputs do not contain identical ordered pairs and labels")
    delta = np.abs(direct["interaction_probability"].to_numpy() - cached["interaction_probability"].to_numpy())
    prediction_disagreements = int((direct["prediction"].to_numpy() != cached["prediction"].to_numpy()).sum())
    result = {
        "n_pairs": len(direct),
        "atol": args.atol,
        "max_abs_probability_delta": float(delta.max(initial=0.0)),
        "mean_abs_probability_delta": float(delta.mean()) if len(delta) else 0.0,
        "prediction_disagreements": prediction_disagreements,
        "within_tolerance": bool(np.all(delta <= args.atol) and prediction_disagreements == 0),
        "direct_metrics": classification_metrics(direct),
        "cached_metrics": classification_metrics(cached),
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    if not result["within_tolerance"]:
        raise AssertionError(f"cached path differs from direct path: {result}")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
