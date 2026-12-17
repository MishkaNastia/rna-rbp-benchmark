"""Copy the CORAL run outputs into the tracked result CSVs in ``figures/``. No inference.

Reads the lab results tree (not distributed) and writes:

* ``01_validation_history.csv``      per-epoch metrics of the four frozen-encoder heads (fold 256)
* ``01_validation_predictions.csv``  released checkpoint's predictions on public fold 2161
* ``01_validation_released.csv``     its metrics, computed from those predictions
* ``03_transfer_supplement.csv``     per-RBP and macro metrics of the eight eCLIP runs on each
                                     run's full scored population (gene-bootstrap intervals)

The matched-site file ``03_transfer_units.csv`` comes from ``analysis/rescore.py`` and the
context files from ``scripts/export_context_results.py``. Run from the repository root::

    python scripts/export_coral_results.py [--root $RNA_BENCHMARK_ROOT] [--out figures]
"""

import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "analysis"))
import metrics  # noqa: E402

# encoder key -> training run folder, relative to the root
HEADS = {
    "dnabert2": "CORAL/results/frozen_dnabert2_coral",
    "rna_fm": "CORAL/results/rna_fm_coral",
    "rinalmo_mega": "CORAL/results/frozen_rinalmo_mega_coral",
    "hydra_rna": "results/coral_hydra_rna",
}
FOLD = "componentwise_splits_60_80/fold_256/metrics.csv"
PARITY = "CORAL/results/public_componentwise_fold2161_final_checkpoint_parity/direct.csv"
# run name in the CSV -> eCLIP classification-metrics folder under CORAL/results
TRANSFER = {
    "eclip_released_coral_101": "eclip_l101",
    "eclip_released_coral_201": "eclip_l201",
    "eclip_released_coral_401": "eclip_l401",
    "eclip_released_coral_801": "eclip_l801",
    "eclip_released_coral_1001": "eclip_l1001",
    "eclip_dnabert2": "frozen_dnabert2_coral_eclip_l1001",
    "eclip_rinalmo": "frozen_rinalmo_mega_coral_eclip_l1001",
    "eclip_rnafm": "rna_fm_coral_eclip_l1001",
}


def validation(root):
    history = pd.concat(
        [pd.read_csv(root / folder / FOLD).assign(encoder=key) for key, folder in HEADS.items()],
        ignore_index=True,
    )
    scores = pd.read_csv(
        root / PARITY, usecols=["prediction", "interaction_probability", "true_label"]
    )
    y, p = scores.true_label.to_numpy(), scores.interaction_probability.to_numpy()
    w = np.ones(len(y))
    rates = metrics.class_rates(**metrics.confusion_counts(y, scores.prediction.to_numpy(), w))
    values = {
        "accuracy": rates["accuracy"],
        "balanced_accuracy": rates["balanced_accuracy"],
        "f1": rates["f1_pos"],
        "f1_macro": rates["macro_f1"],
        "mcc": rates["mcc"],
        "auroc": metrics.weighted_auroc(p, y, w),
        "auprc": metrics.weighted_average_precision(p, y, w),
    }
    released = pd.DataFrame(
        [{"model": "CORAL (released)", "metric": k, "value": float(v)} for k, v in values.items()]
    )
    return history, scores, released


def transfer(root):
    return pd.concat(
        [
            pd.read_csv(
                root / "CORAL/results" / f"{folder}_test_classification_metrics/metrics.csv"
            ).assign(run=run)
            for run, folder in TRANSFER.items()
        ],
        ignore_index=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--root",
        type=Path,
        default=Path(os.environ.get("RNA_BENCHMARK_ROOT", Path.home() / "rna_benchmark")),
    )
    parser.add_argument("--out", type=Path, default=REPO / "figures")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    history, scores, released = validation(args.root)
    for frame, name in [
        (history, "01_validation_history"),
        (scores, "01_validation_predictions"),
        (released, "01_validation_released"),
        (transfer(args.root), "03_transfer_supplement"),
    ]:
        frame.to_csv(args.out / f"{name}.csv", index=False)
        print(f"{name}.csv: {len(frame)} rows")
