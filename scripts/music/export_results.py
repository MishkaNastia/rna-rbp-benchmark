"""Flatten the MuSIC score and history files into the tracked CSVs in ``figures/``.

Level 2 step: it reads the lab results tree (``$RNA_BENCHMARK_ROOT/results/music``), which is
not distributed, and writes the four ``figures/05_music_*.csv`` files that every MuSIC table
and figure is drawn from. Run it from the repository root after a new scoring run::

    python scripts/music/export_results.py

Inputs per model (``score.py`` and ``train.py`` outputs)::

    results/music/<model>/heldout_scores[_control].json   held-out metrics, real and permuted
    results/music/<model>/history.json                    one entry per epoch
    results/music/diagnostics/gpool_5k_pretrain/history.json   first phase of gpool_5k

For ``gpool_5k`` the file with the permutation control (``heldout_scores_control.json``) is
used. It is a second scoring pass of the same checkpoint, and it is the one the saved
per-window predictions (``predictions/music/gpool_5k``) belong to; the first pass
(``heldout_scores.json``) differs from it by at most 1e-4 in any averaged metric.
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[2]

# Display name, folder, score file. The order is the order of every table and figure.
MODELS = (
    ("gpool 5k", "gpool_5k", "heldout_scores_control.json"),
    ("centre 5k", "centre_5k", "heldout_scores.json"),
    ("centre 20k", "centre_20k", "heldout_scores.json"),
)
# The training curve behind each published checkpoint. gpool 5k ran in two phases: upstream's
# warm-up schedule until early stopping, then a cosine fine-tune from the best epoch.
CURVES = (
    ("gpool 5k", "pretrain", "diagnostics/gpool_5k_pretrain"),
    ("gpool 5k", "finetune", "gpool_5k"),
    ("centre 5k", "train", "centre_5k"),
    ("centre 20k", "train", "centre_20k"),
)
VARIANTS = (("real", None), ("permuted", "identity_control"))
METRICS = ("auroc", "auprc", "balanced_accuracy", "f1_macro")


def blocks(doc):
    """Yield (variant, block) for the real and, when scored, the permuted protein inputs."""
    for variant, key in VARIANTS:
        if key is None:
            yield variant, doc
        elif key in doc:
            yield variant, doc[key]


def export(results: Path, out: Path) -> None:
    per_rbp, headline, calibration, curves = [], [], [], []
    for name, folder, file in MODELS:
        doc = json.loads((results / folder / file).read_text())
        for variant, block in blocks(doc):
            for rbp, m in sorted(block["per_rbp"].items()):
                per_rbp.append(
                    {"model": name, "variant": variant, "rbp": rbp}
                    | {k: m[k] for k in METRICS}
                    | {"n_windows": m["n"], "n_positives": m["positives"]}
                )
            h = block["headline"]
            headline.append(
                {
                    "model": name,
                    "variant": variant,
                    "auroc": h["avg_auroc_over_rbps"],
                    "auprc": h["avg_auprc_over_rbps"],
                    "balanced_accuracy": h["avg_balanced_accuracy_over_rbps"],
                    "f1_macro": h["avg_f1_macro_over_rbps"],
                    "auroc_pooled": h["auroc_pooled_all_windows"],
                    "n_rbps": h["rbps_averaged"]["of"],
                    "n_windows": h["windows_scored"],
                }
            )
            if "calibration" in block:
                c = block["calibration"]
                calibration.append(
                    {
                        "model": name,
                        "variant": variant,
                        "balanced_accuracy_at_0.5": h["avg_balanced_accuracy_over_rbps"],
                        "shared_threshold": c["shared_threshold"],
                        "balanced_accuracy_at_shared": c["avg_balanced_accuracy_at_shared"],
                        "balanced_accuracy_at_per_rbp_optimum": c[
                            "avg_balanced_accuracy_at_per_rbp_optimum"
                        ],
                    }
                )
    for name, phase, folder in CURVES:
        for epoch in json.loads((results / folder / "history.json").read_text()):
            curves.append({"model": name, "phase": phase} | epoch)

    for rows, stem in [
        (per_rbp, "per_rbp"),
        (headline, "headline"),
        (calibration, "calibration"),
        (curves, "training"),
    ]:
        pd.DataFrame(rows).to_csv(out / f"05_music_{stem}.csv", index=False, float_format="%.6f")
        print(f"05_music_{stem}.csv: {len(rows)} rows")


if __name__ == "__main__":
    root = Path(os.environ.get("RNA_BENCHMARK_ROOT", Path.home() / "rna_benchmark"))
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results", type=Path, default=root / "results" / "music")
    ap.add_argument("--out", type=Path, default=REPO / "figures")
    args = ap.parse_args()
    export(args.results, args.out)
