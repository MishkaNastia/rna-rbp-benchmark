"""Flatten the MuSIC score and history files into the tracked CSVs in ``figures/``.

Level 2 step: it reads the lab results tree (``$RNA_BENCHMARK_ROOT/results/music``), which is
not distributed, and writes the four ``figures/05_music_*.csv`` files that every MuSIC table
and figure is drawn from. Run it from the repository root after a new scoring run::

    python scripts/music/export_results.py

Inputs per model (``score.py`` and ``train.py`` outputs)::

    results/music/<model>/heldout_scores[_control].json   held-out metrics, real and permuted
    results/music/<model>/history.json                    one entry per epoch
    results/music/diagnostics/gpool_5k_pretrain/history.json   first phase of gpool_5k
    predictions/music/<model>/heldout_predictions.npz      per-window scores, by position
    predictions/music/heldout_windows.parquet              each position's window and region
                                                           (scripts/music/align_predictions.py)

For ``gpool_5k`` the file with the permutation control (``heldout_scores_control.json``) is
used. It is a second scoring pass of the same checkpoint, and it is the one the saved
per-window predictions (``predictions/music/gpool_5k``) belong to; the first pass
(``heldout_scores.json``) differs from it by at most 1e-4 in any averaged metric.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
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
#: Transcript regions of the site table's ``region_col``, in display order.
REGIONS = ("five_prime_UTR", "CDS", "three_prime_UTR", "intron")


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


def export_regions(predictions: Path, out: Path) -> None:
    """AUROC and AUPRC per model, RBP and transcript region: ``05_music_regions.csv``.

    Negatives were drawn region-matched (each RBP has as many negatives as positives in every
    region), so a region's AUROC compares sites with sites of the same region. Metrics come
    from :func:`src.music.train_loop.per_rbp_metrics`, as in ``score.py``; real proteins only.
    Every (RBP, region) pair is written with its support, however small: the figure decides
    what to show.
    """
    import numpy as np

    sys.path.insert(0, str(REPO))
    from src.music.train_loop import per_rbp_metrics

    win = pd.read_parquet(predictions / "heldout_windows.parquet").sort_values("position")
    rows = []
    for name, folder, _ in MODELS:
        z = np.load(predictions / folder / "heldout_predictions.npz")
        rbps = [str(r) for r in z["rbps"]]
        if not (
            np.array_equal(z["y"], win["label"])
            and np.array_equal(np.array(rbps)[z["rbp_ids"]], win["rbp"])
        ):
            raise SystemExit(f"{folder}: predictions and heldout_windows.parquet disagree")
        for region in REGIONS:
            m = (win["region"] == region).to_numpy()
            for rbp, v in per_rbp_metrics(z["y"][m], z["real"][m], z["rbp_ids"][m], rbps).items():
                rows.append(
                    {
                        "model": name,
                        "region": region,
                        "rbp": rbp,
                        "auroc": v["auroc"],
                        "auprc": v["auprc"],
                        "n_windows": v["n"],
                        "n_positives": v["positives"],
                    }
                )
    pd.DataFrame(rows).to_csv(out / "05_music_regions.csv", index=False, float_format="%.6f")
    print(f"05_music_regions.csv: {len(rows)} rows")


if __name__ == "__main__":
    root = Path(os.environ.get("RNA_BENCHMARK_ROOT", Path.home() / "rna_benchmark"))
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results", type=Path, default=root / "results" / "music")
    ap.add_argument("--predictions", type=Path, default=root / "predictions" / "music")
    ap.add_argument("--out", type=Path, default=REPO / "figures")
    args = ap.parse_args()
    export(args.results, args.out)
    export_regions(args.predictions, args.out)
