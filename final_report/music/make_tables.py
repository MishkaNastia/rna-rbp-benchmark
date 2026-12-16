#!/usr/bin/env python
"""Export the MuSIC held-out scores and training curves as CSV tables.

The `heldout_scores.json` and `history.json` files under `results/` are the raw
output of `train_music_joint.py` and `score_heldout.py` and are nested;
`results/` is git-ignored, so they only exist on a machine that has run the lab
pipeline. This script flattens them into three CSVs under `data/`, which **are**
committed, so the report's numbers and the figure can be rebuilt from a bare
clone with no lab access.

Run it from the repository root after any new scoring run:

    python final_report/music/make_tables.py
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

# The definitive model names, and where each one's scores live. The order here is
# the order of the columns in the figure and of the rows in headline.csv.
MODELS: tuple[tuple[str, str], ...] = (
    ("gpool 5k", "results/music_gpool_5k/joint63_finetune/heldout_scores_control.json"),
    ("centre 5k", "results/music_centre_5k/joint63_centre/heldout_scores.json"),
    ("centre 20k", "results/music_centre_20k/joint63_centre_20k/heldout_scores.json"),
)

# The per-epoch training curve behind each published checkpoint. `gpool 5k` has
# two phases because it was trained at lr 1e-3 until it stopped improving and
# then resumed from its best epoch at lr 1e-4; the other two are single runs.
# The two diagnostic runs that produced no published checkpoint (a 32-epoch
# gpool control and an OOM-killed first attempt) are deliberately left out: the
# report does not cite them and they stay in the lab results tree.
CURVES: tuple[tuple[str, str, str], ...] = (
    ("gpool 5k", "pretrain", "results/music_gpool_5k/joint63/history.json"),
    ("gpool 5k", "finetune", "results/music_gpool_5k/joint63_finetune/history.json"),
    ("centre 5k", "train", "results/music_centre_5k/joint63_centre/history.json"),
    ("centre 20k", "train", "results/music_centre_20k/joint63_centre_20k/history.json"),
)

# The columns of history.json, in the order they are written to CSV.
CURVE_FIELDS: tuple[str, ...] = (
    "epoch",
    "train_loss",
    "train_auc",
    "val_loss",
    "val_auc",
    "seconds",
)

# The four metrics that exist per RBP. `auroc_pooled_all_windows` is deliberately
# absent: it is one number over every window at once and has no per-RBP value.
PER_RBP_METRICS: tuple[str, ...] = ("auroc", "auprc", "balanced_accuracy", "f1_macro")

HEADLINE_METRICS: tuple[str, ...] = (
    "avg_auroc_over_rbps",
    "auroc_pooled_all_windows",
    "avg_auprc_over_rbps",
    "avg_balanced_accuracy_over_rbps",
    "avg_f1_macro_over_rbps",
)


def write_per_rbp(scores: dict[str, dict], out: Path) -> int:
    """Write one row per (model, RBP) with the four per-RBP metrics.

    Parameters
    ----------
    scores
        Maps model name to its parsed score file.
    out
        Destination CSV.

    Returns
    -------
    int
        Number of data rows written.
    """
    rows = []
    for model, doc in scores.items():
        for rbp, met in sorted(doc["per_rbp"].items()):
            rows.append(
                {
                    "model": model,
                    "rbp": rbp,
                    **{k: f"{met[k]:.6f}" for k in PER_RBP_METRICS},
                    "n_windows": met["n"],
                    "n_positives": met["positives"],
                }
            )
    with out.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)


def write_headline(scores: dict[str, dict], out: Path) -> int:
    """Write one row per (model, variant) with the headline metrics and spread.

    The `identity_control` variant is the same model scored with the protein
    embeddings permuted between RBPs, which is what answers whether representing
    RBP identity explicitly contributes anything.

    Parameters
    ----------
    scores
        Maps model name to its parsed score file.
    out
        Destination CSV.

    Returns
    -------
    int
        Number of data rows written.
    """
    rows = []
    for model, doc in scores.items():
        variants = [("real", doc)]
        if "identity_control" in doc:
            variants.append(("identity_control", doc["identity_control"]))
        for variant, block in variants:
            spread = block.get("per_rbp_spread", {})
            rows.append(
                {
                    "model": model,
                    "variant": variant,
                    **{k: f"{block['headline'][k]:.6f}" for k in HEADLINE_METRICS},
                    "min_auroc": f"{spread.get('min_auroc', float('nan')):.6f}",
                    "median_auroc": f"{spread.get('median_auroc', float('nan')):.6f}",
                    "max_auroc": f"{spread.get('max_auroc', float('nan')):.6f}",
                    "n_rbps": block["headline"]["rbps_averaged"]["of"],
                    "n_windows": block["headline"]["windows_scored"],
                }
            )
    with out.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)


def write_curves(repo_root: Path, out: Path) -> int:
    """Write one row per (model, phase, epoch) of the training curves.

    This is the only committed record of how each model trained: which epoch was
    best, how far validation AUROC swings between consecutive epochs, and how
    long an epoch took.

    Parameters
    ----------
    repo_root
        Repository root, holding the git-ignored ``results/`` tree.
    out
        Destination CSV.

    Returns
    -------
    int
        Number of data rows written.

    Raises
    ------
    SystemExit
        If a history file named in :data:`CURVES` is missing.
    """
    rows = []
    for model, phase, rel in CURVES:
        path = repo_root / rel
        if not path.exists():
            raise SystemExit(f"missing history file for {model!r} ({phase}): {path}")
        for epoch in json.loads(path.read_text()):
            rows.append(
                {
                    "model": model,
                    "phase": phase,
                    "epoch": epoch["epoch"],
                    **{
                        k: f"{epoch[k]:.6f}"
                        for k in CURVE_FIELDS
                        if k != "epoch" and k != "seconds"
                    },
                    "seconds": f"{epoch['seconds']:.1f}",
                }
            )
    with out.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["model", "phase", *CURVE_FIELDS])
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)


def main() -> None:
    """Read the files named in MODELS and CURVES and write the three CSVs."""
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--repo-root",
        type=Path,
        default=here.parents[1],
        help="repository root, where the git-ignored results/ tree lives",
    )
    ap.add_argument("--out-dir", type=Path, default=here / "data")
    args = ap.parse_args()

    scores = {}
    for model, rel in MODELS:
        path = args.repo_root / rel
        if not path.exists():
            raise SystemExit(f"missing score file for {model!r}: {path}")
        scores[model] = json.loads(path.read_text())

    args.out_dir.mkdir(parents=True, exist_ok=True)
    n_rbp = write_per_rbp(scores, args.out_dir / "per_rbp.csv")
    n_head = write_headline(scores, args.out_dir / "headline.csv")
    n_curve = write_curves(args.repo_root, args.out_dir / "training_curves.csv")
    print(
        f"per_rbp.csv: {n_rbp} rows   headline.csv: {n_head} rows   "
        f"training_curves.csv: {n_curve} rows -> {args.out_dir}"
    )


if __name__ == "__main__":
    main()
