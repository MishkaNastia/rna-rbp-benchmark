#!/usr/bin/env python
"""Export the MuSIC held-out scores as flat CSV tables for the report.

The `heldout_scores.json` files under `results/` are the raw output of
`score_heldout.py` and are nested; `results/` is also git-ignored, so they only
exist on a machine that has run the lab pipeline. This script flattens them into
two CSVs under `data/`, which **are** committed, so the report's numbers and the
figure can be rebuilt from a bare clone with no lab access.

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


def main() -> None:
    """Read the score files named in MODELS and write both CSVs."""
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
    print(f"per_rbp.csv: {n_rbp} rows   headline.csv: {n_head} rows -> {args.out_dir}")


if __name__ == "__main__":
    main()
