"""Matched-site eCLIP metrics from the eight saved CORAL prediction trees. No inference.

    python analysis/rescore.py <sequences_dir> <coral_results_dir> <output_dir>

Keeps the sites every run scored validly (1,170,006) and writes ``units.csv`` (one row per run,
RBP and cell line; tracked as ``figures/03_transfer_units.csv``), ``per_rbp.csv`` and
``matched.csv``. Needs the lab's prepared test sites and the prediction trees (~160 GB).
"""

import argparse
from pathlib import Path

import metrics as m
import numpy as np
import pandas as pd
from tables import LENGTHS, matched

FROZEN = {
    "dnabert2": ("frozen_dnabert2", "dnabert2"),
    "rna_fm": ("rna_fm", "rna_fm"),
    "rinalmo": ("frozen_rinalmo_mega", "rinalmo_mega"),
}


def predictions(root, rbp):
    for length in LENGTHS:
        folder = root / f"eclip_l{length}_test_attention_profiles" / rbp
        files = sorted(folder.glob("part-*.parquet"))
        if not files:
            raise FileNotFoundError(folder)
        frame = pd.concat(
            [
                pd.read_parquet(f, columns=["site_id", "interaction_probability", "prediction"])
                for f in files
            ]
        )
        p = frame.pop("interaction_probability").astype(float)
        with np.errstate(divide="ignore", invalid="ignore"):
            frame["margin"] = np.log(p) - np.log1p(-p)
        frame["probability"] = p
        yield f"pretrained_dnabert2_l{length}", frame
    for key, (folder, prefix) in FROZEN.items():
        rename = {f"{prefix}_coral_{c}": c for c in ("margin", "probability", "prediction")}
        path = root / f"{folder}_coral_eclip_l1001_test" / rbp / "scores.parquet"
        yield (
            f"frozen_{key}_l1001",
            pd.read_parquet(path, columns=["site_id", *rename]).rename(columns=rename),
        )


def point(y, frame):
    score = frame.margin.to_numpy(np.float32).astype(float)
    prob = frame.probability.to_numpy(np.float32).astype(float)
    w = np.ones((1, len(y)))
    counts = m.confusion_counts(y, frame.prediction.to_numpy(), w)
    rates = m.class_rates(**counts)
    pos, neg = prob[y == 1].mean(), prob[y == 0].mean()
    return {
        **{k: v.item() for k, v in rates.items()},
        "auroc": m.weighted_auroc(score, y, w).item(),
        "auprc": m.weighted_average_precision(score, y, w).item(),
        "brier": np.mean((prob - y) ** 2),
        "calibration_offset": m.weighted_logistic(score, y, w, fixed_slope=1.0)[0].item(),
        "calibration_slope": m.weighted_logistic(score, y, w)[1].item(),
        "mean_probability_pos": pos,
        "mean_probability_neg": neg,
        "probability_gap": pos - neg,
    }


def rescore(sequences, root):
    rows = []
    total = 0
    sources = sorted((sequences / "L1001").glob("*/test.parquet"))
    if len(sources) != 98:
        raise ValueError("Expected 98 test files at L1001")
    for path in sources:
        rbp = path.parent.name
        sites = pd.read_parquet(path, columns=["site_id", "label", "cell_line"]).set_index(
            "site_id", verify_integrity=True
        )
        runs = {}
        ids = sites.index
        for run, p in predictions(root, rbp):
            p = p.set_index("site_id", verify_integrity=True)
            p = p[p.probability.between(0, 1) & np.isfinite(p.margin) & p.prediction.isin([0, 1])]
            ids = ids.intersection(p.index)
            runs[run] = p
        total += len(ids)
        for line, group in sites.loc[ids].groupby("cell_line"):
            for run, p in runs.items():
                rows.append(
                    dict(
                        run=run,
                        rbp=rbp,
                        cell_line=line,
                        **point(group.label.to_numpy(), p.loc[group.index]),
                        arm=run.rsplit("_l", 1)[0],
                    )
                )
    if total != 1170006:
        raise ValueError(f"Expected 1,170,006 common sites, found {total:,}")
    units = pd.DataFrame(rows)
    return units, *matched(units)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sequences", type=Path)
    parser.add_argument("results", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    units, per, summary = rescore(args.sequences, args.results)
    args.output.mkdir(parents=True, exist_ok=True)
    units.to_csv(args.output / "units.csv", index=False)  # tracked as figures/03_transfer_units.csv
    per.to_csv(args.output / "per_rbp.csv", index=False)
    summary.to_csv(args.output / "matched.csv", index=False)
