"""Full metric panel for the three joint MuSIC models from the saved held-out scores. No inference.

    python analysis/music_metrics.py [predictions_dir] [output_dir]

``predictions_dir`` defaults to ``$RNA_BENCHMARK_ROOT/predictions/music`` and holds one
``<model>/heldout_predictions.npz`` per model, each with the held-out labels, the RBP index of
every window and one probability vector per protein-embedding variant. Nothing is scored here:
the probabilities were written once by ``scripts/music/score.py`` and are read as they are.

``scripts/music/score.py`` recorded AUROC, AUPRC, balanced accuracy and macro F1 per RBP
(``figures/05_music_per_rbp.csv``). This adds plain accuracy and MCC, from the same confusion
counts as the CORAL validation table (``analysis/metrics.class_rates``), so the three MuSIC models
carry the same metric panel as CORAL and the linear probes. The threshold is the 0.5 the models
were trained and reported at -- the sigmoid's natural cut, fixed in advance, never tuned here;
``scripts/music/score.py`` sweeps thresholds separately and records that sweep as a ceiling.

Writes ``figures/05_music_metrics_per_rbp.csv`` (one row per model, variant and RBP) and
``figures/05_music_metrics_summary.csv`` (mean, standard deviation and the RBP count behind
them). The recomputed AUROC, AUPRC, balanced accuracy and macro F1 are checked against the
recorded per-RBP values before anything is written.
"""

import os
import sys
from pathlib import Path

import metrics as m
import numpy as np
import pandas as pd
from tables import INPUT, MUSIC, save

#: Directory name on disk -> model label in the tracked CSVs.
MODELS = {"gpool_5k": "gpool 5k", "centre_5k": "centre 5k", "centre_20k": "centre 20k"}

#: Variant key in the npz -> variant label in the tracked CSVs.
VARIANTS = {"real": "real", "identity_control": "permuted"}

#: The decision threshold the models were trained and reported at. Not fitted on the held-out
#: split, and not swept here.
THRESHOLD = 0.5

#: Recomputed column -> recorded column in figures/05_music_per_rbp.csv.
RECORDED = {
    "auroc": "auroc",
    "auprc": "auprc",
    "balanced_accuracy": "balanced_accuracy",
    "macro_f1": "f1_macro",
}

#: Reported in this order.
PANEL = ("auroc", "auprc", "accuracy", "macro_f1", "mcc")

#: Also written out: balanced accuracy is what ``score.py`` recorded, and the check needs it.
KEPT = (*PANEL, "balanced_accuracy")


def per_rbp(root: Path) -> pd.DataFrame:
    """One row per model, variant and RBP, with the whole metric panel at ``THRESHOLD``."""
    rows = []
    for folder, model in MODELS.items():
        path = root / folder / "heldout_predictions.npz"
        with np.load(path, allow_pickle=False) as saved:
            y = saved["y"].astype(int)
            rbp_ids = saved["rbp_ids"]
            rbps = [str(name) for name in saved["rbps"]]
            scores = {key: saved[key].astype(float) for key in VARIANTS}
        if len(rbps) != 63:
            raise ValueError(f"Expected 63 HepG2 RBPs in {path}, found {len(rbps)}")
        for key, variant in VARIANTS.items():
            p = scores[key]
            for index, rbp in enumerate(rbps):
                mask = rbp_ids == index
                yi, pi = y[mask], p[mask]
                if len(np.unique(yi)) < 2:
                    raise ValueError(f"{model}/{rbp} has a single class in the held-out split")
                w = np.ones((1, mask.sum()))
                rates = m.class_rates(**m.confusion_counts(yi, (pi > THRESHOLD).astype(int), w))
                rows.append(
                    {
                        "model": model,
                        "variant": variant,
                        "rbp": rbp,
                        "auroc": m.weighted_auroc(pi, yi, w).item(),
                        "auprc": m.weighted_average_precision(pi, yi, w).item(),
                        **{k: v.item() for k, v in rates.items() if k in KEPT},
                        "threshold": THRESHOLD,
                        "n_windows": int(mask.sum()),
                        "n_positives": int(yi.sum()),
                    }
                )
    return pd.DataFrame(rows)


def check(table: pd.DataFrame) -> None:
    """Fail unless the recomputed metrics reproduce the ones ``score.py`` recorded."""
    recorded = pd.read_csv(INPUT / "05_music_per_rbp.csv").set_index(["model", "variant", "rbp"])
    mine = table.set_index(["model", "variant", "rbp"])
    if set(mine.index) != set(recorded.index):
        raise ValueError("Saved predictions and 05_music_per_rbp.csv cover different RBPs")
    recorded = recorded.loc[mine.index]
    np.testing.assert_array_equal(mine.n_windows, recorded.n_windows)
    np.testing.assert_array_equal(mine.n_positives, recorded.n_positives)
    for mine_column, recorded_column in RECORDED.items():
        np.testing.assert_allclose(
            mine[mine_column], recorded[recorded_column], atol=1e-5, err_msg=mine_column
        )


def summarise(table: pd.DataFrame) -> pd.DataFrame:
    """Mean, standard deviation and RBP count per model and variant, for each panel metric."""
    grouped = table.groupby(["model", "variant"], sort=False)[list(PANEL)]
    out = grouped.mean().add_suffix("_mean").join(grouped.std(ddof=1).add_suffix("_sd"))
    out["n_rbps"] = grouped.size()
    out["threshold"] = THRESHOLD
    order = [(model, variant) for model in MUSIC for variant in VARIANTS.values()]
    return out.loc[order].reset_index()


def main(root: Path, out: Path | None = None) -> None:
    table = per_rbp(root)
    check(table)
    if out is None:
        save(table, "05_music", "metrics_per_rbp")
        save(summarise(table), "05_music", "metrics_summary")
    else:
        out.mkdir(parents=True, exist_ok=True)
        table.to_csv(out / "05_music_metrics_per_rbp.csv", index=False)
        summarise(table).to_csv(out / "05_music_metrics_summary.csv", index=False)
    print(summarise(table).to_string(index=False))


if __name__ == "__main__":
    default = Path(os.environ.get("RNA_BENCHMARK_ROOT", Path.home() / "rna_benchmark"))
    argv = sys.argv[1:]
    main(
        Path(argv[0]) if argv else default / "predictions" / "music",
        Path(argv[1]) if len(argv) > 1 else None,
    )
