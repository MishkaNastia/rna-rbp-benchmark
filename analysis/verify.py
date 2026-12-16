"""Cross-check archived figures against scores, cohorts and source checksums."""

import hashlib
import json
import numpy as np
import pandas as pd
from scipy.stats import t, wilcoxon

import metrics
from tables import ARCHIVE, validation, probing, transfer, context


def verify():
    for line in (ARCHIVE / "SHA256SUMS").read_text().splitlines():
        checksum, path = line.split(maxsplit=1)
        if hashlib.sha256((ARCHIVE / path).read_bytes()).hexdigest() != checksum:
            raise ValueError(f"Archive checksum mismatch for {path}")
    original = validation().iloc[-1]
    scores = pd.read_csv(ARCHIVE / "validation/fold2161_released_checkpoint_scores.csv")
    y = scores.true_label.to_numpy()
    p = scores.interaction_probability.to_numpy()
    weights = np.ones(len(y))
    rates = metrics.class_rates(
        **metrics.confusion_counts(y, scores.prediction.to_numpy(), weights)
    )
    for name, key in [
        ("accuracy", "accuracy"),
        ("balanced_accuracy", "balanced_accuracy"),
        ("f1", "f1_pos"),
        ("f1_macro", "macro_f1"),
        ("mcc", "mcc"),
    ]:
        np.testing.assert_allclose(original[name], rates[key])
    np.testing.assert_allclose(original.auroc, metrics.weighted_auroc(p, y, weights))
    np.testing.assert_allclose(original.auprc, metrics.weighted_average_precision(p, y, weights))
    parity = json.loads((ARCHIVE / "transfer/parity.json").read_text())
    if len(y) != 4196 or parity["prediction_disagreements"] or not parity["within_tolerance"]:
        raise ValueError("Released checkpoint parity check failed")
    wide = probing()
    for pair in pd.read_csv(ARCHIVE / "probing/paired.csv").itertuples():
        np.testing.assert_allclose(
            wilcoxon(wide[pair.a] - wide.onehot).pvalue, pair.wilcoxon_p, rtol=1e-5
        )
    transfer()
    comparisons = context()
    units = pd.read_csv(ARCHIVE / "context/units.csv", converters={"auroc": float})
    for row in comparisons.itertuples():
        sub = units[units.experiment == row.experiment]
        a, b = row.name.split(" - ")
        counts = sub.pivot(index=["rbp", "cell_line"], columns="source", values="sites")
        if not counts[a].equals(counts[b]) or len(counts) != 140:
            raise ValueError(f"Unpaired units in {row.experiment}")
        auc = sub.groupby(["rbp", "source"]).auroc.mean().unstack()
        if len(auc) != 98 or auc[[a, b]].isna().any().any():
            raise ValueError("Expected paired AUROC for every RBP")
        delta = auc[a] - auc[b]
        half = t.ppf(0.975, len(delta) - 1) * delta.sem()
        np.testing.assert_allclose(
            [delta.mean() - half, delta.mean() + half], [row.ci_low, row.ci_high], atol=1e-10
        )
        np.testing.assert_allclose(delta.mean(), row.mean, atol=1e-12)
        # A few nearly tied differences round differently in the CSV export.
        np.testing.assert_allclose(wilcoxon(delta).pvalue, row.wilcoxon_p, rtol=1e-5)
        print(
            f"{row.experiment:22} {a:15} {counts[a].sum():9,d} sites  delta={row.mean:+.5f}  Holm p={row.holm_p:.5g}"
        )
    print("Verified archived inputs and all four experiments.")


if __name__ == "__main__":
    verify()
