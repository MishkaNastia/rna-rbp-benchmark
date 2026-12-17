"""Cross-check archived figures against scores, cohorts and source checksums."""

import hashlib

import metrics
import numpy as np
import pandas as pd
from scipy.stats import t, wilcoxon
from tables import (
    INPUT,
    context,
    music,
    music_panel,
    music_regions,
    probing,
    transfer,
    validation,
)


def verify():
    for line in (INPUT.parent / "conf/figures.sha256").read_text().splitlines():
        checksum, path = line.split(maxsplit=1)
        if hashlib.sha256((INPUT / path).read_bytes()).hexdigest() != checksum:
            raise ValueError(f"Archive checksum mismatch for {path}")
    original = validation().iloc[-1]
    scores = pd.read_csv(INPUT / "01_validation_predictions.csv")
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
    if len(y) != 4196:
        raise ValueError("Expected fold 2161 scores")
    parity = pd.read_csv(INPUT / "01_validation_parity.csv").set_index("mode")
    if sorted(parity.index) != ["cached", "direct"] or not (
        (parity.n_pairs == len(y))
        & (parity.prediction_disagreements == 0)
        & (parity.max_abs_probability_delta <= parity.atol)
        & parity.within_tolerance
    ).all():
        raise ValueError("Inconsistent released CORAL parity record")
    for metric in ("accuracy", "balanced_accuracy", "f1_macro", "auroc", "auprc"):
        np.testing.assert_allclose(parity[metric], original[metric])
    counts = pd.read_csv(INPUT / "01_validation_overlap.csv").set_index("fold")
    if counts.loc[2161, "positives"] != y.sum():
        raise ValueError("Overlap audit and fold 2161 labels disagree")
    probing()
    transfer()
    comparisons = context()
    units = pd.read_csv(INPUT / "04_context_units.csv", converters={"auroc": float})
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
    for row in music().itertuples():
        print(
            f"MuSIC {row.model:12} AUROC {row.real_auroc:.4f}  permuted {row.permuted_auroc:.4f}  "
            f"delta={row.mean:+.5f} [{row.ci_low:+.5f}, {row.ci_high:+.5f}]"
        )
    for row in music_regions().itertuples():
        print(
            f"MuSIC {row.model:12} {row.region:16} {row.n_rbps:2d} RBPs  AUROC {row.auroc:.4f} "
            f"[{row.ci_low:.4f}, {row.ci_high:.4f}]"
        )
    for row in music_panel().itertuples():
        print(
            f"MuSIC {row.model:12} {row.variant:8} accuracy {row.accuracy_mean:.4f}  "
            f"MCC {row.mcc_mean:.4f}  at threshold {row.threshold}"
        )
    print("Verified archived inputs and all five experiments.")


if __name__ == "__main__":
    verify()
