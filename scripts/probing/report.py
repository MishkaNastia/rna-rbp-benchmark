"""Score all 63 x 5 saved probe prediction sets: AUROC with a gene-bootstrap interval, and the
threshold metrics at probability 0.5. No refitting. Writes the table tracked as
``figures/02_probing_per_rbp.csv``::

    python scripts/probing/report.py --root "$RNA_BENCHMARK_ROOT/linear_probing" --out figures/02_probing_per_rbp.csv
"""

import argparse
import os
import zlib
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score


def gene_counts(genes: np.ndarray, resamples: int, rng: np.random.Generator) -> np.ndarray:
    """How often each gene is drawn in each resample, ``[resamples, genes]``.

    Each resample draws as many genes as there are, with replacement.
    """
    n = len(genes)
    draws = rng.integers(0, n, size=(resamples, n))
    counts = np.zeros((resamples, n), dtype=np.float64)
    np.add.at(counts, (np.repeat(np.arange(resamples), n), draws.ravel()), 1.0)
    return counts


def weighted_auroc(scores: np.ndarray, labels: np.ndarray, weights: np.ndarray) -> np.ndarray:
    """AUROC under row weights, for many weight vectors at once.

    Equals :func:`sklearn.metrics.roc_auc_score` with ``sample_weight`` (ties count one half):
    a row of weight k counts as k copies of it.

    Parameters
    ----------
    scores, labels : numpy.ndarray
        ``[n]``; labels 0/1.
    weights : numpy.ndarray
        ``[n]`` or ``[resamples, n]``.

    Returns
    -------
    numpy.ndarray
        ``[resamples]`` (a scalar array for 1-D weights); NaN where a class has no weight.
    """
    weights = np.atleast_2d(weights)
    order = np.argsort(scores, kind="mergesort")
    s, y, w = scores[order], labels[order].astype(bool), weights[:, order]
    starts = np.flatnonzero(np.r_[True, s[1:] != s[:-1]])
    pos = np.add.reduceat(np.where(y, w, 0.0), starts, axis=1)
    neg = np.add.reduceat(np.where(y, 0.0, w), starts, axis=1)
    below = np.cumsum(neg, axis=1) - neg
    with np.errstate(invalid="ignore", divide="ignore"):
        auc = (pos * (below + 0.5 * neg)).sum(axis=1) / (pos.sum(axis=1) * neg.sum(axis=1))
    return auc if auc.shape[0] > 1 else auc.reshape(())


def rbp_seed(seed: int, rbp: str) -> list[int]:
    """Seed of an RBP's gene bootstrap: the configured seed and the CRC-32 of its name.

    It depends on the RBP only, not on which RBPs are summarised together, so an RBP's CIs are
    the same in the first 15's summary and in the 63's.
    """
    return [int(seed), zlib.crc32(rbp.encode())]


def interval(values: np.ndarray, prefix: str, level: float = 0.95) -> dict[str, float]:
    """Percentile interval of bootstrap values, ignoring NaN."""
    tail = (1 - level) / 2 * 100
    low, high = np.nanpercentile(values, [tail, 100 - tail])
    return {f"{prefix}_low": float(low), f"{prefix}_high": float(high)}


def threshold_metrics(labels: np.ndarray, scores: np.ndarray, threshold: float = 0.0) -> dict:
    """Confusion counts and rates at a decision threshold on the probe's logit score.

    The probes' scores are logistic-regression decision values, so 0 is probability 0.5.
    """
    y, p = labels == 1, scores > threshold
    tp, tn = int((p & y).sum()), int((~p & ~y).sum())
    fp, fn = int((p & ~y).sum()), int((~p & y).sum())
    tpr, tnr = tp / (tp + fn), tn / (tn + fp)
    f1_pos, f1_neg = 2 * tp / (2 * tp + fp + fn), 2 * tn / (2 * tn + fn + fp)
    mcc = (tp * tn - fp * fn) / np.sqrt(float(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return {
        "threshold": threshold,
        "positives": int(y.sum()),
        "accuracy": (tp + tn) / len(y),
        "balanced_accuracy": (tpr + tnr) / 2,
        "macro_f1": (f1_pos + f1_neg) / 2,
        "f1_pos": f1_pos,
        "f1_neg": f1_neg,
        "mcc": mcc,
        "tpr": tpr,
        "tnr": tnr,
        "tp": tp,
        "tn": tn,
        "fp": fp,
        "fn": fn,
    }


def evaluate(root):
    features = [
        "dnabert2_target",
        "rna_fm_target",
        "rinalmo_mega_target",
        "hydra_rna_target",
        "onehot",
    ]
    rows = []
    for group in (root / "results", root / "extension/results"):
        for rbp in sorted(group.glob("*/onehot/predictions.parquet")):
            reference = pd.read_parquet(rbp, columns=["site_id", "gene_id", "label"])
            codes, genes = pd.factorize(reference.gene_id)
            if (codes < 0).any() or reference.site_id.duplicated().any():
                raise ValueError(f"Invalid sites in {rbp}")
            name = rbp.parents[1].name
            counts = gene_counts(np.asarray(genes), 1000, np.random.default_rng(rbp_seed(42, name)))
            labels = reference.label.to_numpy()
            for feature in features:
                p = pd.read_parquet(rbp.parents[1] / feature / "predictions.parquet")
                if not p[reference.columns].equals(reference):
                    raise ValueError(f"Test sites differ for {name} / {feature}")
                scores = p.score.to_numpy(float)
                draws = np.concatenate(
                    [
                        weighted_auroc(scores, labels, w[:, codes])
                        for w in np.array_split(counts, 20)
                    ]
                )
                rows.append(
                    dict(
                        rbp=name,
                        feature_set=feature,
                        auroc=roc_auc_score(labels, scores),
                        **interval(draws, "ci"),
                        test_windows=len(p),
                        test_genes=len(genes),
                        **threshold_metrics(labels, scores),
                    )
                )
    frame = pd.DataFrame(rows).sort_values(["rbp", "feature_set"], ignore_index=True)
    if (
        len(frame) != 315
        or frame.rbp.nunique() != 63
        or frame.duplicated(["rbp", "feature_set"]).any()
    ):
        raise ValueError("Expected all 63 RBPs and five feature sets")
    return frame


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, help="linear_probing directory")
    parser.add_argument(
        "--out",
        type=Path,
        help="CSV to write (default <root>/per_rbp.csv); "
        "the tracked copy is figures/02_probing_per_rbp.csv",
    )
    args = parser.parse_args()
    root = args.root or Path(os.environ["RNA_BENCHMARK_ROOT"]) / "linear_probing"
    evaluate(root).to_csv(args.out or root / "per_rbp.csv", index=False)
