"""Score all 63 archived probe prediction sets with a paired gene bootstrap."""

from pathlib import Path
import argparse
import os
import zlib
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
                    )
                )
    frame = pd.DataFrame(rows)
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
    args = parser.parse_args()
    root = args.root or Path(os.environ["RNA_BENCHMARK_ROOT"]) / "linear_probing"
    evaluate(root).to_csv(root / "per_rbp.csv", index=False)
