"""Score all 63 x 5 saved probe prediction sets: AUROC with a gene-bootstrap interval, and the
threshold metrics at probability 0.5. No refitting. Writes the table tracked as
``figures/02_probing_per_rbp.csv``::

    python scripts/probing/report.py --root "$RNA_BENCHMARK_ROOT/linear_probing" --out figures/02_probing_per_rbp.csv
"""

import argparse
import os
import io
import json
import zipfile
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


FEATURES = ("dnabert2_target", "rna_fm_target", "rinalmo_mega_target", "hydra_rna_target", "onehot")


def read_group(folder, include_fits=False):
    """Check site order before dropping identifiers. Gene codes are local to one RBP."""
    reference = pd.read_parquet(
        folder / "onehot/predictions.parquet", columns=["site_id", "gene_id", "label"]
    )
    codes, _ = pd.factorize(reference.gene_id)
    if (codes < 0).any() or reference.site_id.isna().any() or reference.site_id.duplicated().any():
        raise ValueError(f"Invalid sites in {folder}")
    data = pd.DataFrame({"gene": codes, "label": reference.label.to_numpy()})
    records, sweeps = [], []
    for feature in FEATURES:
        d = folder / feature
        scores = pd.read_parquet(d / "predictions.parquet", columns=[*reference.columns, "score"])
        if not scores[reference.columns].equals(reference):
            raise ValueError(f"Test sites differ for {folder.name} / {feature}")
        data[feature] = scores.score.to_numpy(float)
        if not include_fits:
            continue
        record = json.loads((d / "metrics.json").read_text())
        fields = ["C", "train_auroc", "val_auroc", "test_auroc", "converged"]
        selected = {k: float(record[k]) for k in fields}
        if not selected["converged"]:
            raise ValueError(f"Unconverged probe in {d}")
        records.append(dict(rbp=folder.name, feature_set=feature, **selected))
        sweep = pd.read_csv(d / "sweep.csv")[
            ["C", "train_auroc", "val_auroc", "n_iter", "converged"]
        ]
        sweeps.append(sweep.astype(float).assign(rbp=folder.name, feature_set=feature))
    return data, records, sweeps


def groups(root):
    for group in (root / "results", root / "extension/results"):
        for path in sorted(group.glob("*/onehot/predictions.parquet")):
            yield path.parents[1]


def package(root, target):
    """Write only scores, binary labels, anonymous clusters and numeric fit summaries."""
    allowed = set(
        pd.read_csv(Path(__file__).resolve().parents[2] / "figures/02_probing_per_rbp.csv").rbp
    )
    folders = list(groups(root))
    if len(folders) != 63 or {p.name for p in folders} != allowed:
        raise ValueError("Expected the 63 published RBP directories")
    records, sweeps = [], []
    target.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(target, "x", compression=zipfile.ZIP_DEFLATED) as z:
        for folder in folders:
            data, selected, sweep = read_group(folder, include_fits=True)
            records.extend(selected)
            sweeps.extend(sweep)
            z.writestr(folder.name + ".parquet", data.to_parquet(index=False))
        z.writestr("selected.csv", pd.DataFrame(records).to_csv(index=False))
        z.writestr("sweeps.csv", pd.concat(sweeps).to_csv(index=False))


def panels(source):
    if source.is_dir():
        for folder in groups(source):
            yield folder.name, read_group(folder)[0]
    else:
        with zipfile.ZipFile(source) as z:
            for name in z.namelist():
                if name.endswith(".parquet"):
                    yield Path(name).stem, pd.read_parquet(io.BytesIO(z.read(name)))


def score_panel(name, frame):
    if set(frame.label.unique()) != {0, 1} or frame.gene.isna().any():
        raise ValueError(f"Invalid labels or gene groups for {name}")
    codes, genes = pd.factorize(frame.gene)
    counts = gene_counts(np.asarray(genes), 1000, np.random.default_rng(rbp_seed(42, name)))
    labels = frame.label.to_numpy()
    for feature in FEATURES:
        scores = frame[feature].to_numpy(float)
        if not np.isfinite(scores).all():
            raise ValueError(f"Invalid scores for {name} / {feature}")
        draws = np.concatenate(
            [weighted_auroc(scores, labels, w[:, codes]) for w in np.array_split(counts, 20)]
        )
        yield dict(
            rbp=name,
            feature_set=feature,
            auroc=roc_auc_score(labels, scores),
            **interval(draws, "ci"),
            test_windows=len(frame),
            test_genes=len(genes),
            **threshold_metrics(labels, scores),
        )


def evaluate(source):
    frame = pd.DataFrame(row for name, panel in panels(source) for row in score_panel(name, panel))
    if (
        len(frame) != 315
        or frame.rbp.nunique() != 63
        or frame.duplicated(["rbp", "feature_set"]).any()
    ):
        raise ValueError("Expected all 63 RBPs and five feature sets")
    return frame.sort_values(["rbp", "feature_set"]).reset_index(drop=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, help="linear_probing directory")
    parser.add_argument(
        "--out",
        type=Path,
        help="CSV to write (default <root>/per_rbp.csv); "
        "the tracked copy is figures/02_probing_per_rbp.csv",
    )
    parser.add_argument(
        "--package", type=Path, help="Create a new restricted ZIP without site or gene IDs"
    )
    parser.add_argument(
        "--verify", action="store_true", help="Compare to all published probe metrics"
    )
    args = parser.parse_args()
    root = args.root or Path(os.environ["RNA_BENCHMARK_ROOT"]) / "linear_probing"
    if args.package:
        package(root, args.package)
    table = evaluate(args.package or root)
    if args.verify:
        expected = pd.read_csv(
            Path(__file__).resolve().parents[2] / "figures/02_probing_per_rbp.csv"
        )
        expected = expected.sort_values(["rbp", "feature_set"]).reset_index(drop=True)
        pd.testing.assert_frame_equal(
            table[expected.columns], expected, check_dtype=False, rtol=1e-9, atol=1e-12
        )
        print("Verified all 315 probes")
    out = args.out or (root if root.is_dir() else root.parent) / "per_rbp.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(out, index=False)
