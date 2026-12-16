"""Collect stage: saved results -> the tracked CSVs in ``figures/``.

Reads only files that other steps wrote; it recomputes nothing except two sets of
classification metrics that were never saved as metrics: those of the released checkpoint's own
validation fold (figure 1 panel B, from its per-pair scores) and the thresholded metrics of the
linear probes (figure 2, from each probe's saved test scores).
"""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np
import pandas as pd

if TYPE_CHECKING:
    from collections.abc import Mapping

    from omegaconf import DictConfig

#: Metrics of figure 3 kept from the P2 tables, out of the 71 that step records: discrimination,
#: thresholded performance and calibration. The rest are failure-mode diagnostics and stay in
#: the appendix (``appendix/failure_analysis/``).
ZERO_SHOT_METRICS: tuple[str, ...] = (
    "auroc",
    "auprc",
    "macro_f1",
    "f1_pos",
    "f1_neg",
    "mcc",
    "balanced_accuracy",
    "brier",
    "tpr",
    "tnr",
    "ppv",
    "npv",
    "predicted_positive",
    "calibration_offset",
    "calibration_slope",
    "mean_probability_pos",
    "mean_probability_neg",
    "probability_gap",
)

#: Arms of the context experiments, as their summaries name them, in the order figure 4 lists
#: them: the control first, then wider and wider input to the encoder.
CONTEXT_ARMS: dict[str, str] = {
    "window": "201 nt window (control)",
    "window_201": "201 nt window (control)",
    "context": "201 nt read from 1,001 nt",
    "whole_window": "1,001 nt window",
    "context_1001": "201 nt read from 1,001 nt",
    "context_4095": "201 nt read from 4,095 nt",
    "context_10239": "201 nt read from 10,239 nt",
    "full_context": "201 nt read from the whole pre-mRNA",
    "rna_fm_l1001_collaborator": "1,001 nt window (the collaborator's run)",
}

#: One RNA-FM arm is named after the cluster account of the person who produced that run. The
#: published tables name the role instead; the pattern matches the stable part of the id, so no
#: account name is written here.
CONTEXT_ARM_ACCOUNT = (r"\brna_fm_l1001_[a-z]+\b", "rna_fm_l1001_collaborator")


def _out(cfg: DictConfig, name: str) -> Path:
    """Path of an output file in ``figures.dir``, whose folder is created."""
    path = Path(cfg.figures.dir) / name
    path.parent.mkdir(parents=True, exist_ok=True)
    return path


def _write(frame: pd.DataFrame, path: Path) -> None:
    """Write one collected table and say so."""
    frame.to_csv(path, index=False)
    print(f"{path.name:<44} {len(frame):>6} rows")


def collect_coral_validation(cfg: DictConfig) -> None:
    """Figure 1: the four frozen-encoder runs on fold 256, and the released run on fold 2161."""
    from sklearn.metrics import (
        accuracy_score,
        average_precision_score,
        balanced_accuracy_score,
        f1_score,
        matthews_corrcoef,
        roc_auc_score,
    )

    conf = cfg.figures.validation
    data_dir = Path(cfg.figures.data_dir) / "coral_validation"

    rows = []
    for model, filename in conf.encoders.items():
        curve = pd.read_csv(data_dir / filename)
        validation = curve[curve.phase == "validation"]
        selected = int(validation.loc[validation[conf.select_on].idxmax(), "epoch"])
        for _, r in curve.iterrows():
            for metric in ("loss", "accuracy", "f1", "mcc"):
                rows.append(
                    {
                        "panel": "A",
                        "model": model,
                        "fold": "componentwise_splits_60_80/256",
                        "split": r.phase,
                        "epoch": int(r.epoch),
                        "selected_epoch": selected,
                        "is_selected": bool(r.phase == "validation" and r.epoch == selected),
                        "metric": metric,
                        "value": float(r[metric]),
                    }
                )

    scores = pd.read_csv(data_dir / Path(conf.released_scores).name)
    y, p, prob = scores.true_label, scores.prediction, scores.interaction_probability
    released = {
        "accuracy": accuracy_score(y, p),
        "balanced_accuracy": balanced_accuracy_score(y, p),
        "f1": f1_score(y, p),
        "f1_macro": f1_score(y, p, average="macro"),
        "mcc": matthews_corrcoef(y, p),
        "auroc": roc_auc_score(y, prob),
        "auprc": average_precision_score(y, prob),
    }
    for metric, value in released.items():
        rows.append(
            {
                "panel": "B",
                "model": "CORAL (released)",
                "fold": f"componentwise_splits_60_80/{conf.released_fold}",
                "split": "validation",
                "epoch": pd.NA,
                "selected_epoch": pd.NA,
                "is_selected": True,
                "metric": metric,
                "value": float(value),
            }
        )
    _write(pd.DataFrame(rows), _out(cfg, "fig1_coral_validation.csv"))

    overlap = pd.read_json(data_dir / "fold_overlap.json", orient="index").loc["folds"][0]
    folds = (
        pd.DataFrame(overlap)
        .T.rename_axis("fold")
        .reset_index()
        .assign(
            trained_on=f"redundant_split/fold_{conf.released_train_fold} (train + val)",
            scored_by=lambda d: [
                "released CORAL checkpoint"
                if f == str(conf.released_fold)
                else "frozen-encoder heads"
                for f in d.fold
            ],
        )
    )
    _write(folds, _out(cfg, "fig1_coral_validation_folds.csv"))


def collect_linear_probing(cfg: DictConfig) -> None:
    """Figure 2: per-RBP probe AUROCs, their aggregates, the contrasts and the hard metrics."""
    conf = cfg.figures.probing
    summary_dir = Path(conf.summary_dir)
    for suffix, filename in conf.tables.items():
        frame = pd.read_csv(summary_dir / filename)
        name = (
            "fig2_linear_probing.csv"
            if suffix == "per_rbp"
            else f"fig2_linear_probing_{suffix}.csv"
        )
        _write(frame, _out(cfg, name))
    per_rbp = probe_threshold_metrics(conf)
    _write(per_rbp, _out(cfg, "fig2_linear_probing_metrics.csv"))
    _write(summarise_threshold_metrics(per_rbp), _out(cfg, "fig2_linear_probing_metrics_mean.csv"))


def probe_predictions(conf: Mapping[str, Any]) -> dict[tuple[str, str], Path]:
    """``(RBP, feature set) -> predictions.parquet`` over every probe directory of ``conf``.

    Parameters
    ----------
    conf : mapping
        ``figures.probing``: ``prediction_dirs``.

    Returns
    -------
    dict
        One entry per probe that scored its test split.
    """
    found: dict[tuple[str, str], Path] = {}
    for directory in conf["prediction_dirs"]:
        for path in sorted(Path(directory).glob("*/*/predictions.parquet")):
            found[(path.parents[1].name, path.parent.name)] = path
    return found


def threshold_metrics(labels: np.ndarray, scores: np.ndarray, threshold: float) -> dict[str, float]:
    """Confusion-matrix metrics of one probe at one decision threshold.

    Parameters
    ----------
    labels : numpy.ndarray
        0/1 test labels.
    scores : numpy.ndarray
        The probe's test scores (log-odds).
    threshold : float
        Scores above it are called positive.

    Returns
    -------
    dict
        ``accuracy``, ``balanced_accuracy``, ``macro_f1``, ``f1_pos``, ``f1_neg``, ``mcc``,
        ``tpr``, ``tnr`` and the four cell counts.
    """
    predicted = scores > threshold
    positive = labels == 1
    tp = int((positive & predicted).sum())
    tn = int((~positive & ~predicted).sum())
    fp = int((~positive & predicted).sum())
    fn = int((positive & ~predicted).sum())
    f1_pos = 2 * tp / (2 * tp + fp + fn) if 2 * tp + fp + fn else 0.0
    f1_neg = 2 * tn / (2 * tn + fn + fp) if 2 * tn + fn + fp else 0.0
    tpr = tp / (tp + fn) if tp + fn else float("nan")
    tnr = tn / (tn + fp) if tn + fp else float("nan")
    denominator = float((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return {
        "accuracy": (tp + tn) / len(labels),
        "balanced_accuracy": (tpr + tnr) / 2,
        "macro_f1": (f1_pos + f1_neg) / 2,
        "f1_pos": f1_pos,
        "f1_neg": f1_neg,
        "mcc": (tp * tn - fp * fn) / np.sqrt(denominator) if denominator else 0.0,
        "tpr": tpr,
        "tnr": tnr,
        "tp": tp,
        "tn": tn,
        "fp": fp,
        "fn": fn,
    }


def probe_threshold_metrics(conf: Mapping[str, Any]) -> pd.DataFrame:
    """Accuracy, macro F1 and the other hard metrics of every probe, one row per probe.

    Parameters
    ----------
    conf : mapping
        ``figures.probing``: ``prediction_dirs`` and ``threshold``.

    Returns
    -------
    pandas.DataFrame
        ``rbp``, ``feature_set``, ``threshold``, ``test_windows``, ``positives`` and the
        metrics of :func:`threshold_metrics`, sorted by RBP then feature set.
    """
    threshold = float(conf["threshold"])
    rows = []
    for (rbp, feature_set), path in probe_predictions(conf).items():
        frame = pd.read_parquet(path, columns=["label", "score"], use_threads=False)
        labels = frame.label.to_numpy().astype(int)
        rows.append(
            {
                "rbp": rbp,
                "feature_set": feature_set,
                "threshold": threshold,
                "test_windows": len(labels),
                "positives": int(labels.sum()),
                **threshold_metrics(labels, frame.score.to_numpy(), threshold),
            }
        )
    return pd.DataFrame(rows).sort_values(["rbp", "feature_set"], ignore_index=True)


def summarise_threshold_metrics(per_rbp: pd.DataFrame) -> pd.DataFrame:
    """Mean, SD and median over RBPs of each metric, one row per feature set and metric.

    Parameters
    ----------
    per_rbp : pandas.DataFrame
        :func:`probe_threshold_metrics`'s table.

    Returns
    -------
    pandas.DataFrame
        ``feature_set``, ``metric``, ``n``, ``mean``, ``sd``, ``median``, ``min``, ``max``.
    """
    metrics = ["accuracy", "balanced_accuracy", "macro_f1", "f1_pos", "f1_neg", "mcc", "tpr", "tnr"]
    long = per_rbp.melt(
        id_vars=["rbp", "feature_set"], value_vars=metrics, var_name="metric", value_name="value"
    )
    summary = (
        long.groupby(["feature_set", "metric"], sort=False)
        .value.agg(n="count", mean="mean", sd="std", median="median", min="min", max="max")
        .reset_index()
    )
    order = {name: i for i, name in enumerate(metrics)}
    return summary.sort_values(
        ["feature_set", "metric"], key=lambda s: s.map(order) if s.name == "metric" else s
    ).reset_index(drop=True)


def collect_zero_shot_length(cfg: DictConfig) -> None:
    """Figure 3: the eight zero-shot runs, aggregated and per RBP."""
    conf = cfg.figures.zero_shot
    baseline = Path(conf.baseline_dir)

    runs = pd.read_csv(baseline / "runs.csv")
    # runs.csv credits one arm's tuning to the cluster account of the person who ran it. The
    # published table says the role instead; the pattern matches a lowercase account in
    # brackets, so no account name is written here. "(CORAL README)" is left alone.
    runs["tuning"] = runs.tuning.str.replace(
        r"\s*\((?![A-Z])[a-z]+\)", " (collaborator)", regex=True
    )

    summary = pd.read_csv(baseline / "summary.csv")
    summary = summary[(summary.kind == "run") & summary.metric.isin(ZERO_SHOT_METRICS)]
    aggregate = summary.merge(runs, left_on="name", right_on="run", how="left").drop(
        columns=["kind", "family", "name"]
    )

    # RNA-FM has no five-length ladder. Its 1,001 nt arm is in P2; its 201 nt arm comes from the
    # context experiment, whose 1,001 nt arm reproduces P2's to 6e-5 and is therefore not added
    # twice. Only the "all" subset of that summary is comparable with P2.
    rna_fm = pd.read_csv(Path(conf.rna_fm_context_dir) / "summary.csv")
    rna_fm = rna_fm[
        (rna_fm.kind == "source") & (rna_fm.name == "window") & (rna_fm.subset == "all")
    ]
    rna_fm = rna_fm.assign(
        run="frozen_rna_fm_l201",
        arm="frozen_rna_fm",
        length=201,
        label="CORAL head, frozen RNA-FM (fold 256)",
        encoder="RNA-FM",
        group=lambda d: d.cell_line,
        experiments=lambda d: d.units,
        source="context experiment, 201 nt arm",
    ).rename(columns={"ci_low": "rbps_low", "ci_high": "rbps_high"})
    keep = [c for c in aggregate.columns if c in rna_fm.columns]
    aggregate = pd.concat(
        [aggregate.assign(source="P2 (all 1,170,006 sites)"), rna_fm[keep + ["source"]]]
    )
    _write(
        aggregate.sort_values(["metric", "length", "run", "group"]),
        _out(cfg, "fig3_zero_shot_length.csv"),
    )

    per_rbp = pd.read_csv(baseline / "metrics.csv")
    per_rbp = per_rbp[["run", "rbp", "cell_line", *[m for m in ZERO_SHOT_METRICS if m in per_rbp]]]
    per_rbp = per_rbp.merge(
        runs[["run", "arm", "length", "label", "encoder"]], on="run", how="left"
    )
    _write(per_rbp, _out(cfg, "fig3_zero_shot_length_per_rbp.csv"))


def collect_sequence_context(cfg: DictConfig) -> None:
    """Figure 4: absolute AUROC of every context arm, and the paired differences."""
    absolute, differences = [], []
    for experiment, path in cfg.figures.context.experiments.items():
        summary = pd.read_csv(path).assign(experiment=experiment)
        summary["name"] = summary.name.str.replace(*CONTEXT_ARM_ACCOUNT, regex=True)
        source = summary[summary.kind == "source"].copy()
        source["arm"] = source.name.map(CONTEXT_ARMS).fillna(source.name)
        absolute.append(source.drop(columns=["kind"]))
        differences.append(summary[summary.kind == "difference"].drop(columns=["kind"]))

    columns = ["experiment", "cell_line", "subset", "name", "arm", "metric", "units", "rbps"]
    absolute = pd.concat(absolute)
    _write(
        absolute[columns + [c for c in absolute.columns if c not in columns]].dropna(
            axis=1, how="all"
        ),
        _out(cfg, "fig4_sequence_context.csv"),
    )
    differences = pd.concat(differences)
    _write(
        differences[
            [c for c in columns if c != "arm"]
            + [c for c in differences.columns if c not in columns]
        ],
        _out(cfg, "fig4_sequence_context_differences.csv"),
    )
