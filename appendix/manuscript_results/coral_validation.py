"""CORAL pair-level validation: the released checkpoint and the four frozen-encoder variants.

**No significance test is possible here, and none is computed.** Three features of the design
rule it out, and the stage records them rather than leaving a reader to wonder why the tables
carry no p-value:

n = 1 per encoder
    One fold, one seed, one run. There is no replicate to vary, so there is nothing to test
    over. The ten epochs of a run are *not* replicates: they are one optimisation trajectory
    measured ten times, and treating them as a sample would invent a sample size.
the epoch is selected on the split it is reported on
    Each variant's published metric is its best validation epoch, chosen on that same
    validation split. The selected value is therefore the maximum of a noisy sequence, not an
    estimate of performance, and this stage quantifies how far above the trajectory it sits
    (``sds_above_mean`` in ``validation_across_epochs.csv``).
the two panels are different partitions
    The released checkpoint is scored on fold 2161, the frozen variants on fold 256, and the
    released checkpoint was trained on a third fold entirely. A number from one panel cannot be
    compared with a number from the other; ``partitions.csv`` is the table that says so.

On top of that, both evaluation folds overlap the released checkpoint's training pairs
(82.3 % of fold 2161's positives, 70.5 % of fold 256's), so absolute values on them reflect
reuse of pairs rather than generalisation.

AUROC and AUPRC exist for the released checkpoint only, because its per-pair scores were saved
(``fold2161_released_checkpoint_scores.csv``). The four frozen variants saved per-epoch
summaries with no scores, so their AUROC and AUPRC **cannot be recovered without re-running
inference**; the stage reports them as missing rather than leaving the column blank.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np
import pandas as pd

from src.analysis.statistics import testing

if TYPE_CHECKING:
    from collections.abc import Sequence

    from omegaconf import DictConfig

#: Subdirectory of ``manuscript_results.tables_dir`` this stage writes to.
STAGE_DIR = "coral_validation"

#: Metrics the per-epoch tables carry. AUROC and AUPRC are absent by construction.
EPOCH_METRICS: tuple[str, ...] = ("loss", "accuracy", "f1", "mcc")

#: Why a variant has no AUROC, recorded in every table that would otherwise hold one.
NO_SCORES = "per-pair scores not saved; needs re-running inference on val.csv"


def run(cfg: DictConfig) -> None:
    """Write the CORAL-validation tables to ``manuscript_results.tables_dir/coral_validation``.

    Parameters
    ----------
    cfg : omegaconf.DictConfig
        ``appendix/manuscript_results/conf/manuscript_results.yaml``; reads
        ``manuscript_results.coral_validation``.
    """
    conf = cfg.manuscript_results.coral_validation
    stats = cfg.manuscript_results
    out = Path(stats.tables_dir) / STAGE_DIR
    out.mkdir(parents=True, exist_ok=True)
    source = Path(conf.data_dir)

    runs = _read_runs(source, list(conf.encoders))
    per_epoch = _per_epoch(runs)
    _write(per_epoch, out / "per_epoch.csv")
    _write(_selected(runs, str(conf.selection_metric)), out / "selected_checkpoint.csv")
    _write(
        _across_epochs(runs, str(conf.selection_metric), float(stats.level)),
        out / "validation_across_epochs.csv",
    )

    overlap = json.loads((source / conf.overlap_file).read_text())
    _write(_overlap(overlap), out / "fold_overlap.csv")
    released = _released(source / conf.released_scores_file)
    _write(released, out / "released_checkpoint.csv")
    _write(_partitions(runs, overlap, conf, released), out / "partitions.csv")
    _write(_checks(runs, per_epoch, conf), out / "checks.csv")


# ---------------------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------------------


def _read_runs(source: Path, encoders: Sequence[str]) -> dict[str, dict[str, Any]]:
    """Per-epoch metrics and training arguments of each frozen-encoder run."""
    runs: dict[str, dict[str, Any]] = {}
    for encoder in encoders:
        metrics = source / f"metrics_{encoder}.csv"
        arguments = source / f"arguments_{encoder}.txt"
        if not metrics.is_file():
            continue
        runs[encoder] = {
            "metrics": pd.read_csv(metrics),
            "arguments": _arguments(arguments),
            "metrics_file": metrics.name,
        }
    return runs


def _arguments(path: Path) -> dict[str, str]:
    """Training arguments of one run, in either of the two formats on disk.

    The three collaborator runs recorded ``key=value`` lines from an argparse script; the
    HydraRNA run was trained by this repository's own Hydra task and recorded nested YAML, so
    its settings sit at ``fold.number``, ``train.seed`` and so on. YAML is flattened to dotted
    keys and :func:`_field` reads whichever spelling a run used — the two really are the same
    settings under different names, and treating the YAML file as unparseable would have
    reported HydraRNA as having no fold.

    Values are kept exactly as recorded, never rewritten, so a path that still named a person
    would surface in the output rather than being silently normalised.
    """
    if not path.is_file():
        return {}
    text = path.read_text()
    if any("=" in line and ":" not in line.split("=", 1)[0] for line in text.splitlines()):
        pairs = (line.split("=", 1) for line in text.splitlines() if "=" in line)
        return {key.strip(): value.strip() for key, value in pairs}
    from omegaconf import OmegaConf

    loaded = OmegaConf.to_container(OmegaConf.create(text), resolve=False)
    return _flatten(loaded) if isinstance(loaded, dict) else {}


def _flatten(mapping: dict[str, Any], prefix: str = "") -> dict[str, str]:
    """Nested YAML as dotted keys, so both argument formats share one lookup."""
    flat: dict[str, str] = {}
    for key, value in mapping.items():
        name = f"{prefix}{key}"
        if isinstance(value, dict):
            flat.update(_flatten(value, f"{name}."))
        else:
            flat[name] = str(value)
    return flat


#: Spellings of each setting across the two argument formats, first match wins.
ALIASES: dict[str, tuple[str, ...]] = {
    "fold": ("fold", "fold.number"),
    "split": ("split", "fold.split"),
    "lr": ("lr", "train.lr"),
    "seed": ("seed", "train.seed"),
    "epochs": ("epochs", "train.epochs"),
    # Deliberately not aliased to rna.max_length: HydraRNA encodes whole genes up to a cap
    # rather than a fixed window, so the two are different quantities and the blank is true.
    "window_length": ("window_length",),
    "window_stride": ("window_stride",),
}


def _field(arguments: dict[str, str], name: str) -> str:
    """One setting, under whichever name the run recorded it."""
    for key in ALIASES.get(name, (name,)):
        if key in arguments:
            return arguments[key]
    return ""


# ---------------------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------------------


def _per_epoch(runs: dict[str, dict[str, Any]]) -> pd.DataFrame:
    """Every epoch of every run, both phases: the full training trajectory."""
    frames = []
    for encoder, run_data in runs.items():
        frame = run_data["metrics"].copy()
        frame.insert(0, "encoder", encoder)
        frame["auroc"] = np.nan
        frame["auprc"] = np.nan
        frame["auroc_auprc_status"] = NO_SCORES
        frames.append(frame)
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def _selected(runs: dict[str, dict[str, Any]], metric: str) -> pd.DataFrame:
    """The epoch each run published, its metrics, and the training run behind it."""
    rows = []
    for encoder, run_data in runs.items():
        frame = run_data["metrics"]
        validation = frame[frame.phase == "validation"]
        training = frame[frame.phase == "train"]
        best = validation.loc[validation[metric].idxmax()]
        epoch = int(best.epoch)
        matched = training[training.epoch == epoch]
        row: dict[str, Any] = {
            "encoder": encoder,
            "selected_epoch": epoch,
            "selection_rule": f"maximum validation {metric}",
            "selected_on": "validation split (the split the metric is reported on)",
            "epochs_run": int(validation.epoch.max()),
        }
        for name in EPOCH_METRICS:
            row[f"val_{name}"] = float(best[name]) if name in best else np.nan
            row[f"train_{name}"] = (
                float(matched.iloc[0][name]) if len(matched) and name in matched else np.nan
            )
        row["generalisation_gap_mcc"] = row["train_mcc"] - row["val_mcc"]
        row["val_auroc"] = np.nan
        row["val_auprc"] = np.nan
        row["auroc_auprc_status"] = NO_SCORES
        arguments = run_data["arguments"]
        for key in ("fold", "split", "lr", "seed", "window_length", "window_stride", "epochs"):
            row[key] = _field(arguments, key)
        row["significance_test"] = "not possible: n=1, selected on the reported split"
        rows.append(row)
    return pd.DataFrame(rows)


def _across_epochs(runs: dict[str, dict[str, Any]], metric: str, level: float) -> pd.DataFrame:
    """Spread of validation performance over the epochs of one run.

    These are a **description of the trajectory**, never a confidence interval: the ten epochs
    are one run measured ten times, so ``sd`` does not estimate run-to-run variability and no
    interval is derived from it. ``sds_above_mean`` says how exceptional the published epoch is
    within its own trajectory, which is the quantity that makes selection optimism visible.
    """
    rows = []
    for encoder, run_data in runs.items():
        frame = run_data["metrics"]
        validation = frame[frame.phase == "validation"]
        selected_epoch = int(validation.loc[validation[metric].idxmax()].epoch)
        for name in EPOCH_METRICS:
            values = validation[name].to_numpy(dtype=float)
            described = testing.describe(values, level)
            selected = float(validation.loc[validation.epoch == selected_epoch, name].iloc[0])
            sd = described["sd"]
            rows.append(
                {
                    "encoder": encoder,
                    "metric": name,
                    "epochs": described["n"],
                    "selected_epoch": selected_epoch,
                    "selected_value": selected,
                    "max": described["max"],
                    "median": described["median"],
                    "mean": described["mean"],
                    "sd": sd,
                    "min": described["min"],
                    "sds_above_mean": (
                        (selected - described["mean"]) / sd if sd and np.isfinite(sd) else np.nan
                    ),
                    "unit": "epoch of one run (NOT a replicate)",
                    "is_confidence_interval": False,
                    "note": (
                        "spread over the epochs of a single run; "
                        "not run-to-run variability and not an interval"
                    ),
                }
            )
    return pd.DataFrame(rows)


def _released(path: Path) -> pd.DataFrame:
    """Metrics of the released checkpoint on fold 2161, recomputed from its saved scores.

    This is the only arm with per-pair scores, so it is the only one with an AUROC and an
    AUPRC. It is also the project's inference-consistency check: the published decision rule is
    ``interaction_probability >= 0.5``, and ``prediction_matches_rule`` reports whether the
    saved ``prediction`` column actually follows it.
    """
    from sklearn.metrics import (
        accuracy_score,
        average_precision_score,
        f1_score,
        matthews_corrcoef,
        roc_auc_score,
    )

    if not path.is_file():
        return pd.DataFrame()
    scores = pd.read_csv(path)
    truth = scores.true_label.to_numpy(dtype=int)
    probability = scores.interaction_probability.to_numpy(dtype=float)
    predicted = scores.prediction.to_numpy(dtype=int)
    from_rule = (probability >= 0.5).astype(int)
    row = {
        "arm": "CORAL (released checkpoint)",
        "evaluation_fold": 2161,
        "partition": "validation",
        "n_pairs": len(scores),
        "n_positives": int(truth.sum()),
        "n_negatives": int((truth == 0).sum()),
        "positive_share": float(truth.mean()),
        "auroc": float(roc_auc_score(truth, probability)),
        "auprc": float(average_precision_score(truth, probability)),
        "accuracy": float(accuracy_score(truth, predicted)),
        "f1": float(f1_score(truth, predicted)),
        "macro_f1": float(f1_score(truth, predicted, average="macro")),
        "mcc": float(matthews_corrcoef(truth, predicted)),
        "prediction_matches_rule": int((predicted == from_rule).sum()),
        "prediction_rule": "interaction_probability >= 0.5",
        "proteins": int(scores.Protein_id.nunique()),
        "rnas": int(scores.RNA_id.nunique()),
        "source_file": path.name,
    }
    row["prediction_rule_mismatches"] = len(scores) - row["prediction_matches_rule"]
    return pd.DataFrame([row])


def _overlap(overlap: dict[str, Any]) -> pd.DataFrame:
    """How much of each evaluation fold the released checkpoint had already trained on."""
    rows = []
    for fold, values in (overlap.get("folds") or {}).items():
        rows.append(
            {
                "evaluation_fold": fold,
                "released_training_set": overlap.get("released_training_set", ""),
                **{key: values[key] for key in sorted(values)},
                "note": (
                    "positives of this fold that are training positives of the released "
                    "checkpoint; absolute metrics on this fold reflect reuse of pairs"
                ),
            }
        )
    return pd.DataFrame(rows)


def _partitions(
    runs: dict[str, dict[str, Any]],
    overlap: dict[str, Any],
    conf: DictConfig,
    released: pd.DataFrame,
) -> pd.DataFrame:
    """Which arm was trained and evaluated on what: the table that forbids cross-panel reading."""
    folds = overlap.get("folds") or {}
    rows: list[dict[str, Any]] = []
    if not released.empty:
        fold = str(released.iloc[0]["evaluation_fold"])
        rows.append(
            {
                "arm": "CORAL (released checkpoint)",
                "encoder": "DNABERT-2",
                "trained_on": overlap.get("released_training_set", ""),
                "evaluated_on": f"fold {fold} validation",
                "evaluation_pairs": int(released.iloc[0]["n_pairs"]),
                "positives_seen_in_training": (folds.get(fold) or {}).get(
                    "positives_seen_fraction", np.nan
                ),
                "has_auroc": True,
                "comparable_with": "nothing in this table: a different fold and a different head",
            }
        )
    for encoder, run_data in runs.items():
        arguments = run_data["arguments"]
        fold = _field(arguments, "fold")
        rows.append(
            {
                "arm": f"frozen {encoder}",
                "encoder": encoder,
                "trained_on": f"{_field(arguments, 'split')} fold {fold} train",
                "evaluated_on": f"fold {fold} validation",
                "evaluation_pairs": (folds.get(fold) or {}).get("val_pairs", np.nan),
                "positives_seen_in_training": (folds.get(fold) or {}).get(
                    "positives_seen_fraction", np.nan
                ),
                "has_auroc": False,
                "comparable_with": "the other frozen arms only (same fold, head and width)",
            }
        )
    return pd.DataFrame(rows)


def _checks(
    runs: dict[str, dict[str, Any]], per_epoch: pd.DataFrame, conf: DictConfig
) -> pd.DataFrame:
    """Invariants of the inputs, so a changed source file is caught rather than averaged in."""
    folds = {_field(run_data["arguments"], "fold") for run_data in runs.values()}
    rows: list[dict[str, Any]] = [
        {
            "check": "encoder runs read",
            "value": float(len(runs)),
            "expected": float(len(list(conf.encoders))),
            "note": "one metrics_<encoder>.csv per frozen variant",
        },
        {
            "check": "frozen arms share one fold",
            "value": float(len(folds)),
            "expected": 1.0,
            "note": f"folds: {', '.join(sorted(str(f) for f in folds))}",
        },
        {
            "check": "rows with an AUROC",
            "value": float(per_epoch.auroc.notna().sum()) if len(per_epoch) else 0.0,
            "expected": 0.0,
            "note": NO_SCORES,
        },
    ]
    frame = pd.DataFrame(rows)
    frame["passed"] = frame.value == frame.expected
    return frame


def _write(frame: pd.DataFrame, path: Path) -> None:
    """Write one table and say so."""
    frame.to_csv(path, index=False)
    print(f"{path.parent.name}/{path.name:<30} {len(frame):>5} rows")
