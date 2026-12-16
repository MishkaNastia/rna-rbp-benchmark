"""Check stage: every number in the tracked CSVs against the table it came from.

The collect stage copies or re-derives values from the saved results. This stage reads both
sides again and compares them cell by cell, so a silent change in a source table, a wrong join
or an edit to a tracked CSV is caught. It writes nothing and needs ``paths.root``.
"""

from __future__ import annotations

from contextlib import contextmanager
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd

from src.figures.collect import (
    CONTEXT_ARM_ACCOUNT,
    ZERO_SHOT_METRICS,
    probe_predictions,
    summarise_threshold_metrics,
)

if TYPE_CHECKING:
    from collections.abc import Iterator

    from omegaconf import DictConfig

#: Two values count as equal within this relative tolerance. Pass-through numbers must agree
#: exactly; it is the metrics recomputed from the released checkpoint's per-pair scores that
#: need a tolerance, and there only for floating-point summation order.
RTOL = 1e-12


def _equal(a: pd.Series, b: pd.Series) -> pd.Series:
    """Element-wise equality that counts two missing values as equal."""
    a = a.reset_index(drop=True)
    b = b.reset_index(drop=True)
    both_missing = a.isna() & b.isna()
    numeric = pd.api.types.is_numeric_dtype(a) and pd.api.types.is_numeric_dtype(b)
    if not numeric:
        return both_missing | (a.astype(str) == b.astype(str))
    close = np.isclose(a.astype(float), b.astype(float), rtol=RTOL, atol=0.0, equal_nan=True)
    return pd.Series(close, index=a.index) | both_missing


class _Report:
    """Collects the result of every comparison so one run reports all of them."""

    def __init__(self) -> None:
        self.values = 0
        self.failures: list[str] = []

    def compare(
        self, label: str, left: pd.DataFrame, right: pd.DataFrame, columns: list[str]
    ) -> None:
        """Compare ``columns`` of two frames with the same schema, row by row."""
        if len(left) != len(right):
            self.failures.append(f"{label}: {len(left)} rows published, {len(right)} matched")
            print(f"  {label:<52} MISMATCH {len(left)} rows vs {len(right)}")
            return
        pairs = {
            column: (
                left[column].reset_index(drop=True),
                right[column].reset_index(drop=True),
            )
            for column in columns
        }
        self._tally(label, len(left), pairs)

    def compare_merged(self, label: str, merged: pd.DataFrame, columns: list[str]) -> None:
        """Compare ``column`` with ``column_src`` in a frame joined to its source."""
        pairs = {c: (merged[c], merged[f"{c}_src"]) for c in columns}
        self._tally(label, len(merged), pairs)

    def _tally(self, label: str, rows: int, pairs: dict[str, tuple[pd.Series, pd.Series]]) -> None:
        """Count the differences of every column pair and print one line for the table."""
        bad = []
        for column, (left, right) in pairs.items():
            same = _equal(left, right)
            self.values += len(same)
            if not same.all():
                bad.append(f"{column} ({(~same).sum()} of {len(same)})")
        status = "OK" if not bad else "MISMATCH " + ", ".join(bad)
        print(f"  {label:<52} {rows:>5} rows x {len(pairs):>2} cols  {status}")
        if bad:
            self.failures.append(f"{label}: {', '.join(bad)}")

    def check(self, label: str, condition: bool, detail: str = "") -> None:
        """Record a single yes/no check."""
        self.values += 1
        print(f"  {label:<52} {'OK' if condition else 'FAILED ' + detail}")
        if not condition:
            self.failures.append(f"{label}: {detail}")


@contextmanager
def _report(title: str) -> Iterator[_Report]:
    """Open a report for one figure, print its tally and raise if anything differed."""
    print(title)
    report = _Report()
    yield report
    print(f"  {report.values:,} values compared, {len(report.failures)} mismatches\n")
    if report.failures:
        raise ValueError(
            f"{title}: the tracked CSVs disagree with their sources:\n" + "\n".join(report.failures)
        )


def _published(cfg: DictConfig, name: str) -> pd.DataFrame:
    """Read one of the tracked CSVs in ``figures.dir``."""
    return pd.read_csv(Path(cfg.figures.dir) / name)


def check_coral_validation(cfg: DictConfig) -> None:
    """Figure 1 against the vendored training curves, per-pair scores and overlap counts."""
    with _report("figure 1 - CORAL validation and encoder replacement") as report:
        conf = cfg.figures.validation
        data_dir = Path(cfg.figures.data_dir) / "coral_validation"
        published = _published(cfg, "fig1_coral_validation.csv")

        panel_a = published[published.panel == "A"]
        expected = []
        for model, filename in conf.encoders.items():
            curve = pd.read_csv(data_dir / filename)
            validation = curve[curve.phase == "validation"]
            selected = int(validation.loc[validation[conf.select_on].idxmax(), "epoch"])
            for _, r in curve.iterrows():
                for metric in ("loss", "accuracy", "f1", "mcc"):
                    expected.append(
                        {
                            "model": model,
                            "split": r.phase,
                            "epoch": int(r.epoch),
                            "selected_epoch": selected,
                            "metric": metric,
                            "value": float(r[metric]),
                        }
                    )
        keys = ["model", "split", "epoch", "metric"]
        merged = panel_a.merge(pd.DataFrame(expected), on=keys, how="inner", suffixes=("", "_src"))
        report.compare_merged(
            "fig1 panel A, the four training curves", merged, ["value", "selected_epoch"]
        )
        report.check(
            "fig1 panel A, every published row was matched",
            len(merged) == len(panel_a),
            f"{len(panel_a) - len(merged)} unmatched",
        )

        # Panel B is the one place the collect stage computes rather than copies. Recompute the
        # threshold metrics from the confusion matrix by hand, so the check does not repeat the
        # same library call; AUROC and AUPRC are ranking metrics and are compared with sklearn.
        from sklearn.metrics import average_precision_score, roc_auc_score

        scores = pd.read_csv(data_dir / Path(conf.released_scores).name)
        y = scores.true_label.to_numpy().astype(int)
        p = scores.prediction.to_numpy().astype(int)
        tp = int(((y == 1) & (p == 1)).sum())
        tn = int(((y == 0) & (p == 0)).sum())
        fp = int(((y == 0) & (p == 1)).sum())
        fn = int(((y == 1) & (p == 0)).sum())
        f1_pos = 2 * tp / (2 * tp + fp + fn)
        f1_neg = 2 * tn / (2 * tn + fn + fp)
        expected_b = {
            "accuracy": (tp + tn) / len(y),
            "balanced_accuracy": (tp / (tp + fn) + tn / (tn + fp)) / 2,
            "f1": f1_pos,
            "f1_macro": (f1_pos + f1_neg) / 2,
            "mcc": (tp * tn - fp * fn)
            / float(np.sqrt(float(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))),
            "auroc": roc_auc_score(y, scores.interaction_probability),
            "auprc": average_precision_score(y, scores.interaction_probability),
        }
        panel_b = published[published.panel == "B"].set_index("metric")
        report.compare(
            "fig1 panel B, recomputed from the per-pair scores",
            panel_b.loc[list(expected_b)].reset_index(),
            pd.DataFrame({"metric": list(expected_b), "value": list(expected_b.values())}),
            ["value"],
        )

        overlap = pd.read_json(data_dir / "fold_overlap.json", orient="index").loc["folds"][0]
        folds = _published(cfg, "fig1_coral_validation_folds.csv")
        source = pd.DataFrame(overlap).T.rename_axis("fold").reset_index()
        source["fold"] = source.fold.astype(int)
        merged = folds.merge(source, on="fold", how="inner", suffixes=("", "_src"))
        columns = [c for c in source.columns if c != "fold" and f"{c}_src" in merged]
        report.compare_merged("fig1 fold overlap, against fold_overlap.json", merged, columns)


def check_linear_probing(cfg: DictConfig) -> None:
    """Figure 2 against the three tables step 5 of the probing pipeline wrote."""
    with _report("figure 2 - linear probing") as report:
        conf = cfg.figures.probing
        summary_dir = Path(conf.summary_dir)
        for suffix, filename in conf.tables.items():
            name = (
                "fig2_linear_probing.csv"
                if suffix == "per_rbp"
                else f"fig2_linear_probing_{suffix}.csv"
            )
            published = _published(cfg, name)
            source = pd.read_csv(summary_dir / filename)
            report.check(
                f"fig2 {name}, same columns as {filename}",
                list(published.columns) == list(source.columns),
                f"{list(published.columns)} vs {list(source.columns)}",
            )
            report.compare(f"fig2 {name}", published, source, list(published.columns))

        # The thresholded metrics are the one part of figure 2 the collect stage computes. It
        # builds them from the confusion matrix by hand, so the check asks sklearn instead.
        from sklearn.metrics import (
            accuracy_score,
            balanced_accuracy_score,
            f1_score,
            matthews_corrcoef,
        )

        published = _published(cfg, "fig2_linear_probing_metrics.csv")
        threshold = float(conf.threshold)
        expected = []
        for (rbp, feature_set), path in probe_predictions(conf).items():
            frame = pd.read_parquet(path, columns=["label", "score"], use_threads=False)
            y = frame.label.to_numpy().astype(int)
            p = (frame.score.to_numpy() > threshold).astype(int)
            expected.append(
                {
                    "rbp": rbp,
                    "feature_set": feature_set,
                    "test_windows": len(y),
                    "positives": int(y.sum()),
                    "accuracy": accuracy_score(y, p),
                    "balanced_accuracy": balanced_accuracy_score(y, p),
                    "macro_f1": f1_score(y, p, average="macro"),
                    "f1_pos": f1_score(y, p, pos_label=1),
                    "f1_neg": f1_score(y, p, pos_label=0),
                    "mcc": matthews_corrcoef(y, p),
                }
            )
        keys = ["rbp", "feature_set"]
        merged = published.merge(
            pd.DataFrame(expected), on=keys, how="inner", suffixes=("", "_src")
        )
        columns = [c for c in expected[0] if c not in keys]
        report.compare_merged("fig2 thresholded metrics, recomputed with sklearn", merged, columns)
        report.check(
            "fig2 thresholded metrics, every published row was matched",
            len(merged) == len(published),
            f"{len(published) - len(merged)} unmatched",
        )

        means = _published(cfg, "fig2_linear_probing_metrics_mean.csv")
        recomputed = summarise_threshold_metrics(published)
        report.compare(
            "fig2 thresholded means, re-aggregated over RBPs",
            means.sort_values(["feature_set", "metric"], ignore_index=True),
            recomputed.sort_values(["feature_set", "metric"], ignore_index=True),
            ["n", "mean", "sd", "median", "min", "max"],
        )


def check_zero_shot_length(cfg: DictConfig) -> None:
    """Figure 3 against the P2 baseline tables and the RNA-FM context summary."""
    with _report("figure 3 - zero-shot CORAL and window length") as report:
        conf = cfg.figures.zero_shot
        baseline = Path(conf.baseline_dir)
        published = _published(cfg, "fig3_zero_shot_length.csv")

        source = pd.read_csv(baseline / "summary.csv")
        source = source[(source.kind == "run") & source.metric.isin(ZERO_SHOT_METRICS)]
        source = source.rename(columns={"name": "run", "group": "group"})
        p2 = published[published.source == "P2 (all 1,170,006 sites)"]
        keys = ["run", "metric", "group"]
        merged = p2.merge(source, on=keys, how="inner", suffixes=("", "_src"))
        columns = [
            c
            for c in (
                "mean",
                "median",
                "rbps_low",
                "rbps_high",
                "wilcoxon_p",
                "rbps",
                "experiments",
            )
            if f"{c}_src" in merged
        ]
        report.compare_merged(
            "fig3 aggregates, P2 arms against baseline/summary.csv", merged, columns
        )
        report.check(
            "fig3 aggregates, every P2 row was matched",
            len(merged) == len(p2),
            f"{len(p2) - len(merged)} unmatched",
        )

        rna_fm = pd.read_csv(Path(conf.rna_fm_context_dir) / "summary.csv")
        rna_fm = rna_fm[
            (rna_fm.kind == "source") & (rna_fm.name == "window") & (rna_fm.subset == "all")
        ]
        rna_fm = rna_fm.rename(
            columns={"cell_line": "group", "ci_low": "rbps_low", "ci_high": "rbps_high"}
        )
        arm = published[published.source == "context experiment, 201 nt arm"]
        merged = arm.merge(rna_fm, on=["metric", "group"], how="inner", suffixes=("", "_src"))
        report.compare_merged(
            "fig3 aggregates, the RNA-FM 201 nt arm",
            merged,
            ["mean", "median", "rbps_low", "rbps_high"],
        )

        per_rbp = _published(cfg, "fig3_zero_shot_length_per_rbp.csv")
        source = pd.read_csv(baseline / "metrics.csv")
        metrics = [m for m in ZERO_SHOT_METRICS if m in source and m in per_rbp]
        merged = per_rbp.merge(
            source[["run", "rbp", "cell_line", *metrics]],
            on=["run", "rbp", "cell_line"],
            how="inner",
            suffixes=("", "_src"),
        )
        report.compare_merged("fig3 per RBP, against baseline/metrics.csv", merged, metrics)
        report.check(
            "fig3 per RBP, every published row was matched",
            len(merged) == len(per_rbp),
            f"{len(per_rbp) - len(merged)} unmatched",
        )

        runs = pd.read_csv(baseline / "runs.csv")
        report.check(
            "fig3 provenance, the run labels are the ones in runs.csv",
            set(published.run.dropna()) <= set(runs.run) | {"frozen_rna_fm_l201"},
            "a run id is in no source table",
        )


def check_sequence_context(cfg: DictConfig) -> None:
    """Figure 4 against the summary of each context experiment."""
    with _report("figure 4 - extended sequence context") as report:
        absolute = _published(cfg, "fig4_sequence_context.csv")
        differences = _published(cfg, "fig4_sequence_context_differences.csv")
        pattern, replacement = CONTEXT_ARM_ACCOUNT

        for experiment, path in cfg.figures.context.experiments.items():
            summary = pd.read_csv(path)
            summary["name"] = summary.name.str.replace(pattern, replacement, regex=True)
            for kind, published in (("source", absolute), ("difference", differences)):
                source = summary[summary.kind == kind].drop(columns=["kind"])
                mine = published[published.experiment == experiment]
                keys = ["cell_line", "subset", "name", "metric"]
                merged = mine.merge(source, on=keys, how="inner", suffixes=("", "_src"))
                columns = [c for c in source.columns if f"{c}_src" in merged]
                report.compare_merged(f"fig4 {experiment}, {kind} rows", merged, columns)
                report.check(
                    f"fig4 {experiment}, every {kind} row was matched",
                    len(merged) == len(mine),
                    f"{len(mine) - len(merged)} unmatched",
                )
