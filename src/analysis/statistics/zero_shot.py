"""Zero-shot CORAL on eCLIP: is any arm above chance, does the encoder matter, does width?

Eight runs scored on the same 1,170,006 sites, 98 RBPs, 140 experiments (RBP x cell line).
What the design allows:

the unit is the RBP
    An RBP's value is the mean over its cell lines, the aggregation the project published. The
    140 experiments are **not** 140 independent observations: 42 RBPs are assayed twice and
    their two values correlate at Spearman 0.63-0.87, so the experiment-level counts are
    reported as a description and never as a sample size.
clustering is already in the draws
    P2 of the failure analysis bootstrapped whole genes and saved every replicate
    (``baseline/rbps/<RBP>/replicates.npz``), with one shared set of gene draws for every run
    and RBP. The draws are read, averaged over cell lines **inside each draw**, and used for
    the per-RBP intervals and for the two-level interval of each mean. Nothing is recomputed.
only within-group comparisons
    The five length arms share the released checkpoint; the three fold-256 arms share the
    training fold, the head and the width. A comparison across the two groups would change the
    training data and the head at the same time, so none is declared in the config.

What the design does not allow is a comparison with figure 1: that is CORAL's own validation
fold, a pair-level task, with the epoch chosen on the split it is reported on.
"""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np
import pandas as pd

from src.analysis.statistics import testing

if TYPE_CHECKING:
    from omegaconf import DictConfig


def run(cfg: DictConfig) -> None:
    """Write the zero-shot stage's tables to ``statistics.dir``."""
    conf = cfg.statistics.zero_shot
    stats = cfg.statistics
    out = Path(stats.dir)
    out.mkdir(parents=True, exist_ok=True)
    runs = list(conf.runs)
    metrics = list(conf.metrics)

    point, draws, rbps = _load(conf, runs, metrics)
    experiments = _experiment_counts(conf, metrics)
    _write(_checks(conf, point, draws, runs, metrics, rbps), out / "zero_shot_checks.csv")
    _write(
        _descriptives(stats, conf, point, draws, runs, metrics, experiments),
        out / "zero_shot_descriptives.csv",
    )
    _write(_vs_chance(stats, conf, point, draws, runs), out / "zero_shot_vs_chance.csv")
    contrasts, consistency = _contrasts(stats, conf, point, draws, metrics, rbps)
    _write(contrasts, out / "zero_shot_contrasts.csv")
    _write(consistency, out / "zero_shot_consistency.csv")
    _write(_trend(stats, conf, point, metrics, rbps), out / "zero_shot_length_trend.csv")


# ---------------------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------------------


def _load(
    conf: DictConfig, runs: list[str], metrics: list[str]
) -> tuple[pd.DataFrame, dict[tuple[str, str], np.ndarray], list[str]]:
    """Per-RBP values and gene-bootstrap draws, averaged over an RBP's cell lines.

    Returns
    -------
    point : pandas.DataFrame
        ``rbp``, ``run``, ``metric``, ``value``, ``cell_lines``, ``n_sites``, ``n_genes``.
    draws : dict
        ``(metric, run)`` -> ``[rbps, resamples]`` in the order of ``rbps``.
    rbps : list of str
    """
    folder = Path(conf.baseline_dir)
    per_experiment = pd.read_csv(folder / "metrics.csv")
    rbps = sorted(per_experiment.rbp.unique())
    point = (
        per_experiment.melt(
            id_vars=["run", "rbp", "cell_line", "n_sites", "n_genes"],
            value_vars=metrics,
            var_name="metric",
            value_name="value",
        )
        .groupby(["rbp", "run", "metric"], as_index=False)
        .agg(
            value=("value", "mean"),
            cell_lines=("cell_line", "nunique"),
            n_sites=("n_sites", "sum"),
            n_genes=("n_genes", "max"),
        )
    )
    stacks: dict[tuple[str, str], list[np.ndarray]] = {
        (metric, run): [] for metric in metrics for run in runs
    }
    for rbp in rbps:
        loaded = np.load(folder / "rbps" / rbp / "replicates.npz", allow_pickle=False)
        order = {str(name): i for i, name in enumerate(loaded["runs"])}
        index = {str(name): i for i, name in enumerate(loaded["metrics"])}
        values = loaded["values"]
        for metric in metrics:
            # Mean over the RBP's own cell lines, inside each draw: a gene drawn twice counts
            # twice in both cell lines of that RBP, which is what clustering by gene means.
            averaged = values[:, :, index[metric], :].mean(axis=1)
            for run in runs:
                stacks[(metric, run)].append(averaged[order[run]].astype(np.float64))
    draws = {key: np.vstack(value) for key, value in stacks.items()}
    return point, draws, rbps


def _experiment_counts(conf: DictConfig, metrics: list[str]) -> pd.DataFrame:
    """How many of the 140 experiments sit significantly on either side of the null.

    Read from the published per-experiment intervals, not recomputed. These are counts of
    experiments, a description of how the effect is spread, never a sample size.
    """
    intervals = pd.read_csv(Path(conf.baseline_dir) / "intervals.csv")
    intervals = intervals[intervals.metric.isin(metrics)]
    intervals = intervals.assign(
        below=intervals.high < intervals.null, above=intervals.low > intervals.null
    )
    return intervals.groupby(["run", "metric"], as_index=False).agg(
        experiments=("estimate", "size"),
        experiments_ci_below_null=("below", "sum"),
        experiments_ci_above_null=("above", "sum"),
    )


# ---------------------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------------------


def _checks(
    conf: DictConfig,
    point: pd.DataFrame,
    draws: dict[tuple[str, str], np.ndarray],
    runs: list[str],
    metrics: list[str],
    rbps: list[str],
) -> pd.DataFrame:
    """Do the saved draws centre on the values they were drawn around?"""
    rows: list[dict[str, Any]] = [
        {"check": "RBPs", "value": float(len(rbps)), "expected": float(len(rbps))},
        {
            "check": "run x metric x RBP values",
            "value": float(len(point[point.run.isin(runs) & point.metric.isin(metrics)])),
            "expected": float(len(runs) * len(metrics) * len(rbps)),
        },
    ]
    gaps = []
    for metric in metrics:
        for run in runs:
            values = (
                point[(point.run == run) & (point.metric == metric)]
                .set_index("rbp")
                .loc[rbps, "value"]
                .to_numpy()
            )
            gaps.append(np.abs(draws[(metric, run)].mean(axis=1) - values).max())
    rows.append(
        {
            # The bootstrap mean is not the point estimate, only close to it; anything beyond a
            # few thousandths would mean the draws belong to other numbers than metrics.csv.
            "check": "max |mean of the draws - per-RBP value|",
            "value": float(max(gaps)),
            "expected": 0.0,
        }
    )
    frame = pd.DataFrame(rows)
    frame["tolerance"] = [0.0, 0.0, 0.005]
    frame["passed"] = (frame.value - frame.expected).abs() <= frame.tolerance
    return frame


def _descriptives(
    stats: DictConfig,
    conf: DictConfig,
    point: pd.DataFrame,
    draws: dict[tuple[str, str], np.ndarray],
    runs: list[str],
    metrics: list[str],
    experiments: pd.DataFrame,
) -> pd.DataFrame:
    """Each run's metric over the 98 RBPs, with both levels of uncertainty."""
    rows = []
    for metric in metrics:
        for run in runs:
            meta = conf.runs[run]
            frame = point[(point.run == run) & (point.metric == metric)].set_index("rbp")
            values = frame["value"]
            rows.append(
                {
                    "run": run,
                    "label": meta["label"],
                    "group": meta["group"],
                    "encoder": meta["encoder"],
                    "length": meta["length"],
                    "training": meta["training"],
                    "metric": metric,
                    "unit": "RBP (mean over its cell lines)",
                    **testing.describe(values, float(stats.level)),
                    **testing.bootstrap_mean(
                        values,
                        int(stats.bootstrap.resamples),
                        [int(stats.seed), 10],
                        float(stats.level),
                    ),
                    **testing.two_level_bootstrap(
                        list(draws[(metric, run)]),
                        int(stats.bootstrap.resamples),
                        [int(stats.seed), 11],
                        float(stats.level),
                    ),
                    "rbps_above_null": int((values > float(conf.null_value)).sum()),
                    "sites": int(frame["n_sites"].sum()),
                }
            )
    table = pd.DataFrame(rows)
    return table.merge(experiments, on=["run", "metric"], how="left")


def _vs_chance(
    stats: DictConfig,
    conf: DictConfig,
    point: pd.DataFrame,
    draws: dict[tuple[str, str], np.ndarray],
    runs: list[str],
) -> pd.DataFrame:
    """Is a run's mean over RBPs away from chance? One family per metric, Holm over the runs.

    The eight runs are **not** independent tests: they score the same sites, and the two
    longest length arms correlate at Spearman 0.976. Holm is still applied, because it is
    valid under any dependence, and it is conservative here rather than anti-conservative.
    """
    null = float(conf.null_value)
    rows = []
    for metric in list(conf.chance_metrics):
        for run in runs:
            values = (
                point[(point.run == run) & (point.metric == metric)]
                .set_index("rbp")["value"]
                .to_numpy()
            )
            d = values - null
            rows.append(
                {
                    "family": f"{metric} vs chance",
                    "run": run,
                    "label": conf.runs[run]["label"],
                    "metric": metric,
                    "null": null,
                    "unit": "RBP (mean over its cell lines)",
                    **testing.effect_sizes(
                        d,
                        int(stats.bootstrap.resamples),
                        [int(stats.seed), 12],
                        float(stats.level),
                    ),
                    **testing.paired_tests(
                        d,
                        int(stats.permutations),
                        int(stats.exact_max),
                        [int(stats.seed), 13],
                    ),
                    **testing.two_level_bootstrap(
                        [row - null for row in draws[(metric, run)]],
                        int(stats.bootstrap.resamples),
                        [int(stats.seed), 14],
                        float(stats.level),
                    ),
                    **testing.tost(d, float(stats.equivalence_margin), float(stats.level)),
                    "direction": "below chance" if d.mean() < 0 else "above chance",
                }
            )
    frame = testing.holm_within(pd.DataFrame(rows), "family", "wilcoxon_p", "holm_wilcoxon_p")
    return testing.holm_within(frame, "family", "permutation_p", "holm_p")


def _contrasts(
    stats: DictConfig,
    conf: DictConfig,
    point: pd.DataFrame,
    draws: dict[tuple[str, str], np.ndarray],
    metrics: list[str],
    rbps: list[str],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """The declared paired contrasts, for every metric, and how they spread over the RBPs."""
    summary, spread = [], []
    for metric in metrics:
        # reindex: the draws were stacked in the order of rbps, so the table must follow it.
        wide = _wide(point, metric, rbps)
        for item in conf.contrasts:
            a, b = item["a"], item["b"]
            d = (wide[a] - wide[b]).to_numpy()
            gene = list(draws[(metric, a)] - draws[(metric, b)])
            sizes = testing.effect_sizes(
                d, int(stats.bootstrap.resamples), [int(stats.seed), 15], float(stats.level)
            )
            favours = [_favours(values, float(stats.level)) for values in gene]
            summary.append(
                {
                    "family": item["family"],
                    "role": item["role"],
                    "metric": metric,
                    "a": a,
                    "b": b,
                    "comparison": f"{conf.runs[a]['label']} - {conf.runs[b]['label']}",
                    "held_fixed": _held_fixed(conf, a, b),
                    "unit": "RBP (mean over its cell lines)",
                    **sizes,
                    **testing.two_level_bootstrap(
                        gene,
                        int(stats.bootstrap.resamples),
                        [int(stats.seed), 16],
                        float(stats.level),
                    ),
                    **testing.paired_tests(
                        d, int(stats.permutations), int(stats.exact_max), [int(stats.seed), 17]
                    ),
                    **testing.tost(d, float(stats.equivalence_margin), float(stats.level)),
                    "rbps_ci_favours_a": favours.count("a"),
                    "rbps_ci_favours_b": favours.count("b"),
                    "practically_small": bool(
                        abs(sizes["mean"]) <= float(stats.relevance_threshold)
                    ),
                }
            )
            spread.append(
                {
                    "family": item["family"],
                    "metric": metric,
                    "a": a,
                    "b": b,
                    "comparison": f"{conf.runs[a]['label']} - {conf.runs[b]['label']}",
                    "mean": sizes["mean"],
                    **testing.concentration(d, float(stats.concentration_share)),
                }
            )
    frame = pd.DataFrame(summary)
    frame["family_metric"] = frame.family + " | " + frame.metric
    frame = testing.holm_within(frame, "family_metric", "wilcoxon_p", "holm_wilcoxon_p")
    frame = testing.holm_within(frame, "family_metric", "permutation_p", "holm_p")
    return frame, pd.DataFrame(spread)


def _trend(
    stats: DictConfig,
    conf: DictConfig,
    point: pd.DataFrame,
    metrics: list[str],
    rbps: list[str],
) -> pd.DataFrame:
    """The window-length trend fitted inside each RBP: slope per doubling, and monotonicity."""
    ladder = list(conf.trend.runs)
    lengths = [float(x) for x in conf.trend.lengths]
    rows = []
    for metric in metrics:
        fitted = testing.unit_trend(_wide(point, metric, rbps)[ladder].to_numpy(), lengths)
        for name, values in fitted.items():
            rows.append(
                {
                    "metric": metric,
                    "statistic": {"slope": "slope per doubling", "spearman": "rank correlation"}[
                        name
                    ],
                    "levels": len(lengths),
                    "unit": "RBP (mean over its cell lines)",
                    **testing.effect_sizes(
                        values,
                        int(stats.bootstrap.resamples),
                        [int(stats.seed), 18],
                        float(stats.level),
                    ),
                    **testing.paired_tests(
                        values,
                        int(stats.permutations),
                        int(stats.exact_max),
                        [int(stats.seed), 19],
                    ),
                    "rbps_monotone_up": (
                        int(np.nansum(values >= 1.0)) if name == "spearman" else np.nan
                    ),
                }
            )
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------------------


def _wide(point: pd.DataFrame, metric: str, rbps: list[str]) -> pd.DataFrame:
    """One metric as ``[RBP, run]``, in the RBP order the draws were stacked in."""
    table = point[point.metric == metric].pivot(index="rbp", columns="run", values="value")
    return table.reindex(rbps)


def _held_fixed(conf: DictConfig, a: str, b: str) -> str:
    """What the two runs share, so a reader can see what the contrast isolates."""
    first, second = conf.runs[a], conf.runs[b]
    same = [key for key in ("encoder", "length", "training") if first[key] == second[key]]
    return ", ".join(f"{key}={first[key]}" for key in same) or "nothing"


def _favours(values: np.ndarray, level: float) -> str:
    """Which side one RBP's gene-bootstrap interval excludes zero on."""
    tail = (1 - level) / 2 * 100
    low, high = np.nanpercentile(values, [tail, 100 - tail])
    if low > 0:
        return "a"
    if high < 0:
        return "b"
    return ""


def _write(frame: pd.DataFrame, path: Path) -> None:
    """Write one table and say so."""
    frame.to_csv(path, index=False)
    print(f"{path.name:<34} {len(frame):>5} rows")
