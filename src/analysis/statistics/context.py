"""Extended sequence context: three experiments, three answers, and no pooling between them.

What separates them is the readout, and it decides what a null means:

fixed readout, wider input (RNA-FM, HydraRNA)
    The 201-nt slice that is scored is the same in every arm; only how much sequence the
    encoder saw around it changes. A difference of zero here means the extra context did not
    change the **ranking** - it does not mean the representation is unchanged, and the
    project's own correlations (rho = 0.68, 13-15 % of windows change predicted class) show it
    is not. Because these are claims of no effect, each one gets an equivalence test as well as
    a p-value.

a representation the probe can use (the collaborator's ladder)
    Context widens and a fresh probe is fitted on the result. This is the one setting where
    context helps, and it is a different dataset build, encoder size and probe family, so its
    numbers are never placed beside the benchmark's.

The subsets are also not comparable with one another: RNA-FM's row is the whole benchmark,
HydraRNA's two rows are genes of 1,001-10,240 nt (1.15 % of sites) and genes over 10,240 nt.
Each contrast is paired **inside its own subset**, which is what makes it interpretable, and
the tables carry the subset's size on every row so no reader can line them up by accident.

Unlike the other stages this one has no two-level interval: the comparisons saved each
experiment's gene-bootstrap interval but not its draws, so the mean over RBPs carries the
between-RBP uncertainty alone. The ``clustering`` column says so on every row.
"""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np
import pandas as pd

from src.analysis.statistics import testing

if TYPE_CHECKING:
    from omegaconf import DictConfig

#: What the mean over RBPs in this stage does and does not carry.
CLUSTERING = "gene bootstrap per experiment (published); RBP-level uncertainty only"


def run(cfg: DictConfig) -> None:
    """Write the sequence-context stage's tables to ``statistics.dir``."""
    conf = cfg.statistics.context
    stats = cfg.statistics
    out = Path(stats.dir)
    out.mkdir(parents=True, exist_ok=True)

    loaded = {name: _load(item) for name, item in conf.experiments.items()}
    _write(_checks(conf, loaded), out / "context_checks.csv")
    _write(_descriptives(stats, conf, loaded), out / "context_descriptives.csv")
    _write(_contrasts(stats, conf, loaded), out / "context_contrasts.csv")
    _write(_strata(stats, conf), out / "context_strata.csv")
    ladder, trend = _ladder(stats, conf)
    _write(ladder, out / "context_ladder.csv")
    _write(trend, out / "context_ladder_trend.csv")


# ---------------------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------------------


def _load(item: DictConfig) -> dict[str, pd.DataFrame]:
    """One experiment's absolute metrics and its paired differences."""
    folder = Path(item["dir"])
    return {
        "metrics": pd.read_csv(folder / "metrics.csv"),
        "differences": pd.read_csv(folder / "differences.csv"),
    }


def _per_rbp(frame: pd.DataFrame, column: str) -> pd.DataFrame:
    """An RBP's value is the mean over its cell lines, as every other stage aggregates."""
    return frame.groupby("rbp", as_index=False).agg(
        value=(column, "mean"), cell_lines=("cell_line", "nunique")
    )


# ---------------------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------------------


def _checks(conf: DictConfig, loaded: dict[str, dict[str, pd.DataFrame]]) -> pd.DataFrame:
    """Is every declared arm and contrast present, on the RBPs the experiment claims?"""
    rows: list[dict[str, Any]] = []
    for name, item in conf.experiments.items():
        differences = loaded[name]["differences"]
        wanted = [c["pair"] for c in item.contrasts]
        rows.append(
            {
                "experiment": name,
                "check": "declared contrasts present",
                "value": float(sum(p in set(differences.pair) for p in wanted)),
                "expected": float(len(wanted)),
            }
        )
        rows.append(
            {
                "experiment": name,
                "check": "RBPs in the primary contrast",
                "value": float(
                    differences[differences.pair == wanted[0]].rbp.nunique(),
                ),
                "expected": 98.0,
            }
        )
    frame = pd.DataFrame(rows)
    frame["passed"] = frame.value == frame.expected
    return frame


def _descriptives(
    stats: DictConfig, conf: DictConfig, loaded: dict[str, dict[str, pd.DataFrame]]
) -> pd.DataFrame:
    """Every arm's absolute metric over the RBPs of its own subset."""
    metric = str(conf.metric)
    rows = []
    for name, item in conf.experiments.items():
        metrics = loaded[name]["metrics"]
        metrics = metrics[metrics.subset == "all"]
        for arm in sorted(metrics.source.unique()):
            per_rbp = _per_rbp(metrics[metrics.source == arm], metric)
            rows.append(
                {
                    "experiment": name,
                    "encoder": item["encoder"],
                    "subset_sites": item["sites"],
                    "arm": arm,
                    "metric": metric,
                    "unit": "RBP (mean over its cell lines)",
                    "clustering": CLUSTERING,
                    **testing.describe(per_rbp["value"], float(stats.level)),
                    **testing.bootstrap_mean(
                        per_rbp["value"],
                        int(stats.bootstrap.resamples),
                        [int(stats.seed), 20],
                        float(stats.level),
                    ),
                    "sites": int(metrics[metrics.source == arm].sites.sum()),
                }
            )
    return pd.DataFrame(rows)


def _contrasts(
    stats: DictConfig, conf: DictConfig, loaded: dict[str, dict[str, pd.DataFrame]]
) -> pd.DataFrame:
    """The declared contrasts, each paired inside its own experiment and subset."""
    metrics = [str(conf.metric), str(conf.sensitivity_metric)]
    rows = []
    for name, item in conf.experiments.items():
        differences = loaded[name]["differences"]
        for contrast in item.contrasts:
            for metric in metrics:
                for subset in list(conf.subsets):
                    chosen = differences[
                        (differences.pair == contrast["pair"])
                        & (differences.metric == metric)
                        & (differences.subset == subset)
                    ]
                    if chosen.empty:
                        continue
                    per_rbp = _per_rbp(chosen, "difference")
                    d = per_rbp["value"].to_numpy()
                    sizes = testing.effect_sizes(
                        d,
                        int(stats.bootstrap.resamples),
                        [int(stats.seed), 21],
                        float(stats.level),
                    )
                    rows.append(
                        {
                            "experiment": name,
                            "encoder": item["encoder"],
                            "subset_sites": item["sites"],
                            "family": f"{name} | {metric} | {subset}",
                            "role": contrast["role"],
                            "contrast": contrast["pair"],
                            "question": contrast["question"],
                            "metric": metric,
                            "subset": subset,
                            "unit": "RBP (mean over its cell lines)",
                            "clustering": CLUSTERING,
                            "comparable_with": f"other arms of {name} only",
                            **sizes,
                            **testing.paired_tests(
                                d,
                                int(stats.permutations),
                                int(stats.exact_max),
                                [int(stats.seed), 22],
                            ),
                            **testing.tost(d, float(stats.equivalence_margin), float(stats.level)),
                            **testing.concentration(d, float(stats.concentration_share)),
                            # Published per-experiment intervals, a description of spread.
                            "experiments": len(chosen),
                            "experiments_ci_above_0": int((chosen.ci_low > 0).sum()),
                            "experiments_ci_below_0": int((chosen.ci_high < 0).sum()),
                            "practically_small": bool(
                                abs(sizes["mean"]) <= float(stats.relevance_threshold)
                            ),
                        }
                    )
    frame = pd.DataFrame(rows)
    frame = testing.holm_within(frame, "family", "wilcoxon_p", "holm_wilcoxon_p")
    return testing.holm_within(frame, "family", "permutation_p", "holm_p")


def _strata(stats: DictConfig, conf: DictConfig) -> pd.DataFrame:
    """The same contrast inside each region, where the project's one local claim was made."""
    rows = []
    for name, item in conf.experiments.items():
        path = Path(item["dir"]) / "strata.csv"
        if not path.exists():
            continue
        strata = pd.read_csv(path)
        strata = strata[
            (strata.kind == "difference") & (strata.stratum == str(conf.strata.stratum))
        ]
        for pair in list(conf.strata.pairs):
            for value in list(conf.strata.levels):
                chosen = strata[(strata.name == pair) & (strata.value == value)]
                if chosen.empty:
                    continue
                per_rbp = _per_rbp(chosen, str(conf.metric))
                d = per_rbp["value"].dropna().to_numpy()
                rows.append(
                    {
                        "experiment": name,
                        "subset_sites": item["sites"],
                        "family": f"{name} | {pair} | {conf.strata.stratum}",
                        "contrast": pair,
                        "stratum": str(conf.strata.stratum),
                        "value": value,
                        "metric": str(conf.metric),
                        "unit": "RBP (mean over its cell lines)",
                        "clustering": CLUSTERING,
                        "sites": int(chosen.sites.sum()),
                        **testing.effect_sizes(
                            d,
                            int(stats.bootstrap.resamples),
                            [int(stats.seed), 23],
                            float(stats.level),
                        ),
                        **testing.paired_tests(
                            d,
                            int(stats.permutations),
                            int(stats.exact_max),
                            [int(stats.seed), 24],
                        ),
                        **testing.tost(d, float(stats.equivalence_margin), float(stats.level)),
                    }
                )
    frame = pd.DataFrame(rows)
    if frame.empty:
        return frame
    frame = testing.holm_within(frame, "family", "wilcoxon_p", "holm_wilcoxon_p")
    return testing.holm_within(frame, "family", "permutation_p", "holm_p")


# ---------------------------------------------------------------------------------------
# The collaborator's probe ladder
# ---------------------------------------------------------------------------------------


def _ladder_table(conf: DictConfig) -> dict[str, pd.DataFrame]:
    """The ladder as ``[RBP, context]`` per eval set, keeping only complete ladders.

    An RBP with two rows for one width (a second layer-selection variant) is averaged; how many
    were averaged is reported by :func:`_ladder`.
    """
    ladder = conf.probe_ladder
    table = pd.read_csv(Path(ladder.table))
    table = table[
        table.thread.str.startswith(str(ladder.thread_prefix))
        & (table.encoder == str(ladder.encoder))
        & (table.metric == str(ladder.metric))
        & table.condition.isin(list(ladder.conditions))
    ]
    out = {}
    for dataset in list(ladder.datasets):
        chosen = table[table.eval_dataset == dataset]
        wide = chosen.pivot_table(index="rbp", columns="condition", values="value")
        wide = wide.reindex(columns=list(ladder.conditions)).dropna()
        wide.attrs["averaged"] = int((chosen.groupby(["rbp", "condition"]).size() > 1).sum())
        out[dataset] = wide
    return out


def _ladder(stats: DictConfig, conf: DictConfig) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Each width against the narrowest, the saturation step, and the within-RBP trend."""
    ladder = conf.probe_ladder
    tables = _ladder_table(conf)
    pooled = pd.concat(tables.values())
    groups = {**{name: frame for name, frame in tables.items()}, "pooled (two protocols)": pooled}
    baseline = str(ladder.baseline)
    rows, trend_rows = [], []
    for group, wide in groups.items():
        note = (
            "two eval sets of different protocols, pooled only because the audit quotes it"
            if group.startswith("pooled")
            else "one eval set, one protocol"
        )
        pairs = [(c, baseline) for c in list(ladder.conditions) if c != baseline]
        pairs.append((str(ladder.saturation["a"]), str(ladder.saturation["b"])))
        for a, b in pairs:
            d = (wide[a] - wide[b]).to_numpy()
            family = (
                f"{group} | saturation" if b != baseline else f"{group} | context vs {baseline}"
            )
            sizes = testing.effect_sizes(
                d, int(stats.bootstrap.resamples), [int(stats.seed), 25], float(stats.level)
            )
            rows.append(
                {
                    "group": group,
                    "note": note,
                    "family": family,
                    "role": "confirmatory" if b == baseline else "secondary",
                    "a": a,
                    "b": b,
                    "contrast": f"{a} - {b}",
                    "metric": str(ladder.metric),
                    "unit": "RBP (one probe per RBP, layer chosen on validation)",
                    "comparable_with": "other rows of this ladder only; not the benchmark",
                    **sizes,
                    **testing.paired_tests(
                        d, int(stats.permutations), int(stats.exact_max), [int(stats.seed), 26]
                    ),
                    **testing.tost(d, float(stats.equivalence_margin), float(stats.level)),
                    **testing.concentration(d, float(stats.concentration_share)),
                    "practically_small": bool(
                        abs(sizes["mean"]) <= float(stats.relevance_threshold)
                    ),
                }
            )
        fitted = testing.unit_trend(
            wide[list(ladder.trend_conditions)].to_numpy(), [float(x) for x in ladder.trend_levels]
        )
        for statistic, values in fitted.items():
            trend_rows.append(
                {
                    "group": group,
                    "note": note,
                    "metric": str(ladder.metric),
                    "statistic": {
                        "slope": "slope per doubling of the context",
                        "spearman": "rank correlation",
                    }[statistic],
                    "levels": len(ladder.trend_levels),
                    "levels_note": "context_all is not a width and enters only as saturation",
                    "rbps_averaged_over_layer_variants": int(wide.attrs.get("averaged", 0)),
                    **testing.effect_sizes(
                        values,
                        int(stats.bootstrap.resamples),
                        [int(stats.seed), 27],
                        float(stats.level),
                    ),
                    **testing.paired_tests(
                        values,
                        int(stats.permutations),
                        int(stats.exact_max),
                        [int(stats.seed), 28],
                    ),
                    "rbps_monotone_up": (
                        int(np.nansum(values >= 1.0)) if statistic == "spearman" else np.nan
                    ),
                }
            )
    frame = testing.holm_within(pd.DataFrame(rows), "family", "wilcoxon_p", "holm_wilcoxon_p")
    frame = testing.holm_within(frame, "family", "permutation_p", "holm_p")
    return frame, pd.DataFrame(trend_rows)


def _write(frame: pd.DataFrame, path: Path) -> None:
    """Write one table and say so."""
    frame.to_csv(path, index=False)
    print(f"{path.name:<34} {len(frame):>5} rows")
