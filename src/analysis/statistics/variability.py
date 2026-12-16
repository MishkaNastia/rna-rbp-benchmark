"""Variability across RBPs: is the spread real, does it replicate, do the models agree?

Performance differs a great deal between RBPs in every experiment. Three separate questions
sit behind that, and the stage keeps them apart because they have different answers:

is the spread real?
    An RBP's value is itself estimated from a finite sample, so some of the visible spread is
    sampling noise. Subtracting the mean within-RBP variance - the variance of that RBP's own
    gene bootstrap - from the variance of the estimates leaves the between-RBP part, and its
    share says how much of the spread is signal. The same calculation is applied to the
    zero-shot arms and to the probes, so the two are described on one scale. ``tau`` and
    ``i2``, which the failure analysis already computed, are read in beside it.

does an RBP's value repeat?
    For the 42 RBPs assayed in both cell lines, the two values are a within-experiment
    replicate of a kind. The rank correlation between them is recomputed here from the per-RBP
    values, with a Fisher interval and an exact p, because the published table rounds the p to
    zero.

do the models agree about which RBPs are hard?
    Kendall's W across the arms of one group. This is a different question from "is arm A
    better than arm B": two arms can differ in level and still order the RBPs identically.
    Agreement is only asked inside a group whose arms are comparable by design.

The last table counts how consistently an RBP falls on one side of chance across the arms,
which is the concrete version of "the failure is RBP-specific and reproducible".
"""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np
import pandas as pd
from scipy import stats as scipy_stats

from src.analysis.statistics import testing
from src.probing.report import fisher_interval
from src.probing.report import label as probe_label

if TYPE_CHECKING:
    from omegaconf import DictConfig


def run(cfg: DictConfig) -> None:
    """Write the variability stage's tables to ``statistics.dir``."""
    conf = cfg.statistics.variability
    stats = cfg.statistics
    out = Path(stats.dir)
    out.mkdir(parents=True, exist_ok=True)

    zero_shot = _zero_shot(cfg)
    probing = _probing(cfg)
    _write(_between_rbp(conf, zero_shot, probing), out / "variability_between_rbp.csv")
    _write(_cell_lines(conf), out / "variability_cell_lines.csv")
    _write(_agreement(stats, conf, zero_shot, probing), out / "variability_rank_agreement.csv")
    _write(_extremes(conf, zero_shot), out / "variability_extremes.csv")


# ---------------------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------------------


def _zero_shot(cfg: DictConfig) -> pd.DataFrame:
    """Per-RBP value and within-RBP bootstrap SD of every zero-shot arm."""
    conf = cfg.statistics.variability
    metric = str(conf.metric)
    folder = Path(conf.baseline_dir)
    per_experiment = pd.read_csv(folder / "metrics.csv", engine="python")
    rbps = sorted(per_experiment.rbp.unique())
    runs = list(cfg.statistics.zero_shot.runs)
    rows = []
    for rbp in rbps:
        loaded = np.load(folder / "rbps" / rbp / "replicates.npz", allow_pickle=False)
        order = {str(name): i for i, name in enumerate(loaded["runs"])}
        index = {str(name): i for i, name in enumerate(loaded["metrics"])}
        averaged = loaded["values"][:, :, index[metric], :].mean(axis=1)
        point = per_experiment[per_experiment.rbp == rbp].groupby("run")[metric].mean()
        for run in runs:
            rows.append(
                {
                    "experiment": "zero-shot CORAL",
                    "arm": run,
                    "label": cfg.statistics.zero_shot.runs[run]["label"],
                    "group": cfg.statistics.zero_shot.runs[run]["group"],
                    "rbp": rbp,
                    "value": float(point[run]),
                    "within_sd": float(np.std(averaged[order[run]], ddof=1)),
                }
            )
    return pd.DataFrame(rows)


def _probing(cfg: DictConfig) -> pd.DataFrame:
    """Per-RBP value and within-RBP bootstrap SD of every probe feature set.

    The SD comes from the draws the probing stage cached; where that cache is absent the
    published interval's half-width over 1.96 stands in, which is what the interval implies.
    """
    stats = cfg.statistics
    published = pd.read_csv(
        Path(cfg.statistics.probing.summary_dir) / "auroc_per_rbp.csv", engine="python"
    )
    cache = Path(stats.cache_dir) / "probing_draws.npz"
    draws = np.load(cache, allow_pickle=False) if cache.exists() else None
    rows = []
    for _, row in published.iterrows():
        key = f"{row.rbp}|{row.feature_set}|full"
        if draws is not None and key in draws:
            within = float(np.std(draws[key], ddof=1))
        else:
            within = float((row.ci_high - row.ci_low) / (2 * 1.96))
        rows.append(
            {
                "experiment": "linear probing",
                "arm": row.feature_set,
                "label": probe_label(row.feature_set),
                "group": "probe feature sets",
                "rbp": row.rbp,
                "value": float(row.auroc),
                "within_sd": within,
            }
        )
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------------------


def _between_rbp(conf: DictConfig, zero_shot: pd.DataFrame, probing: pd.DataFrame) -> pd.DataFrame:
    """How much of each arm's spread between RBPs survives the within-RBP noise."""
    heterogeneity = pd.read_csv(Path(conf.baseline_dir) / "heterogeneity.csv", engine="python")
    heterogeneity = heterogeneity[heterogeneity.metric == str(conf.metric)]
    published = heterogeneity.set_index("run")[["tau", "i2", "q"]]
    rows = []
    for frame in (zero_shot, probing):
        for arm, group in frame.groupby("arm", sort=False):
            row: dict[str, Any] = {
                "experiment": group.experiment.iloc[0],
                "arm": arm,
                "label": group.label.iloc[0],
                "group": group.group.iloc[0],
                "metric": str(conf.metric),
                "rbps": len(group),
                "mean": float(group["value"].mean()),
                **testing.variance_share(group["value"], group["within_sd"]),
            }
            if arm in published.index:
                row.update(
                    {
                        "published_tau": float(published.loc[arm, "tau"]),
                        "published_i2": float(published.loc[arm, "i2"]),
                        "published_q": float(published.loc[arm, "q"]),
                    }
                )
            rows.append(row)
    return pd.DataFrame(rows)


def _cell_lines(conf: DictConfig) -> pd.DataFrame:
    """Does an RBP's value repeat in the other cell line? The 42 assayed in both."""
    metric = str(conf.metric)
    first, second = (str(x) for x in conf.cell_lines)
    per_experiment = pd.read_csv(Path(conf.baseline_dir) / "metrics.csv", engine="python")
    null = float(conf.null_value)
    rows = []
    for run, group in per_experiment.groupby("run", sort=False):
        wide = group.pivot(index="rbp", columns="cell_line", values=metric).dropna()
        if wide.empty or first not in wide or second not in wide:
            continue
        x, y = wide[first].to_numpy(), wide[second].to_numpy()
        result = scipy_stats.spearmanr(x, y)
        same_side = int(((x > null) == (y > null)).sum())
        # If the two cell lines were unrelated, the sides would agree this often by chance.
        share_first = float((x > null).mean())
        share_second = float((y > null).mean())
        expected = share_first * share_second + (1 - share_first) * (1 - share_second)
        rows.append(
            {
                "run": run,
                "metric": metric,
                "rbps_in_both": len(wide),
                "spearman": float(result.statistic),
                **fisher_interval(float(result.statistic), len(wide)),
                "spearman_p": float(result.pvalue),
                "pearson": float(np.corrcoef(x, y)[0, 1]),
                "same_side_of_null": same_side,
                "same_side_expected": float(expected * len(wide)),
                "same_side_p": float(scipy_stats.binomtest(same_side, len(wide), expected).pvalue),
            }
        )
    return pd.DataFrame(rows)


def _agreement(
    stats: DictConfig, conf: DictConfig, zero_shot: pd.DataFrame, probing: pd.DataFrame
) -> pd.DataFrame:
    """Kendall's W inside each group, and the spread of its pairwise rank correlations."""
    groups = {name: list(arms) for name, arms in conf.groups.items()}
    groups["probe feature sets"] = sorted(probing.arm.unique())
    everything = pd.concat([zero_shot, probing])
    rows = []
    for name, arms in groups.items():
        wide = (
            everything[everything.arm.isin(arms)]
            .pivot_table(index="rbp", columns="arm", values="value")
            .dropna()
        )
        if wide.shape[1] < 2:
            continue
        matrix = wide[list(wide.columns)].to_numpy().T
        pairwise = [
            float(scipy_stats.spearmanr(matrix[i], matrix[j]).statistic)
            for i in range(len(matrix))
            for j in range(i + 1, len(matrix))
        ]
        rows.append(
            {
                "group": name,
                "arms": int(wide.shape[1]),
                "metric": str(conf.metric),
                "unit": "RBP",
                **testing.kendall_w(matrix, int(stats.bootstrap.resamples), [int(stats.seed), 33]),
                "pairwise_spearman_min": float(np.min(pairwise)),
                "pairwise_spearman_median": float(np.median(pairwise)),
                "pairwise_spearman_max": float(np.max(pairwise)),
            }
        )
    return pd.DataFrame(rows)


def _extremes(conf: DictConfig, zero_shot: pd.DataFrame) -> pd.DataFrame:
    """The RBPs at each end, and how many arms put each of them on one side of chance."""
    null = float(conf.null_value)
    wide = zero_shot.pivot_table(index="rbp", columns="arm", values="value")
    summary = pd.DataFrame(
        {
            "rbp": wide.index,
            "mean_over_arms": wide.mean(axis=1).to_numpy(),
            "min_over_arms": wide.min(axis=1).to_numpy(),
            "max_over_arms": wide.max(axis=1).to_numpy(),
            "arms": int(wide.shape[1]),
            "arms_below_null": (wide < null).sum(axis=1).to_numpy(),
            "arms_above_null": (wide > null).sum(axis=1).to_numpy(),
        }
    ).sort_values("mean_over_arms")
    take = int(conf.extremes)
    ends = pd.concat(
        [summary.head(take).assign(end="lowest"), summary.tail(take).assign(end="highest")]
    )
    ends["always_below_null"] = ends.arms_below_null == ends.arms
    ends["always_above_null"] = ends.arms_above_null == ends.arms
    ends["metric"] = str(conf.metric)
    # Counted over all RBPs, not only the ends: the headline consistency statistic.
    ends["rbps_always_below_null"] = int((summary.arms_below_null == summary.arms).sum())
    ends["rbps_always_above_null"] = int((summary.arms_above_null == summary.arms).sum())
    ends["rbps_total"] = len(summary)
    return ends


def _write(frame: pd.DataFrame, path: Path) -> None:
    """Write one table and say so."""
    frame.to_csv(path, index=False)
    print(f"{path.name:<34} {len(frame):>5} rows")
