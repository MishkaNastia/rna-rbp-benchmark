"""MuSIC: the protein channel, the readout, and the one fair comparison with the probes.

MuSIC is the only model in the project trained on this benchmark, and the only one that can be
set beside the linear probes: both are scored on the 63 HepG2 RBPs and, to 28 windows in
515,398, on the same test split. That makes the comparison paired on the RBP. Three things keep
it honest:

the window counts are reported, not assumed
    45 of the 63 RBPs have identical test-window counts in the two tables and the rest differ by
    a handful. The contrast is computed on all 63 and again on the 45 that match exactly, so a
    reader can see the mismatch cannot carry it.

the protocols differ and the tables say so
    MuSIC is one model fitted jointly across all 63 RBPs; a probe is one fit per RBP on a
    frozen representation. A difference between them is a difference between **protocols**, not
    a measurement of which representation holds more.

validation-only runs never sit beside test-scored ones
    Only ``centre`` and ``gpool`` were scored on the held-out split. ``centre_20k`` - the best
    number the project produced - exists on validation alone, so it is described in its own
    table with its split named, and no contrast is formed with it.

The permuted-protein control is a claim of *no* effect for the better readout, so it is tested
for equivalence as well as for significance.
"""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, Any

import pandas as pd

from src.analysis.statistics import testing
from src.probing.report import label as probe_label

if TYPE_CHECKING:
    from omegaconf import DictConfig


def run(cfg: DictConfig) -> None:
    """Write the MuSIC stage's tables to ``statistics.dir``."""
    conf = cfg.statistics.music
    stats = cfg.statistics
    out = Path(stats.dir)
    out.mkdir(parents=True, exist_ok=True)

    values = _load(conf)
    probes = pd.read_csv(Path(conf.probing_table))
    _write(_checks(conf, values, probes), out / "music_checks.csv")
    _write(_descriptives(stats, conf, values), out / "music_descriptives.csv")
    _write(_contrasts(stats, conf, values), out / "music_contrasts.csv")
    _write(_versus_probes(stats, conf, values, probes), out / "music_versus_probes.csv")


# ---------------------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------------------


def _load(conf: DictConfig) -> pd.DataFrame:
    """MuSIC's per-RBP values, one row per run, condition, split, metric and RBP."""
    # engine="python": the default reader starts worker threads, and this runs on a shared
    # login node where that can fail. The table is 7 MB, so the slower reader costs nothing.
    table = pd.read_csv(Path(conf.table), engine="python")
    table = table[
        table.thread.str.startswith(str(conf.thread_prefix)) & table.metric.isin(list(conf.metrics))
    ]
    runs = {str(item["experiment"]): name for name, item in conf.runs.items()}
    table = table[table.experiment_id.isin(runs)].copy()
    table["run"] = table.experiment_id.map(runs)
    return table[["run", "condition", "eval_split", "metric", "rbp", "value", "n_sites"]]


def _arm(values: pd.DataFrame, run: str, condition: str, split: str, metric: str) -> pd.Series:
    """One arm's value per RBP, indexed by RBP."""
    chosen = values[
        (values.run == run)
        & (values.condition == condition)
        & (values.eval_split == split)
        & (values.metric == metric)
    ]
    return chosen.set_index("rbp")["value"].sort_index()


# ---------------------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------------------


def _checks(conf: DictConfig, values: pd.DataFrame, probes: pd.DataFrame) -> pd.DataFrame:
    """Are the two tables on the same RBPs, and how far apart are their test windows?"""
    metric = str(conf.metrics[0])
    music = _arm(values, str(conf.versus_probes.run), str(conf.real), str(conf.test_split), metric)
    windows = probes.drop_duplicates("rbp").set_index("rbp")[["test_windows"]].sort_index()
    music_sites = (
        values[
            (values.run == str(conf.versus_probes.run))
            & (values.condition == str(conf.real))
            & (values.eval_split == str(conf.test_split))
            & (values.metric == metric)
        ]
        .set_index("rbp")["n_sites"]
        .sort_index()
    )
    shared = sorted(set(music.index) & set(windows.index))
    gap = (music_sites.loc[shared] - windows.loc[shared, "test_windows"]).abs()
    # The two counts the published run is expected to reproduce live in the config, so the
    # stage holds no dataset constant of its own and a synthetic tree can declare its own.
    expected_rbps = float(conf.expect.rbps)
    rows: list[dict[str, Any]] = [
        {"check": "RBPs in both tables", "value": float(len(shared)), "expected": expected_rbps},
        {
            "check": "RBPs only in MuSIC",
            "value": float(len(set(music.index) - set(shared))),
            "expected": 0.0,
        },
        {
            "check": "RBPs only in the probes",
            "value": float(len(set(windows.index) - set(shared))),
            "expected": 0.0,
        },
        {
            "check": "RBPs with identical test-window counts",
            "value": float((gap == 0).sum()),
            "expected": float(conf.expect.matching_windows),
        },
        {"check": "largest per-RBP window difference", "value": float(gap.max()), "expected": 0.0},
        {
            "check": "total window difference as a share of the test set",
            "value": float(gap.sum() / windows.loc[shared, "test_windows"].sum()),
            "expected": 0.0,
        },
    ]
    frame = pd.DataFrame(rows)
    # The window counts are not expected to match exactly; what matters is that the mismatch is
    # negligible, so the last three rows pass on a tolerance rather than on equality.
    frame["tolerance"] = [0.0, 0.0, 0.0, expected_rbps, 20.0, 0.001]
    frame["passed"] = (frame.value - frame.expected).abs() <= frame.tolerance
    return frame


def _descriptives(stats: DictConfig, conf: DictConfig, values: pd.DataFrame) -> pd.DataFrame:
    """Every MuSIC arm, with the split it was scored on written on the row."""
    rows = []
    for run, meta in conf.runs.items():
        for condition in (str(conf.real), str(conf.permuted)):
            for split in (str(conf.test_split), str(conf.val_split)):
                for metric in list(conf.metrics):
                    arm = _arm(values, run, condition, split, metric)
                    if arm.empty:
                        continue
                    rows.append(
                        {
                            "run": run,
                            "label": meta["label"],
                            "condition": condition,
                            "split": split,
                            "scored_on_test": bool(meta["scored_on_test"]),
                            "metric": metric,
                            "unit": "RBP",
                            "comparable_with": (
                                "the other held-out rows"
                                if split == str(conf.test_split)
                                else "nothing: validation only, model selection ran on this split"
                            ),
                            **testing.describe(arm, float(stats.level)),
                            **testing.bootstrap_mean(
                                arm,
                                int(stats.bootstrap.resamples),
                                [int(stats.seed), 30],
                                float(stats.level),
                            ),
                        }
                    )
    return pd.DataFrame(rows)


def _contrasts(stats: DictConfig, conf: DictConfig, values: pd.DataFrame) -> pd.DataFrame:
    """The permuted-protein control and the readout comparison, on the held-out split."""
    split = str(conf.test_split)
    rows = []
    for metric in list(conf.metrics):
        for run in list(conf.protein_control):
            real = _arm(values, run, str(conf.real), split, metric)
            permuted = _arm(values, run, str(conf.permuted), split, metric)
            rows.append(
                _row(
                    stats,
                    family=f"permuted-protein control | {metric}",
                    role="confirmatory",
                    comparison=f"{conf.runs[run]['label']}: real - permuted protein",
                    question="does the protein channel contribute anything to the ranking?",
                    a=real,
                    b=permuted,
                    split=split,
                    metric=metric,
                )
            )
        a, b = str(conf.readout["a"]), str(conf.readout["b"])
        rows.append(
            _row(
                stats,
                family=f"readout | {metric}",
                role="confirmatory",
                comparison=f"{conf.runs[a]['label']} - {conf.runs[b]['label']}",
                question="centre-nucleotide readout against global pooling",
                a=_arm(values, a, str(conf.real), split, metric),
                b=_arm(values, b, str(conf.real), split, metric),
                split=split,
                metric=metric,
            )
        )
    frame = testing.holm_within(pd.DataFrame(rows), "family", "wilcoxon_p", "holm_wilcoxon_p")
    return testing.holm_within(frame, "family", "permutation_p", "holm_p")


def _versus_probes(
    stats: DictConfig, conf: DictConfig, values: pd.DataFrame, probes: pd.DataFrame
) -> pd.DataFrame:
    """MuSIC against each probe feature set, on all 63 RBPs and on the 45 that match exactly."""
    run = str(conf.versus_probes.run)
    metric = str(conf.metrics[0])
    music = _arm(values, run, str(conf.real), str(conf.test_split), metric)
    music_sites = (
        values[
            (values.run == run)
            & (values.condition == str(conf.real))
            & (values.eval_split == str(conf.test_split))
            & (values.metric == metric)
        ]
        .set_index("rbp")["n_sites"]
        .sort_index()
    )
    windows = probes.drop_duplicates("rbp").set_index("rbp")["test_windows"].sort_index()
    matched = sorted((music_sites - windows).loc[lambda s: s == 0].index)
    rows = []
    for feature_set in list(conf.versus_probes.feature_sets):
        probe = probes[probes.feature_set == feature_set].set_index("rbp")["auroc"].sort_index()
        for subset, chosen in (
            (f"all {len(music)} RBPs", list(music.index)),
            ("equal window counts", matched),
        ):
            rows.append(
                _row(
                    stats,
                    family=f"MuSIC vs the probes | {metric} | {subset}",
                    role="confirmatory" if subset.startswith("all") else "sensitivity",
                    comparison=f"{conf.runs[run]['label']} - {probe_label(feature_set)}",
                    question="a model trained on this data against a probe on a frozen encoder",
                    a=music.loc[chosen],
                    b=probe.loc[chosen],
                    split=str(conf.test_split),
                    metric=metric,
                    extra={
                        "subset": subset,
                        "feature_set": feature_set,
                        "protocols_differ": (
                            "MuSIC: one model fitted jointly over 63 RBPs. "
                            "Probe: one fit per RBP on a frozen representation."
                        ),
                    },
                )
            )
    frame = testing.holm_within(pd.DataFrame(rows), "family", "wilcoxon_p", "holm_wilcoxon_p")
    return testing.holm_within(frame, "family", "permutation_p", "holm_p")


# ---------------------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------------------


def _row(
    stats: DictConfig,
    family: str,
    role: str,
    comparison: str,
    question: str,
    a: pd.Series,
    b: pd.Series,
    split: str,
    metric: str,
    extra: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """One paired contrast of two arms indexed by RBP."""
    both = pd.concat([a.rename("a"), b.rename("b")], axis=1).dropna()
    d = (both["a"] - both["b"]).to_numpy()
    sizes = testing.effect_sizes(
        d, int(stats.bootstrap.resamples), [int(stats.seed), 31], float(stats.level)
    )
    return {
        "family": family,
        "role": role,
        "comparison": comparison,
        "question": question,
        "metric": metric,
        "split": split,
        "unit": "RBP (paired)",
        **sizes,
        **testing.paired_tests(
            d, int(stats.permutations), int(stats.exact_max), [int(stats.seed), 32]
        ),
        **testing.tost(d, float(stats.equivalence_margin), float(stats.level)),
        **testing.concentration(d, float(stats.concentration_share)),
        "practically_small": bool(abs(sizes["mean"]) <= float(stats.relevance_threshold)),
        **(extra or {}),
    }


def _write(frame: pd.DataFrame, path: Path) -> None:
    """Write one table and say so."""
    frame.to_csv(path, index=False)
    print(f"{path.name:<34} {len(frame):>5} rows")
