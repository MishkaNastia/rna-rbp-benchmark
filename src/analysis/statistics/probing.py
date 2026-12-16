"""Linear probing: are frozen pretrained representations better than positional one-hot?

The design decides the statistics. One L2 logistic probe per RBP and feature set, ``C`` chosen
on validation, the test split scored once (``docs/PROBING.md``). Every feature set therefore
sees **the same windows of the same RBP**, so the 63 RBPs are matched units and every
comparison here is paired on them. Two sources of uncertainty are reported apart:

between RBPs
    The 63 differences, their t- and bootstrap intervals, and the paired tests of
    :mod:`src.analysis.statistics.testing`. This is the uncertainty a reader of "+0.035 over
    one-hot" cares about: would another panel of RBPs give the same answer?
inside an RBP
    Whole test **genes** resampled with replacement, the same draws for every feature set of
    that RBP, so two windows of one gene are never counted as independent observations. The
    draws are the probes' own (``conf/probing/report.yaml``), so the per-RBP intervals here
    are identical to the published ones, which :func:`run` checks.

The two are combined in ``two_level_*``: RBPs drawn with replacement and, for each, one of its
gene draws. Nothing is averaged over epochs or repeated evaluations; there are none.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np
import pandas as pd

from src.analysis.statistics import testing
from src.probing.report import collect, label, rbp_bootstrap, rbp_seed

if TYPE_CHECKING:
    from omegaconf import DictConfig

#: Name of the published per-RBP table the stage reads its RBPs and its check values from.
PER_RBP_FILE = "auroc_per_rbp.csv"


def run(cfg: DictConfig) -> None:
    """Write the probing stage's tables to ``statistics.dir``."""
    conf = cfg.statistics.probing
    stats = cfg.statistics
    out = Path(stats.dir)
    out.mkdir(parents=True, exist_ok=True)
    feature_sets = list(conf.feature_sets)

    published = pd.read_csv(Path(conf.summary_dir) / PER_RBP_FILE)
    rbps = sorted(published.rbp.unique())
    subsets = published.drop_duplicates("rbp").set_index("rbp")["subset"].to_dict()

    point, draws = _resample(cfg, rbps, feature_sets)
    checks = _checks(point, published, feature_sets)
    _write(checks, out / "probing_checks.csv")

    _write(
        _descriptives(stats, point, draws, feature_sets, subsets), out / "probing_descriptives.csv"
    )
    contrasts, per_rbp, consistency = _contrasts(stats, conf, point, draws, subsets)
    _write(contrasts, out / "probing_contrasts.csv")
    _write(per_rbp, out / "probing_per_rbp.csv")
    _write(consistency, out / "probing_consistency.csv")
    _write(_sensitivity(stats, conf, point, subsets), out / "probing_sensitivity.csv")


# ---------------------------------------------------------------------------------------
# Resampling (cached: it reads 315 prediction files and is the only slow part of the stage)
# ---------------------------------------------------------------------------------------


def _resample(
    cfg: DictConfig, rbps: list[str], feature_sets: list[str]
) -> tuple[pd.DataFrame, dict[str, dict[str, np.ndarray]]]:
    """Per-RBP AUROCs and gene-bootstrap draws, from the cache when it matches."""
    stats = cfg.statistics
    settings = {
        "rbps": rbps,
        "feature_sets": feature_sets,
        "resamples": int(stats.bootstrap.gene_resamples),
        "seed": int(stats.bootstrap.gene_seed),
        "results_dirs": [str(d) for d in cfg.statistics.probing.results_dirs],
    }
    cache = Path(stats.cache_dir) / "probing_draws.npz"
    if stats.reuse_cache and cache.exists():
        loaded = np.load(cache, allow_pickle=False)
        if json.loads(str(loaded["settings"])) == settings:
            point = pd.read_csv(Path(stats.cache_dir) / "probing_points.csv")
            print(f"probing: reusing {cache}")
            return point, {
                rbp: {fs: loaded[f"{rbp}|{fs}|full"] for fs in feature_sets} for rbp in rbps
            }

    probes, predictions, missing = collect(
        [str(d) for d in cfg.statistics.probing.results_dirs], rbps, feature_sets
    )
    if missing:
        raise FileNotFoundError(f"probes without metrics.json: {missing}")
    rows: list[dict[str, Any]] = []
    arrays: dict[str, np.ndarray] = {}
    full: dict[str, dict[str, np.ndarray]] = {}
    for rbp in rbps:
        tables = {fs: predictions[(rbp, fs)] for fs in feature_sets}
        table, drawn = rbp_bootstrap(tables, settings["resamples"], rbp_seed(settings["seed"], rbp))
        table.insert(0, "rbp", rbp)
        rows.append(table)
        full[rbp] = {fs: drawn[fs]["full"] for fs in feature_sets}
        for fs in feature_sets:
            for kind in ("full", "clean"):
                arrays[f"{rbp}|{fs}|{kind}"] = drawn[fs][kind].astype(np.float32)
    point = pd.concat(rows, ignore_index=True).merge(
        probes[["rbp", "feature_set", "C", "val_auroc", "test_auroc", "n_test"]],
        on=["rbp", "feature_set"],
        how="left",
    )
    cache.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(cache, settings=json.dumps(settings), **arrays)
    point.to_csv(Path(stats.cache_dir) / "probing_points.csv", index=False)
    print(f"probing: {len(point)} probes resampled, draws cached in {cache}")
    return point, full


def _checks(point: pd.DataFrame, published: pd.DataFrame, feature_sets: list[str]) -> pd.DataFrame:
    """Does this stage reproduce the published per-RBP table it is built on?"""
    merged = point.merge(
        published[["rbp", "feature_set", "auroc", "auroc_clean", "test_windows", "test_genes"]],
        on=["rbp", "feature_set"],
        suffixes=("", "_published"),
    )
    rows = [
        {
            "check": "probes read",
            "value": float(len(point)),
            "expected": float(len(published.rbp.unique()) * len(feature_sets)),
        },
        {
            "check": "rows matched to the published table",
            "value": float(len(merged)),
            "expected": float(len(point)),
        },
    ]
    for column in ("auroc", "auroc_clean", "test_windows", "test_genes"):
        difference = (merged[column] - merged[f"{column}_published"]).abs().max()
        rows.append(
            {"check": f"max |{column} - published|", "value": float(difference), "expected": 0.0}
        )
    # The probe step's own guarantee: the same test rows for every feature set of an RBP.
    windows = point.pivot(index="rbp", columns="feature_set", values="test_windows")
    rows.append(
        {
            "check": "RBPs whose feature sets share one test set",
            "value": float((windows.nunique(axis=1) == 1).sum()),
            "expected": float(len(windows)),
        }
    )
    frame = pd.DataFrame(rows)
    frame["passed"] = np.isclose(frame.value, frame.expected)
    return frame


# ---------------------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------------------


def _descriptives(
    stats: DictConfig,
    point: pd.DataFrame,
    draws: dict[str, dict[str, np.ndarray]],
    feature_sets: list[str],
    subsets: dict[str, str],
) -> pd.DataFrame:
    """Test AUROC of each feature set over the RBPs, with both levels of uncertainty."""
    rows = []
    for fs in feature_sets:
        frame = point[point.feature_set == fs].set_index("rbp")
        values = frame["auroc"]
        row: dict[str, Any] = {
            "feature_set": fs,
            "label": label(fs),
            "unit": "RBP",
            **testing.describe(values, float(stats.level)),
            **testing.bootstrap_mean(
                values, int(stats.bootstrap.resamples), [int(stats.seed), 1], float(stats.level)
            ),
            **testing.two_level_bootstrap(
                [draws[rbp][fs] for rbp in frame.index],
                int(stats.bootstrap.resamples),
                [int(stats.seed), 2],
                float(stats.level),
            ),
            "mean_clean": float(frame["auroc_clean"].mean()),
            "test_windows": int(frame["test_windows"].sum()),
            "test_genes_median": float(frame["test_genes"].median()),
        }
        for name in sorted(set(subsets.values())):
            chosen = [r for r in frame.index if subsets[r] == name]
            row[f"mean_{name.replace(' ', '_')}"] = float(frame.loc[chosen, "auroc"].mean())
        rows.append(row)
    return pd.DataFrame(rows)


def _contrasts(
    stats: DictConfig,
    conf: DictConfig,
    point: pd.DataFrame,
    draws: dict[str, dict[str, np.ndarray]],
    subsets: dict[str, str],
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """The declared paired contrasts, their per-RBP differences and their concentration."""
    wide = point.pivot(index="rbp", columns="feature_set", values="auroc")
    clean = point.pivot(index="rbp", columns="feature_set", values="auroc_clean")
    summary, by_rbp, spread = [], [], []
    for item in conf.contrasts:
        a, b = item["a"], item["b"]
        both = wide[[a, b]].dropna()
        d = (both[a] - both[b]).to_numpy()
        gene = {rbp: draws[rbp][a] - draws[rbp][b] for rbp in both.index}
        favours = pd.Series(
            {rbp: _favours(values, float(stats.level)) for rbp, values in gene.items()}
        )
        tests = testing.paired_tests(
            d, int(stats.permutations), int(stats.exact_max), [int(stats.seed), 3]
        )
        sizes = testing.effect_sizes(
            d, int(stats.bootstrap.resamples), [int(stats.seed), 4], float(stats.level)
        )
        two_level = testing.two_level_bootstrap(
            list(gene.values()),
            int(stats.bootstrap.resamples),
            [int(stats.seed), 5],
            float(stats.level),
        )
        equivalence = testing.tost(d, float(stats.equivalence_margin), float(stats.level))
        summary.append(
            {
                "family": item["family"],
                "role": item["role"],
                "a": a,
                "b": b,
                "comparison": f"{label(a)} - {label(b)}",
                "metric": "auroc",
                "unit": "RBP (paired, same test windows)",
                **sizes,
                **two_level,
                **tests,
                **equivalence,
                "rbps_ci_favours_a": int((favours == "a").sum()),
                "rbps_ci_favours_b": int((favours == "b").sum()),
                "mean_clean": float((clean.loc[both.index, a] - clean.loc[both.index, b]).mean()),
                "practically_small": bool(abs(sizes["mean"]) <= float(stats.relevance_threshold)),
            }
        )
        for rbp in both.index:
            by_rbp.append(
                {
                    "family": item["family"],
                    "a": a,
                    "b": b,
                    "rbp": rbp,
                    "subset": subsets[rbp],
                    "auroc_a": float(both.loc[rbp, a]),
                    "auroc_b": float(both.loc[rbp, b]),
                    "difference": float(both.loc[rbp, a] - both.loc[rbp, b]),
                    **_gene_interval(gene[rbp], float(stats.level)),
                    "gene_ci_favours": favours[rbp],
                }
            )
        spread.append(
            {
                "family": item["family"],
                "a": a,
                "b": b,
                "comparison": f"{label(a)} - {label(b)}",
                "mean": sizes["mean"],
                **testing.concentration(d, float(stats.concentration_share)),
            }
        )
    frame = testing.holm_within(pd.DataFrame(summary), "family", "permutation_p", "holm_p")
    frame = testing.holm_within(frame, "family", "wilcoxon_p", "holm_wilcoxon_p")
    return frame, pd.DataFrame(by_rbp), pd.DataFrame(spread)


def _sensitivity(
    stats: DictConfig, conf: DictConfig, point: pd.DataFrame, subsets: dict[str, str]
) -> pd.DataFrame:
    """The headline contrasts under the checks that could overturn them.

    ``leakage-controlled`` drops the test windows that overlap a train window of the same RBP;
    the two subset rows are the honest replication (the first 15 RBPs were reported before the
    other 48 were run), so they show whether the effect was found or confirmed.
    """
    wide = point.pivot(index="rbp", columns="feature_set", values="auroc")
    clean = point.pivot(index="rbp", columns="feature_set", values="auroc_clean")
    baseline = conf.contrasts[0]["b"]
    rows = []
    for a in conf.sensitivity:
        variants = {
            "all 63 RBPs": (wide, list(wide.index)),
            "leakage-controlled": (clean, list(clean.index)),
            **{
                name: (wide, sorted(r for r in wide.index if subsets[r] == name))
                for name in sorted(set(subsets.values()))
            },
        }
        for name, (table, chosen) in variants.items():
            d = (table.loc[chosen, a] - table.loc[chosen, baseline]).dropna().to_numpy()
            rows.append(
                {
                    "variant": name,
                    "a": a,
                    "b": baseline,
                    "comparison": f"{label(a)} - {label(baseline)}",
                    **testing.effect_sizes(
                        d, int(stats.bootstrap.resamples), [int(stats.seed), 6], float(stats.level)
                    ),
                    **testing.paired_tests(
                        d, int(stats.permutations), int(stats.exact_max), [int(stats.seed), 7]
                    ),
                }
            )
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------------------


def _gene_interval(values: np.ndarray, level: float) -> dict[str, float]:
    """Percentile interval of one RBP's gene-bootstrap difference."""
    tail = (1 - level) / 2 * 100
    low, high = np.nanpercentile(values, [tail, 100 - tail])
    return {"gene_ci_low": float(low), "gene_ci_high": float(high)}


def _favours(values: np.ndarray, level: float) -> str:
    """Which side one RBP's gene-bootstrap interval excludes zero on: ``a``, ``b`` or ``""``."""
    bounds = _gene_interval(values, level)
    if bounds["gene_ci_low"] > 0:
        return "a"
    if bounds["gene_ci_high"] < 0:
        return "b"
    return ""


def _write(frame: pd.DataFrame, path: Path) -> None:
    """Write one table and say so."""
    frame.to_csv(path, index=False)
    print(f"{path.name:<34} {len(frame):>5} rows")
