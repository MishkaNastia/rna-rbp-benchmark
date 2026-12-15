"""Combine step of the feature analysis (:mod:`src.failure_analysis.features`).

Writes, under ``<paths.failure_analysis_dir>/features/``:

- ``strata.csv`` (every experiment, run, feature and stratum) and ``strata_summary.csv``
  (P2's summary over RBPs: each RBP once, t interval over RBPs, contrast with the reference
  stratum within experiments, Wilcoxon over RBPs, BH within the metric);
- ``pooled_strata.csv``: for strata too sparse for per-experiment metrics, metrics pooled over
  experiments without minimum: the experiment-stratified AUROC (positive-negative pairs within
  one experiment and stratum only, so per-experiment score offsets cancel), the site-weighted
  within-experiment differences of TPR, TNR and the fraction predicted positive from the
  reference stratum, and the pair-weighted within-experiment difference of AUROC from it
  (experiments where both are defined); 95 % intervals and two-sided p values from a bootstrap
  over RBPs (an RBP's cell lines together; p is never below 2 / (replicates + 1)), BH within
  the metric. A pooled metric needs ``features.pooled_min_sites`` sites of each class it uses
  where it is defined (the AUROC: experiments holding both classes; a contrast: experiments
  where the reference is defined too), from at least ``features.pooled_min_rbps`` RBPs (with
  fewer, the RBP bootstrap is degenerate);

The reference stratum is the run's largest stratum of the feature (label-free; per run, since
a window-level feature is binned at each run's own window length).
- ``feature_outcomes.csv`` (P2's composition of TP, FN, TN, FP by stratum);
- ``continuous.csv`` (every experiment) and ``continuous_summary.csv`` (mean over RBPs);
- ``subsets.csv`` (every experiment) and ``subsets_summary.csv``: the AUROC of all sites and
  of the sites kept by each exclusion subset (``features.subsets``: negatives dropped by a
  rule), the removed negatives, the experiment-stratified pooled AUROC of both with an RBP
  bootstrap of the difference, and the mean over RBPs of the per-RBP difference (t interval);
- ``figures/`` and ``report.md``.
"""

from __future__ import annotations

import logging
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from omegaconf import DictConfig
from scipy import stats

from src.failure_analysis import figures as fig
from src.failure_analysis import metrics as m
from src.failure_analysis.baseline_combine import (
    feature_outcomes,
    reference_strata,
    strata_summary,
)
from src.failure_analysis.features import continuous_summary, features_dir, load_rbp_results

log = logging.getLogger(__name__)

POOLED_METRICS = ("auroc", "delta_auroc", "delta_tpr", "delta_tnr", "delta_predicted_positive")


def _pooled_parts(sub: pd.DataFrame, reference: pd.DataFrame | None) -> pd.DataFrame:
    """Per-RBP sums of one stratum (and its contrast terms with the reference stratum)."""
    s = sub.copy()
    pairs = s["n_pos"] * s["n_neg"]
    s["u"] = np.where(pairs > 0, s["auroc_raw"].fillna(0.0) * pairs, 0.0)
    s["pairs"] = pairs.astype(float)
    s["n_pos_paired"] = np.where(pairs > 0, s["n_pos"], 0.0)
    s["n_neg_paired"] = np.where(pairs > 0, s["n_neg"], 0.0)
    if reference is not None:
        ref = reference.set_index(["rbp", "cell_line"]).reindex(
            s.set_index(["rbp", "cell_line"]).index
        )
        ref = ref.reset_index(drop=True)
        s = s.reset_index(drop=True)
        tpr = s["tp"] / s["n_pos"].where(s["n_pos"] > 0)
        tpr_ref = ref["tp"] / ref["n_pos"].where(ref["n_pos"] > 0)
        tnr = s["tn"] / s["n_neg"].where(s["n_neg"] > 0)
        tnr_ref = ref["tn"] / ref["n_neg"].where(ref["n_neg"] > 0)
        n_all, n_ref = s["n_pos"] + s["n_neg"], ref["n_pos"] + ref["n_neg"]
        pp = (s["tp"] + s["fp"]) / n_all.where(n_all > 0)
        pp_ref = (ref["tp"] + ref["fp"]) / n_ref.where(n_ref > 0)
        ref_pairs = (ref["n_pos"] * ref["n_neg"]).astype(float)
        auc = s["auroc_raw"].where(s["pairs"] > 0)
        auc_ref = ref["auroc_raw"].where(ref_pairs > 0)
        for name, diff, weight in (
            ("tpr", tpr - tpr_ref, s["n_pos"]),
            ("tnr", tnr - tnr_ref, s["n_neg"]),
            ("predicted_positive", pp - pp_ref, n_all),
            ("auroc", auc - auc_ref, s["pairs"]),
        ):
            ok = diff.notna()
            s[f"w_{name}"] = np.where(ok, weight, 0.0)
            s[f"wd_{name}"] = np.where(ok, diff.fillna(0.0) * weight, 0.0)
        # sites of each class where the AUROC contrast is defined (its minimum)
        both = (auc - auc_ref).notna()
        s["c_pos_auroc"] = np.where(both, s["n_pos"], 0.0)
        s["c_neg_auroc"] = np.where(both, s["n_neg"], 0.0)
    columns = [
        c
        for c in s.columns
        if c in ("u", "pairs", "n_pos", "n_neg", "n_pos_paired", "n_neg_paired")
        or c.startswith(("w_", "wd_", "c_"))
    ]
    return s.groupby("rbp")[columns].sum()


def _rbp_draws(rbps: np.ndarray, resamples: int, seed: int) -> np.ndarray:
    """``[resamples, RBPs]`` multinomial counts of a bootstrap over RBPs (an RBP's cell lines
    are resampled together, so the draw is at the protein level)."""
    rng = np.random.default_rng(seed)
    return rng.multinomial(len(rbps), np.full(len(rbps), 1.0 / len(rbps)), size=resamples)


def bootstrap_p(replicates: np.ndarray) -> float:
    """Two-sided bootstrap p value of a difference: ``2 min(P(d <= 0), P(d >= 0))`` with the
    add-one rule ``(1 + count) / (1 + replicates)`` (never 0; NaN replicates ignored)."""
    finite = replicates[np.isfinite(replicates)]
    if not len(finite):
        return np.nan
    low = (1 + (finite <= 0).sum()) / (1 + len(finite))
    high = (1 + (finite >= 0).sum()) / (1 + len(finite))
    return float(min(1.0, 2 * min(low, high)))


def pooled_strata(strata: pd.DataFrame, cfg: DictConfig) -> pd.DataFrame:
    """Pooled stratum metrics with RBP-bootstrap intervals (module docstring)."""
    f = cfg.features
    confidence = float(cfg.baseline.confidence)
    min_rbps = int(f.get("pooled_min_rbps", 5))
    min_sites = int(f.get("pooled_min_sites", 20))
    references = reference_strata(strata, by_run=True)
    rbps = np.sort(strata["rbp"].unique())
    draws = _rbp_draws(rbps, int(f.pooled_resamples), int(f.seed))
    rows = []
    for (run, feature), part in strata.groupby(["run", "feature"], sort=False):
        ref_name = references[(str(run), str(feature))]
        reference = part[part["stratum"] == ref_name]
        for stratum, sub in part.groupby("stratum", sort=False):
            is_ref = stratum == ref_name
            sums = _pooled_parts(sub, None if is_ref else reference).reindex(rbps).fillna(0.0)
            point = sums.sum()
            boot = draws @ sums.to_numpy()
            b = pd.DataFrame(boot, columns=sums.columns)
            rbps_pos = int(sub.loc[sub["n_pos"] > 0, "rbp"].nunique())
            rbps_neg = int(sub.loc[sub["n_neg"] > 0, "rbp"].nunique())
            rbps_both = int(sub.loc[(sub["n_pos"] > 0) & (sub["n_neg"] > 0), "rbp"].nunique())
            row: dict[str, Any] = {
                "run": run,
                "feature": feature,
                "stratum": stratum,
                "order": int(sub["order"].iloc[0]),
                "reference": ref_name,
                "experiments": int(((sub["n_pos"] + sub["n_neg"]) > 0).sum()),
                "rbps": int(sub.loc[(sub["n_pos"] + sub["n_neg"]) > 0, "rbp"].nunique()),
                "rbps_both": rbps_both,
                "n_pos": int(point["n_pos"]),
                "n_neg": int(point["n_neg"]),
            }
            n_pos, n_neg = row["n_pos"], row["n_neg"]
            paired = min(point["n_pos_paired"], point["n_neg_paired"])
            enough = {
                "auroc": rbps_both >= min_rbps and paired >= min_sites,
                "tpr": rbps_pos >= min_rbps and n_pos >= min_sites,
                "tnr": rbps_neg >= min_rbps and n_neg >= min_sites,
                "predicted_positive": row["rbps"] >= min_rbps and n_pos + n_neg >= min_sites,
            }
            values = {
                "auroc": (
                    point["u"] / point["pairs"] if point["pairs"] else np.nan,
                    b["u"] / b["pairs"].where(b["pairs"] > 0),
                )
            }
            if not is_ref:
                for name in ("auroc", "tpr", "tnr", "predicted_positive"):
                    w = point[f"w_{name}"]
                    values[f"delta_{name}"] = (
                        point[f"wd_{name}"] / w if w else np.nan,
                        b[f"wd_{name}"] / b[f"w_{name}"].where(b[f"w_{name}"] > 0),
                    )
                    # sites of each class and RBPs within the experiments where the contrast is
                    # defined; the AUROC contrast needs both classes, the others their own class
                    sites = (
                        min(point["c_pos_auroc"], point["c_neg_auroc"]) if name == "auroc" else w
                    )
                    defined_rbps = int((sums[f"w_{name}"] > 0).sum())
                    enough[f"delta_{name}"] = defined_rbps >= min_rbps and sites >= min_sites
            for name, (estimate, replicates) in values.items():
                if not enough[name]:
                    continue  # too few sites or RBPs: left empty
                reps = replicates.to_numpy(float)
                low, high = m.percentile_interval(reps, confidence)
                row |= {name: estimate, f"{name}_low": low, f"{name}_high": high}
                if name.startswith("delta"):
                    row[f"{name}_p"] = bootstrap_p(reps)
            rows.append(row)
    out = pd.DataFrame(rows)
    for name in POOLED_METRICS:  # every column, NaN where no stratum has the metric
        suffixes = (
            ("", "_low", "_high", "_p") if name.startswith("delta") else ("", "_low", "_high")
        )
        for suffix in suffixes:
            if f"{name}{suffix}" not in out:
                out[f"{name}{suffix}"] = np.nan
        if name.startswith("delta"):
            out[f"{name}_q"] = m.bh_qvalues(out[f"{name}_p"].to_numpy(float))
    return out.sort_values(["run", "feature", "order"]).reset_index(drop=True)


def subsets_summary(table: pd.DataFrame, cfg: DictConfig) -> pd.DataFrame:
    """Per run and exclusion subset: removed negatives, pooled AUROC of all and kept sites (RBP
    bootstrap of the difference) and the mean over RBPs of the per-RBP difference."""
    if table.empty:
        return pd.DataFrame()
    f = cfg.features
    confidence, min_rbps = float(cfg.baseline.confidence), int(cfg.baseline.min_rbps)
    rbps = np.sort(table["rbp"].unique())
    draws = _rbp_draws(rbps, int(f.pooled_resamples), int(f.seed) + 1)
    rows = []
    for (run, subset), part in table.groupby(["run", "subset"], sort=False):
        sums = (
            part.groupby("rbp")[["u_all", "pairs_all", "u_kept", "pairs_kept", "n_neg", "kept_neg"]]
            .sum()
            .reindex(rbps)
            .fillna(0.0)
        )
        point, boot = sums.sum(), pd.DataFrame(draws @ sums.to_numpy(), columns=sums.columns)
        auc_all = point["u_all"] / point["pairs_all"] if point["pairs_all"] else np.nan
        auc_kept = point["u_kept"] / point["pairs_kept"] if point["pairs_kept"] else np.nan
        reps = (
            boot["u_kept"] / boot["pairs_kept"].where(boot["pairs_kept"] > 0)
            - boot["u_all"] / boot["pairs_all"].where(boot["pairs_all"] > 0)
        ).to_numpy(float)
        low, high = m.percentile_interval(reps, confidence)
        removed = part["n_neg"] - part["kept_neg"]
        row: dict[str, Any] = {
            "run": run,
            "subset": subset,
            "experiments": int(part[["rbp", "cell_line"]].drop_duplicates().shape[0]),
            "experiments_with_removal": int((removed > 0).sum()),
            "n_neg": int(part["n_neg"].sum()),
            "removed_neg": int(removed.sum()),
            "removed_fraction": float(removed.sum() / max(part["n_neg"].sum(), 1)),
            "removed_pos": int((part["n_pos"] - part["kept_pos"]).sum()),
            "pooled_auroc_all": auc_all,
            "pooled_auroc_kept": auc_kept,
            "pooled_delta": auc_kept - auc_all,
            "pooled_delta_low": low,
            "pooled_delta_high": high,
            "pooled_delta_p": bootstrap_p(reps),
        }
        per_rbp = part.groupby("rbp")["delta_auroc"].mean().dropna()
        row["rbps"] = len(per_rbp)
        if len(per_rbp):
            row["mean_delta"] = float(per_rbp.mean())
            if len(per_rbp) >= max(min_rbps, 2):
                half = (
                    stats.t.ppf(0.5 + confidence / 2, len(per_rbp) - 1)
                    * per_rbp.std(ddof=1)
                    / np.sqrt(len(per_rbp))
                )
                row |= {
                    "mean_delta_low": row["mean_delta"] - half,
                    "mean_delta_high": row["mean_delta"] + half,
                }
        rows.append(row)
    out = pd.DataFrame(rows)
    out["pooled_delta_q"] = m.bh_qvalues(out["pooled_delta_p"].to_numpy(float))
    return out


def label_auc_correlations(continuous: pd.DataFrame, cfg: DictConfig) -> pd.DataFrame:
    """Spearman correlation over RBPs between how well a feature alone separates the annotated
    positives from the negatives (``label_auc``, mean over the RBP's cell lines) and the run's
    AUROC (P2): do RBPs with a strong sequence signal (e.g. their known motif) get better
    rankings? ``signed``: the label AUROC itself; ``strength``: its distance from 0.5. Interval:
    bootstrap over RBPs; BH over every run, feature and kind."""
    from src.failure_analysis.similarity_combine import bootstrap_spearman, rbp_metrics

    wanted = [str(v) for v in (cfg.features.get("label_auc_features") or [])]
    part = continuous[continuous["feature"].isin(wanted)]
    if part.empty:
        return pd.DataFrame()
    per_rbp = part.groupby(["run", "feature", "rbp"], as_index=False)["label_auc"].mean()
    metrics = rbp_metrics(cfg)[["run", "rbp", "auroc"]]
    rng = np.random.default_rng(int(cfg.features.seed) + 2)
    rows = []
    for (run, feature), sub in per_rbp.groupby(["run", "feature"], sort=False):
        joined = sub.merge(metrics[metrics["run"] == run], on=["run", "rbp"], how="inner")
        joined = joined[np.isfinite(joined["label_auc"])]
        if len(joined) < 5:
            continue
        draws = rng.integers(0, len(joined), size=(int(cfg.features.pooled_resamples), len(joined)))
        y = joined["auroc"].to_numpy(float)
        for kind, x in (
            ("signed", joined["label_auc"].to_numpy(float)),
            ("strength", np.abs(joined["label_auc"].to_numpy(float) - 0.5)),
        ):
            rho, p, low, high = bootstrap_spearman(x, y, draws)
            rows.append(
                {
                    "run": run,
                    "feature": feature,
                    "kind": kind,
                    "rbps": len(joined),
                    "median_label_auc": float(np.median(joined["label_auc"])),
                    "rho": rho,
                    "low": low,
                    "high": high,
                    "p": p,
                }
            )
    out = pd.DataFrame(rows)
    if not out.empty:
        out["q"] = m.bh_qvalues(out["p"].to_numpy(float))
    return out


def feature_groups(cfg: DictConfig, names: list[str]) -> dict[str, list[str]]:
    """``features.groups`` (group to feature names), the others in ``other``; figures per group."""
    groups = {str(k): [str(v) for v in vs] for k, vs in (cfg.features.get("groups") or {}).items()}
    placed = {n for vs in groups.values() for n in vs}
    rest = [n for n in names if n not in placed]
    if rest:
        groups["other"] = rest
    return {
        g: [n for n in vs if n in names] for g, vs in groups.items() if any(n in names for n in vs)
    }


def _markdown(table: pd.DataFrame, digits: int = 3) -> str:
    if table.empty:
        return "(none)\n"
    shown = table.copy()
    for column in shown.columns:
        if pd.api.types.is_float_dtype(shown[column]):
            shown[column] = shown[column].map(lambda v: "" if pd.isna(v) else f"{v:.{digits}g}")

    def cell(value: Any) -> str:
        return str(value).replace("|", "\\|")  # a crossed feature's stratum holds ' | '

    header = "| " + " | ".join(map(cell, shown.columns)) + " |"
    rule = "|" + "|".join(["---"] * len(shown.columns)) + "|"
    body = ["| " + " | ".join(map(cell, row)) + " |" for row in shown.itertuples(index=False)]
    return "\n".join([header, rule, *body]) + "\n"


def _ci(mean: float, low: float, high: float, digits: int = 3) -> str:
    """``mean [low, high]`` (empty if the mean is missing; no interval if one is missing)."""
    if pd.isna(mean):
        return ""
    if pd.isna(low) or pd.isna(high):
        return f"{mean:.{digits}f}"
    return f"{mean:.{digits}f} [{low:.{digits}f}, {high:.{digits}f}]"


def _ci_column(table: pd.DataFrame, value: str, low: str, high: str, digits: int = 3) -> list[str]:
    """:func:`_ci` of every row of ``table``, from its ``value``, ``low`` and ``high`` columns."""
    return [
        _ci(v, lo, hi, digits)
        for v, lo, hi in zip(table[value], table[low], table[high], strict=True)
    ]


def _signed(value: float, q: float, fdr: float, digits: int = 3) -> str:
    """Signed value with ``*`` when its q value is below ``fdr``."""
    if pd.isna(value):
        return ""
    return f"{value:+.{digits}f}" + ("*" if pd.notna(q) and q < fdr else "")


def _by_run(
    table: pd.DataFrame,
    keys: list[str],
    cell: Any,
    runs: list[str],
    labels: dict[str, str],
    merge_equal: bool = False,
) -> pd.DataFrame:
    """One row per ``keys``, one column per run holding ``cell(row)``.

    With ``merge_equal``, runs whose columns are identical (features that depend only on the
    training set and window length) share one column, headed by their joined labels.
    """
    columns: dict[str, pd.Series] = {}
    for run in runs:
        sub = table[table["run"] == run]
        if sub.empty:
            continue
        columns[run] = pd.Series(
            [cell(row) for row in sub.itertuples(index=False)],
            index=pd.MultiIndex.from_frame(sub[keys]),
        )
    if not columns:
        return pd.DataFrame(columns=keys)
    wide = pd.DataFrame(columns).fillna("")
    if merge_equal:
        groups: dict[tuple[str, ...], list[str]] = {}
        for run in wide.columns:
            groups.setdefault(tuple(wide[run]), []).append(run)
        wide = pd.DataFrame(
            {
                " = ".join(labels.get(r, r) for r in members): wide[members[0]]
                for members in groups.values()
            }
        )
    else:
        wide.columns = [labels.get(r, r) for r in wide.columns]
    return wide.reset_index()


def _feature_order(table: pd.DataFrame, names: list[str]) -> pd.DataFrame:
    """Rows in the configured feature order, strata in their own order."""
    rank = {name: i for i, name in enumerate(names)}
    sort = table.assign(_f=table["feature"].map(lambda f: rank.get(f, len(rank))))
    keys = ["_f", "order"] if "order" in sort else ["_f"]
    return sort.sort_values(keys, kind="stable").drop(columns=["_f"])


def write_report(out: Path, results: dict[str, pd.DataFrame], cfg: DictConfig) -> Path:
    """``report.md`` of the feature analysis: a readable summary; every row is in the CSVs.

    The tables show the runs of ``baseline.figures`` (encoders and reference, side by side) and,
    for ``features.report.length_features``, the window lengths of the released model; the
    CSVs hold every run, stratum and statistic.
    """
    strata, summary = results["strata"], results["summary"]
    pooled, cont = results["pooled"], results["continuous_summary"]
    b, rep = cfg.baseline.figures, cfg.features.report
    labels = {str(k): str(v) for k, v in b.labels.items()}
    present = set(strata["run"])
    runs = [r for r in [*b.encoders, *b.reference] if r in present]
    lengths = [r for r in b.lengths if r in present]
    fdr, confidence = float(cfg.baseline.fdr), float(cfg.baseline.confidence)
    categorical, continuous = list(cfg.features.categorical), list(cfg.features.continuous)
    min_sites, min_rbps = int(cfg.features.pooled_min_sites), int(cfg.features.pooled_min_rbps)
    lines = [
        "# Failure analysis: errors by later-stage site features",
        "",
        (
            "Population, gene weights and strata statistics as in P2 (`baseline/report.md`). Each run "
            "is compared with the features of its own training set and window length. Associations "
            "are observational: a stratum differs from another in many ways at once (gene, region, "
            "RBP mix); none of these contrasts is a causal effect of the feature."
        ),
        "",
        (
            f"Experiments: {strata[['rbp', 'cell_line']].drop_duplicates().shape[0]}; runs: "
            f"{strata['run'].nunique()}; categorical features: {strata['feature'].nunique()}; "
            f"continuous features: {cont['feature'].nunique() if not cont.empty else 0}. Tables show "
            f"{', '.join(labels.get(r, r) for r in runs)}; every run, stratum and statistic is in "
            "the CSVs listed at the end."
        ),
        "",
        "## How to read this report",
        "",
        (
            "- **Pooled AUROC** (experiment-stratified: positive-negative pairs within one experiment "
            "and stratum, so score offsets between RBPs cancel) is the main stratum measure. "
            f"Interval: {confidence:.0%} bootstrap over RBPs. It needs {min_sites} sites of each class "
            f"in experiments holding both, from at least {min_rbps} RBPs; sparser strata are left "
            "empty."
        ),
        (
            "- **dTPR / dTNR**: the site-weighted within-experiment difference of the stratum's "
            "sensitivity (true positives against false negatives) or specificity (true negatives "
            "against false positives) from the feature's reference stratum (its largest stratum "
            "in that run, label-free), at the original rule; "
            f"`*`: BH q < {fdr:g} (bootstrap over RBPs). These are the class-specific comparisons. "
            "Which class errs overall is set by where the rule cuts the scores (P2), so read them "
            "as shifts within a class, not as which class fails."
        ),
        (
            "- With over a million sites nearly every contrast passes a test: read the size of a "
            "difference and its RBP interval, not the q value alone."
        ),
        (
            "- Features built from the annotation itself (`xl_in_window`, the crosslink distances) "
            "differ between positives and negatives by construction (no negative lies within 512 nt "
            "of an annotated crosslink): compare within a class (dTPR, dTNR), not AUROC across their "
            "strata."
        ),
        (
            "- A negative is an annotated negative, not a confirmed non-binding site, and a false "
            "positive is a disagreement with the eCLIP annotation."
        ),
        "",
        "## Strata sizes (positives / negatives, summed over experiments)",
        "",
        "Runs with identical counts (same training set and window length) share a column.",
        "",
    ]
    sizes = (
        strata[strata["run"].isin(runs)]
        .groupby(["run", "feature", "stratum", "order"], as_index=False)[["n_pos", "n_neg"]]
        .sum()
    )
    wide = _by_run(
        _feature_order(sizes, categorical),
        ["feature", "stratum"],
        lambda r: f"{int(r.n_pos):,} / {int(r.n_neg):,}",
        runs,
        labels,
        merge_equal=True,
    )
    lines += [_markdown(wide), ""]
    lines += [
        "## Pooled AUROC by stratum",
        "",
        "`RBPs`: RBPs with both classes in the stratum (first run shown).",
        "",
    ]
    show = _feature_order(pooled[pooled["run"].isin(runs)], categorical)
    wide = _by_run(
        show,
        ["feature", "stratum"],
        lambda r: _ci(r.auroc, r.auroc_low, r.auroc_high),
        runs,
        labels,
    )
    first = show[show["run"] == runs[0]].set_index(["feature", "stratum"])["rbps_both"]
    wide.insert(
        2,
        "RBPs",
        [first.get((f, s), np.nan) for f, s in zip(wide["feature"], wide["stratum"], strict=True)],
    )
    lines += [_markdown(wide), ""]
    lines += [
        "## Sensitivity and specificity shifts from the reference stratum (dTPR / dTNR)",
        "",
    ]

    def shift(row: Any) -> str:
        if row.stratum == row.reference:
            return "reference"
        if pd.isna(row.delta_tpr) and pd.isna(row.delta_tnr):
            return ""
        return f"{_signed(row.delta_tpr, row.delta_tpr_q, fdr)} / {_signed(row.delta_tnr, row.delta_tnr_q, fdr)}"

    wide = _by_run(show, ["feature", "stratum"], shift, runs, labels)
    lines += [_markdown(wide), ""]
    length_features = [f for f in rep.length_features if f in set(pooled["feature"])]
    if lengths and length_features:
        lines += [
            "## Pooled AUROC by stratum and window length (released model)",
            "",
            (
                "Site-level strata only (`features.report.length_features`): each row holds the "
                "same sites at every window length. A window-level feature (retained fraction, "
                "repeat share, GC) is binned at each run's own length, so its strata hold "
                "different sites at each length; those are in the per-run tables. A stratum's "
                "AUROC moving with the length is an association with the window, not evidence "
                "about which part of the window the model uses."
            ),
            "",
        ]
        sub = _feature_order(pooled[pooled["feature"].isin(length_features)], length_features)
        wide = _by_run(
            sub,
            ["feature", "stratum"],
            lambda r: _ci(r.auroc, r.auroc_low, r.auroc_high),
            lengths,
            labels,
        )
        lines += [_markdown(wide), ""]
    main = summary[
        summary["run"].isin(runs)
        & summary["metric"].isin(["auroc", "tpr", "tnr", "concordance_cell"])
        & (summary["rbps"] >= int(cfg.baseline.min_rbps))
    ]
    hits = main[main["delta_q"] < fdr] if "delta_q" in main else main.iloc[:0]
    top = int(rep.top)
    lines += [
        "## Per-experiment contrasts summarised over RBPs (P2 method)",
        "",
        (
            f"Each RBP counted once; t interval over RBPs (strata with the metric in at least "
            f"{int(cfg.baseline.min_rbps)} RBPs). {len(hits)} contrasts with the reference stratum "
            f"have BH q < {fdr:g} for the runs shown; the {min(top, len(hits))} largest in absolute "
            "size are listed (all: `strata_summary.csv`)."
        ),
        "",
    ]
    if not hits.empty:
        h = hits.reindex(hits["delta_mean"].abs().sort_values(ascending=False).index).head(top)
        h = h.assign(
            run=h["run"].map(lambda r: labels.get(r, r)),
            stratum_mean=_ci_column(h, "mean", "rbps_low", "rbps_high"),
            difference=_ci_column(h, "delta_mean", "delta_rbps_low", "delta_rbps_high"),
        )
        lines += [
            _markdown(
                h[
                    [
                        "run",
                        "feature",
                        "stratum",
                        "metric",
                        "rbps",
                        "stratum_mean",
                        "difference",
                        "delta_q",
                    ]
                ]
            ),
            "",
        ]
    label_table = results.get("label_auc", pd.DataFrame())
    if not label_table.empty:
        lt = label_table[label_table["run"].isin(runs)]
        lines += [
            "## Sequence signal per RBP against the run's AUROC",
            "",
            (
                "Per RBP, `label_auc` is how well the feature alone separates the annotated "
                "positives from the negatives (mean over cell lines; motif features only for the "
                "RBPs with a motif). Spearman over RBPs with the run's AUROC (P2): `signed` uses "
                "the label AUROC, `strength` its distance from 0.5. Interval: bootstrap over "
                "RBPs; q: BH over the table. Observational, over few RBPs."
            ),
            "",
            _markdown(lt.assign(run=lt["run"].map(lambda r: labels.get(r, r)))),
            "",
        ]
    subset_table = results.get("subsets", pd.DataFrame())
    if not subset_table.empty:
        rules = {
            str(k): ", ".join(f"{a}={b_}" for a, b_ in v.items())
            for k, v in (cfg.features.get("subsets") or {}).items()
        }
        lines += [
            "## Exclusion subsets (negatives dropped by a rule; labels unchanged)",
            "",
            (
                "Each subset keeps every positive and drops the negatives matching its rule "
                "(missing values kept). `pooled_*`: experiment-stratified AUROC (pairs within "
                "an experiment), difference kept - all with an RBP-bootstrap interval; "
                "`mean_delta`: mean over RBPs of the per-RBP difference (t interval). Rules: "
                + "; ".join(f"`{k}`: {v}" for k, v in rules.items())
                + ". A dropped negative is not shown to be a binding site, nor a kept one a "
                "non-binding site: all of this is relative to the available eCLIP annotations."
            ),
            "",
        ]
        s = subset_table.assign(run=subset_table["run"].map(lambda r: labels.get(r, r)))
        keep = [
            "run",
            "subset",
            "removed_neg",
            "removed_fraction",
            "experiments_with_removal",
            "pooled_auroc_all",
            "pooled_auroc_kept",
            "pooled_delta",
            "pooled_delta_low",
            "pooled_delta_high",
            "pooled_delta_q",
            "mean_delta",
            "mean_delta_low",
            "mean_delta_high",
        ]
        lines += [_markdown(s[[k for k in keep if k in s]], 4), ""]
    if not cont.empty:
        mine = _feature_order(cont[cont["run"].isin(runs)], continuous)
        lines += [
            "## Continuous features",
            "",
            (
                "`label_auc`: the feature's own separation of annotated positives from negatives "
                "(mean over RBPs, t interval; runs with the same training set and window length "
                "share a column)."
            ),
            "",
        ]
        label = mine[mine["statistic"] == "label_auc"]
        lines += [
            _markdown(
                _by_run(
                    label,
                    ["feature"],
                    lambda r: _ci(r.mean, r.low, r.high),
                    runs,
                    labels,
                    merge_equal=True,
                )
            ),
            "",
        ]
        within = mine[mine["statistic"].isin(["auc_tp_fn", "auc_tn_fp", "rho_pos", "rho_neg"])]
        effect = (within["mean"] - within["null"]).abs()
        big = effect.groupby([within["feature"], within["statistic"]]).transform("max")
        shown = within[big >= float(rep.min_effect)]
        total = within[["feature", "statistic"]].drop_duplicates().shape[0]
        n_shown = shown[["feature", "statistic"]].drop_duplicates().shape[0]
        lines += [
            (
                "Within-class associations: `auc_tp_fn`, the probability that a true positive has a "
                "larger value than a false negative (same class, different prediction), `auc_tn_fp` "
                "likewise for negatives (null 0.5); `rho_pos` / `rho_neg`, the Spearman correlation "
                "of the feature with the margin among positives / negatives (threshold-free, null 0). "
                f"Mean over RBPs with t interval, `*`: BH q < {fdr:g}. Shown: the {n_shown} of {total} "
                f"feature-statistic pairs where some run differs from the null by at least "
                f"{float(rep.min_effect):g} (all: `continuous_summary.csv`)."
            ),
            "",
        ]

        def mark(row: Any) -> str:
            text = _ci(row.mean, row.low, row.high)
            return text + ("*" if text and pd.notna(row.q) and row.q < fdr else "")

        lines += [_markdown(_by_run(shown, ["feature", "statistic"], mark, runs, labels)), ""]
    lines += [
        "## Files",
        "",
        "- `strata.csv`: per run, experiment, feature and stratum, P2's stratum metrics.",
        "- `strata_summary.csv`: those metrics summarised over RBPs, with contrasts and tests.",
        "- `pooled_strata.csv`: the pooled AUROC and the dTPR, dTNR, d(fraction predicted positive).",
        "- `feature_outcomes.csv`: the TP, FN, TN and FP groups by stratum.",
        "- `continuous.csv`, `continuous_summary.csv`: within-class statistics per experiment and over RBPs.",
        "- `subsets.csv`, `subsets_summary.csv`: the exclusion subsets per experiment and pooled.",
        "- `label_auc_correlations.csv`: the per-RBP sequence signal against the run's AUROC.",
        "- `figures/`: per feature group, pooled AUROC and dTPR/dTNR, P2-method panels, continuous forests.",
        "",
    ]
    path = out / "report.md"
    path.write_text("\n".join(lines))
    return path


def combine_features(cfg: DictConfig) -> Path:
    """Write the combined tables, figures and report (module docstring)."""
    start = time.time()
    out = features_dir(cfg)
    loaded = load_rbp_results(cfg)
    strata, replicates, continuous = loaded["strata"], loaded["replicates"], loaded["continuous"]
    summary = strata_summary(strata, replicates, cfg, by_run=True)
    pooled = pooled_strata(strata, cfg)
    outcomes = feature_outcomes(strata)
    cont_summary = continuous_summary(continuous, cfg) if not continuous.empty else pd.DataFrame()
    subsets = loaded["subsets"]
    subset_summary = subsets_summary(subsets, cfg)
    label_corr = label_auc_correlations(continuous, cfg)
    out.mkdir(parents=True, exist_ok=True)
    tables = {
        "strata": strata.drop(columns="row"),
        "strata_summary": summary,
        "pooled_strata": pooled,
        "feature_outcomes": outcomes,
        "continuous": continuous,
        "continuous_summary": cont_summary,
        "subsets": subsets,
        "subsets_summary": subset_summary,
        "label_auc_correlations": label_corr,
    }
    for name, table in tables.items():
        table.to_csv(out / f"{name}.csv", index=False)
    b = cfg.baseline.figures
    reference = list(b.reference)
    runs = [*b.encoders, *reference]  # encoders first, the reference runs after them
    colors = fig.run_colors(runs, reference)
    labels = {str(k): str(v) for k, v in b.labels.items()}
    figures = out / "figures"
    figures.mkdir(exist_ok=True)
    for old in [*figures.glob("*.png"), *figures.glob("*.pdf")]:
        old.unlink()  # figures of an earlier combine (other features or groups)
    confidence = float(cfg.baseline.confidence)
    titles = {
        "rho_pos": "Spearman with margin, positives",
        "rho_neg": "Spearman with margin, negatives",
        "auc_tp_fn": "TP vs FN",
        "auc_tn_fp": "TN vs FP",
        "label_auc": "positives vs negatives",
    }
    names = list(dict.fromkeys([*strata["feature"], *continuous.get("feature", [])]))
    for group, members in feature_groups(cfg, names).items():
        in_group = summary["feature"].isin(members)
        for metric, name in (
            ("tpr", "sensitivity"),
            ("tnr", "specificity"),
            ("auroc", "auroc"),
            ("concordance_cell", "cell_concordance"),
        ):
            fig.feature_panels(
                summary[in_group],
                metric,
                runs,
                labels,
                colors,
                figures,
                f"{name}_by_feature_{group}",
                int(cfg.baseline.min_rbps),
                confidence,
            )
        for metric, xlabel, null in (
            ("auroc", "experiment-stratified AUROC", 0.5),
            ("delta_tpr", "TPR difference from the reference stratum", 0.0),
            ("delta_tnr", "TNR difference from the reference stratum", 0.0),
        ):
            fig.pooled_strata(
                pooled[pooled["feature"].isin(members)],
                metric,
                runs,
                labels,
                colors,
                figures,
                f"pooled_{metric}_{group}",
                xlabel,
                null,
                confidence,
            )
        if not cont_summary.empty:
            mine = cont_summary[cont_summary["feature"].isin(members)]
            for stats_, name in (
                (["rho_pos", "rho_neg"], "continuous_rho"),
                (["auc_tp_fn", "auc_tn_fp", "label_auc"], "continuous_auc"),
            ):
                fig.continuous_forest(
                    mine,
                    stats_,
                    runs,
                    labels,
                    colors,
                    figures,
                    f"{name}_{group}",
                    titles,
                    confidence,
                )
    write_report(
        out,
        {
            "strata": strata,
            "summary": summary,
            "pooled": pooled,
            "continuous_summary": cont_summary,
            "subsets": subset_summary,
            "label_auc": label_corr,
        },
        cfg,
    )
    log.info("features combine: %d strata rows in %.1f s", len(strata), time.time() - start)
    return out
