"""Confounding, on the original matched pairs.

Every comparison here is made *within* an unambiguous matched pair: one eCLIP crosslink site
and the single control the rbpkit matching gave it (same gene, same region type, same centre
nucleotide, at least 513 nt from any crosslink). The outcome is whether the positive gets the
higher score. This keeps the matching structure, so a stratum contrast cannot be driven by a
different mix of genes or regions between the classes.

For each named confounder pair the pairs are cross-stratified and the question is whether the
apparent effect of the first variable survives inside levels of the second. Uncertainty is a
cluster bootstrap over RBPs.
"""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path

import numpy as np
import pandas as pd
from omegaconf import DictConfig

from src.heterogeneity import statlib

SITE_COLUMNS = [
    "site_id",
    "gene_id",
    "gene_type",
    "RBP",
    "cell_line",
    "label",
    "region_col",
    "in_all_runs",
    "unambiguous_pair",
    "match_cell",
]

#: Site features carried into the pair table as positive, negative, mean and difference.
PAIR_FEATURES = [
    "gene_length",
    "region_length",
    "repeat_fraction",
    "gc",
    "dust",
    "entropy",
    "xl_nearest",
    "retained_fraction",
    "relative_position",
    "splice_distance",
    "longest_homopolymer",
    "composition_fold1596_train_val",
    "splice_in_window",
]

#: blastn similarity columns of the input window, renamed from the site-level table.
SIMILARITY_COLUMNS = {
    "best_identity": "rna_best_identity",
    "cov_identity": "rna_cov_identity",
    "verbatim_cov": "rna_verbatim_cov",
}

#: (label, variable A, variable B): is the effect of A the effect of B in disguise?
CONFOUNDER_PAIRS = [
    ("RNA length vs region type", "region", "gene_length_t"),
    ("Region type vs repeat content", "region", "repeat_t"),
    ("RNA length vs similarity to training data", "gene_length_t", "train_sim_t"),
    ("RNA length vs verbatim training coverage", "gene_length_t", "verbatim_cov_t"),
    ("Training similarity vs RNA biotype", "train_sim_t", "biotype"),
    ("Negative-sampling distance vs repeat content", "negdist_t", "repeat_t"),
    ("Repeat content vs GC", "repeat_t", "gc_t"),
    ("Region type vs region length", "region", "region_length_t"),
]

#: Site-level explanatory variables whose rank correlation matrix is reported (T9).
EXPLANATORY = [
    "gene_length_pos",
    "region_length_pos",
    "repeat_fraction_mean",
    "gc_mean",
    "dust_mean",
    "entropy_mean",
    "composition_fold1596_train_val_mean",
    "xl_nearest_neg",
    "relative_position_pos",
    "splice_distance_pos",
    "longest_homopolymer_mean",
    "retained_fraction_pos",
    "rna_verbatim_cov_mean",
    "rna_best_identity_mean",
]


def tertile(values: pd.Series, labels: Sequence[str], bins: int) -> pd.Series:
    """Equal-count bins of ``values``, or all-missing when they cannot be cut.

    Parameters
    ----------
    values : pandas.Series
        Values to bin.
    labels : sequence of str
        Bin labels, one per bin.
    bins : int
        Number of equal-count bins.

    Returns
    -------
    pandas.Series
        The bin of each value; missing where a value is missing or the cut is impossible.
    """
    try:
        return pd.qcut(values, bins, labels=list(labels), duplicates="drop")
    except (TypeError, ValueError):
        return pd.Series(pd.NA, index=values.index)


def build_pair_table(cfg: DictConfig) -> pd.DataFrame:
    """Build the unambiguous matched pairs with their features and per-run outcome.

    One row per (RBP, cell line, matching cell): the positive's and its control's feature
    values, their mean and difference, and whether each run scored the positive above the
    control (1), below it (0) or equal (0.5).

    Parameters
    ----------
    cfg : omegaconf.DictConfig
        Composed ``conf/heterogeneity.yaml``.

    Returns
    -------
    pandas.DataFrame
        The pair table, as cached in ``matched_pairs.parquet``.
    """
    settings = cfg.heterogeneity
    analysis_dir = Path(cfg.paths.failure_analysis_dir)
    runs = list(settings.primary_runs)

    sites = pd.read_parquet(analysis_dir / "unify/sites.parquet", columns=SITE_COLUMNS)
    sites = sites[sites["in_all_runs"] & sites["unambiguous_pair"]].copy()
    print("sites in unambiguous pairs:", len(sites))

    frames = []
    for path in sorted((analysis_dir / "site_features/rbps").glob("*.parquet")):
        frame = pd.read_parquet(path)
        keep = ["site_id", "length"] + [c for c in PAIR_FEATURES if c in frame.columns]
        frame = frame[keep]
        frame = frame[frame["length"] == settings.site_length].drop(columns=["length"])
        frames.append(frame)
    features = pd.concat(frames, ignore_index=True)
    # Booleans would break the positive-minus-negative differences below.
    for column in features.columns:
        if features[column].dtype == bool:
            features[column] = features[column].astype(float)
    sites = sites.merge(features, on="site_id", how="left")

    similarity_frames = []
    for path in sorted((analysis_dir / "similarity/sites").glob("*.parquet")):
        frame = pd.read_parquet(path, columns=["site_id", "training", "level", *SIMILARITY_COLUMNS])
        frame = frame[
            (frame["level"] == settings.rna_similarity_level)
            & (frame["training"] == settings.rna_similarity_training)
        ]
        similarity_frames.append(
            frame.drop(columns=["training", "level"]).rename(columns=SIMILARITY_COLUMNS)
        )
    sites = sites.merge(pd.concat(similarity_frames, ignore_index=True), on="site_id", how="left")
    pair_features = [*PAIR_FEATURES, *SIMILARITY_COLUMNS.values()]

    predictions = pd.read_parquet(
        analysis_dir / "unify/predictions.parquet", columns=["site_id", "run", "margin", "valid"]
    )
    predictions = predictions[predictions["run"].isin(runs) & predictions["valid"]].drop(
        columns=["valid"]
    )
    predictions = predictions.pivot_table(
        index="site_id", columns="run", values="margin", observed=True
    )
    predictions.columns = [f"margin_{c}" for c in predictions.columns]
    sites = sites.merge(predictions.reset_index(), on="site_id", how="left")

    index = ["RBP", "cell_line", "match_cell"]
    positive = sites[sites["label"] == 1].set_index(index)
    negative = sites[sites["label"] == 0].set_index(index)
    negative = negative[~negative.index.duplicated()]
    positive = positive[~positive.index.duplicated()]
    common = positive.index.intersection(negative.index)
    positive, negative = positive.loc[common], negative.loc[common]

    pair = pd.DataFrame(index=common).reset_index()
    pair["gene_id"] = positive["gene_id"].to_numpy()
    pair["gene_type"] = positive["gene_type"].to_numpy()
    pair["region"] = positive["region_col"].to_numpy()
    for column in pair_features:
        if column not in positive.columns:
            continue
        a = pd.to_numeric(positive[column], errors="coerce").to_numpy(dtype=float)
        b = pd.to_numeric(negative[column], errors="coerce").to_numpy(dtype=float)
        pair[f"{column}_pos"], pair[f"{column}_neg"] = a, b
        pair[f"{column}_mean"] = (a + b) / 2
        pair[f"{column}_diff"] = a - b
    for run in runs:
        margin_pos = positive[f"margin_{run}"].to_numpy(dtype=float)
        margin_neg = negative[f"margin_{run}"].to_numpy(dtype=float)
        scored = np.isfinite(margin_pos) & np.isfinite(margin_neg)
        correct = np.where(
            margin_pos > margin_neg, 1.0, np.where(margin_pos < margin_neg, 0.0, 0.5)
        )
        pair[f"correct_{run}"] = np.where(scored, correct, np.nan)
    return pair


def add_strata(pair: pd.DataFrame, labels: Sequence[str], bins: int) -> pd.DataFrame:
    """Add the stratifying variables of the confounder pairs to the pair table.

    Length and distance are binned on their log, which is monotone, so the bins are the same
    as on the raw values but the clip keeps the log finite.

    Parameters
    ----------
    pair : pandas.DataFrame
        Pair table from :func:`build_pair_table`.
    labels : sequence of str
        Bin labels.
    bins : int
        Number of equal-count bins.

    Returns
    -------
    pandas.DataFrame
        ``pair`` with the tertile and biotype columns.
    """
    pair = pair.copy()
    pair["gene_length_t"] = tertile(np.log10(pair["gene_length_pos"]), labels, bins)
    pair["repeat_t"] = tertile(pair["repeat_fraction_mean"], labels, bins)
    pair["gc_t"] = tertile(pair["gc_mean"], labels, bins)
    pair["train_sim_t"] = tertile(pair["composition_fold1596_train_val_mean"], labels, bins)
    pair["negdist_t"] = tertile(np.log10(pair["xl_nearest_neg"].clip(lower=1)), labels, bins)
    pair["region_length_t"] = tertile(
        np.log10(pair["region_length_pos"].clip(lower=1)), labels, bins
    )
    pair["biotype"] = np.where(pair["gene_type"] == "protein_coding", "protein_coding", "other")
    pair["verbatim_cov_t"] = tertile(pair["rna_verbatim_cov_mean"], labels, bins)
    pair["rna_ident_t"] = tertile(pair["rna_best_identity_mean"], labels, bins)
    return pair


def confounding(cfg: DictConfig) -> None:
    """Cross-stratify each named confounder pair and test whether each effect survives.

    Parameters
    ----------
    cfg : omegaconf.DictConfig
        Composed ``conf/heterogeneity.yaml``. Caches the pair table in
        ``paths.heterogeneity_data_dir`` and writes ``T6``-``T9`` to
        ``paths.heterogeneity_tables_dir``.
    """
    settings = cfg.heterogeneity
    minimum = settings.min_units
    ci = list(settings.ci_percentiles)
    labels = list(settings.tertile_labels)
    runs = list(settings.primary_runs)
    data_dir = Path(cfg.paths.heterogeneity_data_dir)
    tables_dir = Path(cfg.paths.heterogeneity_tables_dir)
    tables_dir.mkdir(parents=True, exist_ok=True)
    # Two independent streams from the same seed: the stratum means and the paired tests were
    # drawn from separate generators in the run that produced the saved tables.
    stratum_rng = np.random.default_rng(settings.seed)
    test_rng = np.random.default_rng(settings.seed)

    cache = data_dir / "matched_pairs.parquet"
    if cache.exists():
        pair = pd.read_parquet(cache)
    else:
        pair = build_pair_table(cfg)
        data_dir.mkdir(parents=True, exist_ok=True)
        pair.to_parquet(cache, index=False)

    print(
        "unambiguous matched pairs:",
        len(pair),
        "experiments:",
        pair.groupby(["RBP", "cell_line"], observed=True).ngroups,
        "genes:",
        pair["gene_id"].nunique(),
        "RBPs:",
        pair["RBP"].nunique(),
    )

    def stratum_mean(frame: pd.DataFrame, value: str) -> tuple[float, float, float, int]:
        """Mean of the per-RBP means of ``value``, with a bootstrap interval over RBPs."""
        per_rbp = frame.groupby("RBP", observed=True)[value].mean().dropna()
        if len(per_rbp) < minimum.stratum:
            return np.nan, np.nan, np.nan, len(per_rbp)
        v = per_rbp.to_numpy(float)
        index = stratum_rng.integers(0, v.size, size=(settings.stratum_n_boot, v.size))
        boots = v[index].mean(axis=1)
        return (
            float(v.mean()),
            float(np.percentile(boots, ci[0])),
            float(np.percentile(boots, ci[1])),
            int(v.size),
        )

    def strata(frame: pd.DataFrame, run: str, by: Sequence[str]) -> pd.DataFrame:
        """Mean within-pair concordance per stratum, averaged over RBPs."""
        out = []
        column = f"correct_{run}"
        for key, group in frame.groupby(list(by), observed=True):
            key = key if isinstance(key, tuple) else (key,)
            mean, low, high, n_rbps = stratum_mean(group, column)
            record = dict(zip(by, key))
            record.update(
                {
                    "run": run,
                    "concordance": mean,
                    "ci_low": low,
                    "ci_high": high,
                    "n_pairs": len(group),
                    "n_genes": group["gene_id"].nunique(),
                    "n_rbps": n_rbps,
                }
            )
            out.append(record)
        return pd.DataFrame(out)

    pair = add_strata(pair, labels, settings.tertiles)

    marginal_rows, joint_rows = [], []
    for run in runs:
        for name, a, b in CONFOUNDER_PAIRS:
            d = pair.dropna(subset=[a, b, f"correct_{run}"])
            if len(d) < minimum.stratum_pairs:
                continue
            marginal_a = strata(d, run, [a]).assign(contrast=name, role="marginal_A", other=b)
            marginal_b = strata(d, run, [b]).assign(contrast=name, role="marginal_B", other=a)
            marginal_a = marginal_a.rename(columns={a: "level"})
            marginal_b = marginal_b.rename(columns={b: "level"})
            marginal_a["variable"], marginal_b["variable"] = a, b
            marginal_rows += [marginal_a, marginal_b]
            joint = strata(d, run, [a, b]).assign(contrast=name)
            joint = joint.rename(columns={a: "level_A", b: "level_B"})
            joint["variable_A"], joint["variable_B"] = a, b
            joint_rows.append(joint)

    marginal = pd.concat(marginal_rows, ignore_index=True)
    joint = pd.concat(joint_rows, ignore_index=True)
    marginal.to_csv(tables_dir / "T6_confounding_marginal.csv", index=False)
    joint.to_csv(tables_dir / "T7_confounding_joint.csv", index=False)

    # Does the A effect survive inside each level of B? The two levels compared are the best
    # and the worst of A in these same data, which makes the contrast positive by construction
    # and the p-value anti-conservative: see the pre-specified version in T8b.
    survival = []
    for (run, contrast), group in joint.groupby(["run", "contrast"], observed=True):
        a, b = group["variable_A"].iloc[0], group["variable_B"].iloc[0]
        d = pair.dropna(subset=[a, b, f"correct_{run}"])
        for level_b, within in d.groupby(b, observed=True):
            if within[a].dropna().nunique() < 2:
                continue
            per_rbp = within.groupby(["RBP", a], observed=True)[f"correct_{run}"].mean().unstack()
            per_rbp = per_rbp.dropna(axis=1, how="all")
            if per_rbp.shape[1] < 2:
                continue
            top, bottom = per_rbp.mean().idxmax(), per_rbp.mean().idxmin()
            both = per_rbp[[top, bottom]].dropna()
            if len(both) < minimum.paired_levels:
                continue
            result = statlib.boot_mean_diff(
                both[top].to_numpy(),
                both[bottom].to_numpy(),
                n_boot=settings.contrast_n_boot,
                rng=test_rng,
                min_units=minimum.mean_diff,
                ci_percentiles=ci,
                paired=True,
            )
            survival.append(
                {
                    "run": run,
                    "contrast": contrast,
                    "variable": a,
                    "within_level_of": b,
                    "level": str(level_b),
                    "top_level": str(top),
                    "bottom_level": str(bottom),
                    "diff_top_minus_bottom": result["diff"],
                    "ci_low": result["ci_low"],
                    "ci_high": result["ci_high"],
                    "p": result["p"],
                    "n_rbps": result["n"],
                    "n_pairs": len(within),
                }
            )
    survival = pd.DataFrame(survival)
    survival["q_bh"] = statlib.bh(survival["p"])
    survival.to_csv(tables_dir / "T8_confounding_survival.csv", index=False)

    print("\n== Does each effect survive inside levels of its confounder? (frozen DNABERT-2) ==")
    shown = survival[survival["run"] == "frozen_dnabert2_l1001"]
    print(
        shown[
            [
                "contrast",
                "variable",
                "within_level_of",
                "level",
                "top_level",
                "bottom_level",
                "diff_top_minus_bottom",
                "ci_low",
                "ci_high",
                "q_bh",
                "n_rbps",
            ]
        ]
        .round(4)
        .to_string(index=False)
    )

    present = [c for c in EXPLANATORY if c in pair.columns]
    # Pearson on the ranks is Spearman, and it keeps the pairwise handling of missing values.
    correlation = pair[present].apply(lambda s: s.rank()).corr(method="pearson")
    correlation.to_csv(tables_dir / "T9_explanatory_correlation_sites.csv")
    print("\n== Spearman correlation among site-level explanatory variables (head) ==")
    print(correlation.round(2).iloc[:6, :6].to_string())
    print("\ndone")
