"""P5 combine step: stages 8 and 10 over all RBPs (``<paths.failure_analysis_dir>/pairs/``).

Reads every RBP's files of :mod:`src.failure_analysis.pairs` (refusing any written with other
settings, code, inputs or gene weights) and writes:

- ``stage8_experiments.csv``: every stage-8 statistic per experiment, with gene-bootstrap
  percentile intervals, Wald p from the bootstrap SE and BH q over experiments where
  replicated; ``stage8_summary.csv``: the mean over RBPs (each RBP once: the mean of its cell
  lines) with the t interval over RBPs and the Wilcoxon test against the null (kappa,
  difference and category excess 0), BH within each statistic.
- ``category_contrasts.csv``: per pair variable, the standardised difference of its mean
  between two categories (all wrong vs all right; RNA-native encoders only vs DNABERT-2 only),
  summarised over RBPs; ``category_features.csv``: the per-experiment means.
- ``univariate_summary.csv`` (stage 10.1): each univariate statistic of every pair variable
  and run, summarised over RBPs; ``univariate_pooled.csv``: per run, the odds ratio of a
  correctly ranked pair per SD of each model feature in the pair sample, alone, with two-way
  cluster-robust (gene, RBP) intervals and BH within the run.
- ``binned.csv``: per run, binned variable and bin, the pooled within-experiment concordance
  (sum of correct weight over all experiments' pairs in the bin / their weight) with a
  bootstrap over RBPs; ``binned_differences.csv``: the same for the encoders' paired
  differences, and the contrast of each bin's difference with the reference (largest) bin
  (does the encoder gap depend on the feature?).
- ``protein_level.csv``: Spearman correlations over RBPs between P2's per-RBP AUROC and
  within-cell concordance and protein features (P3) and the RBP's pair composition.
- Stage 10.2 (:mod:`src.failure_analysis.pair_models`): ``model_collinearity.csv``,
  ``model_coefficients.csv`` (the pooled encoder model with interactions, the within-experiment
  model per encoder, the window-length model of the released checkpoint), ``model_effects.csv``
  (each feature's effect at every encoder or window length), ``model_cv.csv`` (penalty choice
  and nested feature sets, folds grouped by gene or by RBP), ``tree_rules.txt``,
  ``tree_leaves.csv``.
- figures (``figures/``) and ``report.md``.
"""

from __future__ import annotations

import json
import logging
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from omegaconf import DictConfig
from scipy import stats

from src.failure_analysis import metrics as m
from src.failure_analysis import pair_models as pm
from src.failure_analysis.baseline import (
    baseline_dir,
    baseline_rbps,
    gene_universe,
    gene_weights,
    weights_fingerprint,
)
from src.failure_analysis.features_combine import _ci, _markdown, bootstrap_p
from src.failure_analysis.pairs import (
    AGREEMENT_REPLICATED,
    CATEGORIES,
    UNIVARIATE,
    PairsError,
    compared_runs,
    encoder_runs,
    feature_key,
    feature_specs,
    pairs_dir,
    rbp_dir,
    rbp_settings,
    stage8_runs,
)
from src.failure_analysis.unify import git_commit

log = logging.getLogger(__name__)

#: Null value of each replicated or summarised stage-8 statistic (None: not tested).
STAGE8_NULL = {
    "kappa": 0.0,
    "difference": 0.0,
    "excess": 0.0,
    "observed": None,
    "expected": None,
    "ratio": 1.0,
    "all": 0.0,
    "positives": 0.0,
    "negatives": 0.0,
    "cell_centred": 0.0,
    "pair_difference": 0.0,
    "both_right": None,
    "a_only": None,
    "b_only": None,
    "both_wrong": None,
    "accuracy_a": None,
    "accuracy_b": None,
}
#: Category contrasts of the feature distributions (a minus b, in SDs of the variable).
CONTRASTS = (("all_wrong", "all_right"), ("rna_native_only", "dnabert2_only"))


# ---------------------------------------------------------------------------------------------
# Loading
# ---------------------------------------------------------------------------------------------


def load_results(cfg: DictConfig, sample_columns: list[str] | None = None) -> dict[str, Any]:
    """Every RBP's P5 files, concatenated (stage-8 replicate rows re-indexed).

    Raises
    ------
    PairsError
        If an RBP is missing or was written with other settings, code, inputs or weights.
    """
    universe = gene_universe(cfg)
    weights_hash = weights_fingerprint(universe, gene_weights(cfg, len(universe)))
    stale = []
    names = baseline_rbps(cfg)
    for rbp in names:
        marker = rbp_dir(cfg, rbp) / "complete.json"
        if not marker.is_file():
            raise PairsError(f"{rbp}: P5 not computed ({marker.parent})")
        wanted = json.loads(json.dumps(rbp_settings(cfg, rbp, weights_hash)))
        if json.loads(marker.read_text(encoding="utf-8")).get("settings") != wanted:
            stale.append(rbp)
    if stale:
        raise PairsError(
            f"{len(stale)} RBPs were computed with other settings, code, inputs or gene weights "
            f"(e.g. {', '.join(stale[:5])}): rerun the rbps step"
        )
    parts: dict[str, list[Any]] = {
        k: []
        for k in (
            "stage8",
            "replicates",
            "category_features",
            "univariate",
            "binned",
            "sample",
            "sample_features",
            "summaries",
        )
    }
    offset = 0
    for rbp in names:
        folder = rbp_dir(cfg, rbp)
        s8 = pd.read_parquet(folder / "stage8.parquet")
        reps = np.load(folder / "stage8_replicates.npz")["values"]
        s8.loc[s8["replicate"] >= 0, "replicate"] += offset
        offset += len(reps)
        parts["stage8"].append(s8)
        parts["replicates"].append(reps)
        for name in ("category_features", "univariate", "binned"):
            parts[name].append(pd.read_parquet(folder / f"{name}.parquet"))
        parts["sample"].append(pd.read_parquet(folder / "sample.parquet"))
        features = pd.read_parquet(folder / "sample_features.parquet")
        if sample_columns is not None:
            keep = ["rbp", "cell_line", "pair", "training", "length"]
            features = features[[c for c in features.columns if c in keep or c in sample_columns]]
        parts["sample_features"].append(features)
        done = json.loads((folder / "complete.json").read_text(encoding="utf-8"))
        parts["summaries"] += done["experiments"]
    return {
        "stage8": pd.concat(parts["stage8"], ignore_index=True),
        "replicates": np.concatenate(parts["replicates"]),
        "category_features": pd.concat(parts["category_features"], ignore_index=True),
        "univariate": pd.concat(parts["univariate"], ignore_index=True),
        "binned": pd.concat(parts["binned"], ignore_index=True),
        "sample": pd.concat(parts["sample"], ignore_index=True),
        "sample_features": pd.concat(parts["sample_features"], ignore_index=True),
        "summaries": pd.DataFrame(parts["summaries"]),
    }


# ---------------------------------------------------------------------------------------------
# Summaries over RBPs
# ---------------------------------------------------------------------------------------------


def rbp_summary(
    table: pd.DataFrame,
    by: list[str],
    value: str,
    null: float | None,
    confidence: float,
    min_rbps: int,
) -> pd.DataFrame:
    """Mean over RBPs (each RBP once: the mean of its cell lines) of ``value`` per ``by`` group.

    t interval over RBPs and Wilcoxon test against ``null`` (none if ``null`` is None), both
    with at least ``min_rbps`` RBPs.
    """
    rows = []
    for keys, part in table.groupby(by, sort=False, dropna=False):
        keys = keys if isinstance(keys, tuple) else (keys,)
        per_rbp = part.groupby("rbp")[value].mean().dropna()
        n = len(per_rbp)
        row = dict(zip(by, keys, strict=True)) | {"rbps": n}
        if n:
            mean = float(per_rbp.mean())
            row |= {"mean": mean, "median": float(per_rbp.median())}
            if n >= max(min_rbps, 2) and per_rbp.std(ddof=1) > 0:
                half = stats.t.ppf(0.5 + confidence / 2, n - 1) * per_rbp.std(ddof=1) / np.sqrt(n)
                row |= {"low": mean - half, "high": mean + half}
                if null is not None:
                    centred = per_rbp.to_numpy() - null
                    row |= {
                        "null": null,
                        "wilcoxon_p": float(stats.wilcoxon(centred).pvalue)
                        if (centred != 0).any()
                        else np.nan,
                        "rbps_above": int((centred > 0).sum()),
                    }
        rows.append(row)
    return pd.DataFrame(rows)


def _add_q(table: pd.DataFrame, p: str, by: list[str], name: str = "q") -> pd.DataFrame:
    table[name] = np.nan
    if p not in table:
        return table
    for _, part in table.groupby(by, sort=False, dropna=False):
        table.loc[part.index, name] = m.bh_qvalues(part[p].to_numpy(float))
    return table


def stage8_experiments(
    stage8: pd.DataFrame, replicates: np.ndarray, cfg: DictConfig
) -> pd.DataFrame:
    """Per-experiment stage-8 rows with intervals, p and q where replicated."""
    confidence = float(cfg.baseline.confidence)
    table = stage8.copy()
    for column in ("low", "high", "se", "p"):
        table[column] = np.nan
    has = table["replicate"].to_numpy() >= 0
    if has.any():
        reps = replicates[table.loc[has, "replicate"].to_numpy()]
        low, high = m.percentile_interval(reps, confidence)
        se = np.nanstd(reps, axis=1, ddof=1)
        table.loc[has, "low"], table.loc[has, "high"], table.loc[has, "se"] = low, high, se
        nulls = table.loc[has, "statistic"].map(lambda s: STAGE8_NULL.get(s))
        estimate = table.loc[has, "value"].to_numpy(float)
        p = np.full(len(estimate), np.nan)
        ok = nulls.notna().to_numpy()
        p[ok] = m.wald_p(estimate[ok] - nulls[ok].to_numpy(float), se[ok])
        table.loc[has, "p"] = p
    return _add_q(table, "p", ["kind", "statistic", "run_a", "run_b", "category"])


def stage8_summary(experiments: pd.DataFrame, cfg: DictConfig) -> pd.DataFrame:
    """Mean over RBPs of every stage-8 statistic, with experiments significant at BH q < fdr."""
    confidence, min_rbps = float(cfg.baseline.confidence), int(cfg.baseline.min_rbps)
    fdr = float(cfg.baseline.fdr)
    rows = []
    by = ["kind", "statistic", "run_a", "run_b", "category"]
    for statistic, part in experiments.groupby("statistic", sort=False):
        summary = rbp_summary(part, by, "value", STAGE8_NULL.get(statistic), confidence, min_rbps)
        if statistic in (*AGREEMENT_REPLICATED, "excess"):
            sig = part.assign(
                above=(part["q"] < fdr) & (part["value"] > (STAGE8_NULL.get(statistic) or 0)),
                below=(part["q"] < fdr) & (part["value"] < (STAGE8_NULL.get(statistic) or 0)),
            )
            counts = sig.groupby(by, sort=False, dropna=False)[["above", "below"]].sum()
            summary = summary.merge(
                counts.reset_index().rename(
                    columns={"above": "experiments_above", "below": "experiments_below"}
                ),
                on=by,
                how="left",
            )
        rows.append(summary)
    out = pd.concat(rows, ignore_index=True)
    return _add_q(out, "wilcoxon_p", ["statistic"])


def category_contrasts(category_features: pd.DataFrame, cfg: DictConfig) -> pd.DataFrame:
    """Per variable: (mean in category a - mean in category b) / SD over all pairs, per
    experiment, summarised over RBPs (:data:`CONTRASTS`)."""
    confidence, min_rbps = float(cfg.baseline.confidence), int(cfg.baseline.min_rbps)
    keys = ["rbp", "cell_line", "variable"]
    wide = category_features.pivot_table(index=keys, columns="category", values="mean")
    sd = category_features[category_features["category"] == "all"].set_index(keys)["sd"]
    rows = []
    for a, b in CONTRASTS:
        if a not in wide or b not in wide:
            continue
        smd = ((wide[a] - wide[b]) / sd.reindex(wide.index)).replace([np.inf, -np.inf], np.nan)
        frame = smd.rename("smd").reset_index()
        frame["contrast"] = f"{a} - {b}"
        rows.append(frame)
    if not rows:
        return pd.DataFrame()
    table = pd.concat(rows, ignore_index=True)
    out = rbp_summary(table, ["contrast", "variable"], "smd", 0.0, confidence, min_rbps)
    return _add_q(out, "wilcoxon_p", ["contrast"])


def univariate_summary(univariate: pd.DataFrame, cfg: DictConfig) -> pd.DataFrame:
    """Each univariate statistic (:data:`src.failure_analysis.pairs.UNIVARIATE`) summarised
    over RBPs per run and variable; BH within the run and statistic."""
    confidence, min_rbps = float(cfg.baseline.confidence), int(cfg.baseline.min_rbps)
    rows = []
    for statistic, null in UNIVARIATE.items():
        if statistic not in univariate:
            continue
        part = rbp_summary(univariate, ["run", "variable"], statistic, null, confidence, min_rbps)
        part.insert(2, "statistic", statistic)
        rows.append(part)
    out = pd.concat(rows, ignore_index=True)
    out = out.rename(columns={"variable": "feature"})
    return _add_q(out, "wilcoxon_p", ["run", "statistic"])


def binned_pooled(binned: pd.DataFrame, cfg: DictConfig) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Pooled concordance per bin, the encoders' paired differences and their heterogeneity.

    Returns
    -------
    pooled : pandas.DataFrame
        Per run, binned variable and bin: pairs, weight, RBPs, concordance with an RBP-bootstrap
        interval.
    differences : pandas.DataFrame
        Per encoder pair, binned variable and bin: the pooled concordance difference with its
        interval and bootstrap p, and the contrast of that difference with the reference bin
        (the bin with the most weight), its interval, p and BH q within the comparison.
    """
    confidence = float(cfg.baseline.confidence)
    resamples = int(cfg.features.pooled_resamples)
    rng = np.random.default_rng(int(cfg.features.seed))
    rbps = np.sort(binned["rbp"].unique())
    draws = rng.integers(0, len(rbps), size=(resamples, len(rbps)))
    counts = np.stack([np.bincount(d, minlength=len(rbps)) for d in draws])  # [B, RBPs]
    code = {r: k for k, r in enumerate(rbps)}
    min_rbps = int(cfg.features.pooled_min_rbps)
    tails = (50 * (1 - confidence), 50 * (1 + confidence))
    pooled_rows = []
    per = binned.groupby(["run", "binned", "stratum", "order", "rbp"], as_index=False)[
        ["weight", "right", "pairs"]
    ].sum()
    for (run, name, stratum, order), part in per.groupby(
        ["run", "binned", "stratum", "order"], sort=False
    ):
        idx = part["rbp"].map(code).to_numpy()
        weight = np.zeros(len(rbps))
        right = np.zeros(len(rbps))
        weight[idx], right[idx] = part["weight"].to_numpy(), part["right"].to_numpy()
        row = {
            "run": run,
            "binned": name,
            "stratum": stratum,
            "order": int(order),
            "pairs": int(part["pairs"].sum()),
            "weight": float(weight.sum()),
            "rbps": int((weight > 0).sum()),
        }
        if row["rbps"] >= min_rbps and weight.sum() > 0:
            reps = (counts @ right) / np.where(counts @ weight > 0, counts @ weight, np.nan)
            low, high = np.nanpercentile(reps, tails)
            row |= {"concordance": float(right.sum() / weight.sum()), "low": low, "high": high}
        pooled_rows.append(row)
    pooled = pd.DataFrame(pooled_rows)

    encoders = encoder_runs(cfg)
    diff_rows = []
    for i, a in enumerate(encoders):
        for b in encoders[i + 1 :]:
            for name, part in per[per["run"].isin([a, b])].groupby("binned", sort=False):
                wide = part.pivot_table(
                    index=["stratum", "order", "rbp"], columns="run", values=["right", "weight"]
                ).fillna(0.0)
                strata = wide.index.droplevel("rbp").unique()
                values = {}
                for stratum, order in strata:
                    sub = wide.xs((stratum, order), level=("stratum", "order"))
                    idx = sub.index.map(code).to_numpy()
                    w = np.zeros(len(rbps))
                    d = np.zeros(len(rbps))
                    w[idx] = sub[("weight", a)].to_numpy()
                    d[idx] = sub[("right", a)].to_numpy() - sub[("right", b)].to_numpy()
                    values[(stratum, order)] = (w, d)
                if not values:
                    continue
                reference = max(values, key=lambda s: values[s][0].sum())
                w_ref, d_ref = values[reference]
                for (stratum, order), (w, d) in values.items():
                    row = {
                        "run_a": a,
                        "run_b": b,
                        "binned": name,
                        "stratum": stratum,
                        "order": int(order),
                        "reference": reference[0],
                        "weight": float(w.sum()),
                        "rbps": int((w > 0).sum()),
                    }
                    if row["rbps"] >= min_rbps and w.sum() > 0:
                        reps = (counts @ d) / np.where(counts @ w > 0, counts @ w, np.nan)
                        low, high = np.nanpercentile(reps, tails)
                        row |= {
                            "difference": float(d.sum() / w.sum()),
                            "low": low,
                            "high": high,
                            "p": bootstrap_p(reps),
                        }
                        if (stratum, order) != reference:
                            both = (w > 0) & (w_ref > 0)  # RBPs with both bins: paired
                            cw, cd = np.where(both, w, 0), np.where(both, d, 0)
                            rw, rd = np.where(both, w_ref, 0), np.where(both, d_ref, 0)
                            if cw.sum() > 0 and rw.sum() > 0:
                                c_reps = (counts @ cd) / np.where(
                                    counts @ cw > 0, counts @ cw, np.nan
                                ) - (counts @ rd) / np.where(counts @ rw > 0, counts @ rw, np.nan)
                                c_low, c_high = np.nanpercentile(c_reps, tails)
                                row |= {
                                    "contrast": float(cd.sum() / cw.sum() - rd.sum() / rw.sum()),
                                    "contrast_low": c_low,
                                    "contrast_high": c_high,
                                    "contrast_p": bootstrap_p(c_reps),
                                }
                    diff_rows.append(row)
    differences = pd.DataFrame(diff_rows)
    if len(differences):
        differences = _add_q(differences, "contrast_p", ["run_a", "run_b"], "contrast_q")
    return pooled, differences


# ---------------------------------------------------------------------------------------------
# Protein level and model frames
# ---------------------------------------------------------------------------------------------


def protein_columns(cfg: DictConfig, sample_features: pd.DataFrame) -> pd.DataFrame:
    """Model protein features per RBP and training set: ``max_identity``, ``train_pairs``
    (log1p of the RBP's exact-sequence training pairs), ``pos_share`` (their positive share
    minus 0.5; 0 without pairs), ``exact`` and ``has_motif`` (a known motif: P4's motif scores
    exist)."""
    from src.failure_analysis.similarity_combine import protein_table

    proteins = protein_table(cfg)
    n = proteins["exact_n_pos"].fillna(0) + proteins["exact_n_neg"].fillna(0)
    share = proteins["exact_pos_fraction"].astype(float)
    out = pd.DataFrame(
        {
            "rbp": proteins["rbp"],
            "training": proteins["training"],
            "max_identity": proteins["max_identity"].astype(float).fillna(0.0),
            "train_pairs": np.log1p(n.astype(float)),
            "pos_share": np.where(n > 0, share - 0.5, 0.0),
            "exact": proteins["exact_sequence"].astype(float),
        }
    )
    motif = [c for c in sample_features.columns if c.startswith("motif_site_max")]
    if motif:
        has = sample_features.groupby("rbp")[motif[0]].apply(lambda s: float(s.notna().any()))
        out["has_motif"] = out["rbp"].map(has).fillna(0.0)
    else:
        out["has_motif"] = 0.0
    return out


def model_frame(
    cfg: DictConfig,
    sample: pd.DataFrame,
    sample_features: pd.DataFrame,
    proteins: pd.DataFrame,
    runs: list[str],
    level_of: dict[str, str],
    factor: str,
) -> pd.DataFrame:
    """One row per sampled pair and run: outcome, features of the run's own feature set,
    protein features of its training set, and the run's level of ``factor``."""
    parts = []
    for run in runs:
        training, length = feature_key(cfg, run)
        features = sample_features[
            (sample_features["training"] == training) & (sample_features["length"] == length)
        ]
        frame = sample[["rbp", "cell_line", "pair", "gene_id", "two_site"]].copy()
        frame["correct"] = sample[f"correct__{run}"].to_numpy(float)
        frame["zdiff"] = sample[f"zdiff__{run}"].to_numpy(float)
        frame = frame.merge(
            features.drop(columns=["training", "length"]),
            on=["rbp", "cell_line", "pair"],
            how="left",
            validate="one_to_one",
        )
        frame = frame.merge(
            proteins[proteins["training"] == training].drop(columns=["training"]),
            on="rbp",
            how="left",
        )
        frame["run"] = run
        frame[factor] = level_of[run]
        parts.append(frame)
    return pd.concat(parts, ignore_index=True)


def protein_level(cfg: DictConfig, frame: pd.DataFrame) -> pd.DataFrame:
    """Spearman over RBPs between P2's per-RBP AUROC and within-cell concordance and protein
    and pair-composition features (RBP bootstrap interval, BH within the run)."""
    from src.failure_analysis.similarity_combine import (
        PROTEIN_FEATURES,
        bootstrap_spearman,
        protein_table,
    )

    metrics = pd.read_csv(baseline_dir(cfg) / "metrics.csv")
    runs = compared_runs(cfg)
    metrics = metrics[metrics["run"].isin(runs)]
    per_rbp = metrics.groupby(["run", "rbp"], as_index=False)[["auroc", "concordance_cell"]].mean()
    proteins = protein_table(cfg)
    rng = np.random.default_rng(int(cfg.features.seed))
    rows = []
    composition = (
        frame.assign(intron=(frame["region"].astype(str) == "intron").astype(float))
        .groupby(["run", "rbp"])
        .agg(
            exonic_share=("intron", lambda s: 1 - s.mean()),
            repeat_fraction_diff=("repeat_fraction_diff", "mean"),
            gc_diff=("gc_diff", "mean"),
            log_pairs=("pair", lambda s: np.log10(len(s))),
        )
        .reset_index()
    )
    for run, part in per_rbp.groupby("run", sort=False):
        training = feature_key(cfg, run)[0]
        joined = part.merge(proteins[proteins["training"] == training], on="rbp", how="left")
        joined = joined.merge(
            composition[composition["run"] == run].drop(columns="run"), on="rbp", how="left"
        )
        draws = rng.integers(0, len(joined), size=(int(cfg.features.pooled_resamples), len(joined)))
        features = {
            **PROTEIN_FEATURES,
            "exonic_share": None,
            "repeat_fraction_diff": None,
            "gc_diff": None,
            "log_pairs": None,
        }
        for feature, transform in features.items():
            if feature not in joined:
                continue
            x = joined[feature].astype(float).to_numpy()
            if transform == "log1p":
                x = np.log1p(np.maximum(x, 0))
            for metric in ("auroc", "concordance_cell"):
                rho, p, low, high = bootstrap_spearman(x, joined[metric].to_numpy(float), draws)
                rows.append(
                    {
                        "run": run,
                        "feature": feature,
                        "metric": metric,
                        "rbps": int(np.isfinite(x).sum()),
                        "rho": rho,
                        "low": low,
                        "high": high,
                        "p": p,
                    }
                )
    out = pd.DataFrame(rows)
    return _add_q(out, "p", ["run", "metric"])


# ---------------------------------------------------------------------------------------------
# Models (stage 10.2)
# ---------------------------------------------------------------------------------------------


def _cap_pairs(frame: pd.DataFrame, max_rows: int | None, seed: int) -> pd.DataFrame:
    """At most ``max_rows`` pairs (every run's row of a kept pair stays)."""
    keys = frame[["rbp", "cell_line", "pair"]].drop_duplicates()
    if max_rows is None or len(keys) <= max_rows:
        return frame
    kept = keys.sample(n=int(max_rows), random_state=seed)
    return frame.merge(kept, on=["rbp", "cell_line", "pair"], how="inner")


def fit_with_clusters(design: pm.Design, confidence: float) -> dict[str, Any]:
    """Unpenalised fit with two-way (gene, RBP) cluster-robust covariance."""
    X = design.X.to_numpy(float)
    beta, mu, bread = pm.fit_logistic(X, design.y)
    covariance, clipped = pm.cluster_covariance(X, design.y, mu, bread, [design.gene, design.rbp])
    table = pm.coefficient_table(list(design.X.columns), beta, covariance, confidence)
    return {"beta": beta, "covariance": covariance, "clipped": clipped, "table": table}


def univariate_pooled(frames: dict[str, pd.DataFrame], cfg: DictConfig) -> pd.DataFrame:
    """Per run and model feature: odds ratio per SD from a logistic fit of the feature alone."""
    model = cfg.pairs.model
    confidence = float(cfg.baseline.confidence)
    features = [*model.continuous, *model.protein]
    zero = list(model.get("zero_fill") or [])
    rows = []
    for run, frame in frames.items():
        for feature in features:
            try:
                design = pm.build_design(
                    frame, [feature], {}, zero_fill=[f for f in zero if f == feature]
                )
                fit = fit_with_clusters(design, confidence)
            except pm.ModelError as error:
                log.warning("univariate %s %s: %s", run, feature, error)
                continue
            row = fit["table"].iloc[1].to_dict()
            rows.append({"run": run, "feature": feature, "rows": len(design.y)} | row)
        for feature in ("region",):
            levels = [str(v) for v in model.region]
            design = pm.build_design(frame, [], {feature: (levels, levels[0])})
            fit = fit_with_clusters(design, confidence)
            for _, row in fit["table"].iloc[1:].iterrows():
                rows.append(
                    {"run": run, "feature": row["term"], "rows": len(design.y)} | row.to_dict()
                )
    out = pd.DataFrame(rows).drop(columns=["term"], errors="ignore")
    return _add_q(out, "p", ["run"])


def fit_models(
    cfg: DictConfig, encoder_frame: pd.DataFrame, length_frame: pd.DataFrame | None
) -> dict[str, Any]:
    """Every stage-10.2 model (module docstring)."""
    model = cfg.pairs.model
    confidence = float(cfg.baseline.confidence)
    seed = int(cfg.pairs.seed)
    folds = int(model.folds)
    labels = dict(cfg.baseline.figures.labels)
    encoders = encoder_runs(cfg)
    levels = [labels.get(r, r) for r in encoders]
    region_levels = [str(v) for v in model.region]
    continuous = [str(c) for c in model.continuous]
    protein = [str(c) for c in model.protein]
    zero = [str(c) for c in (model.get("zero_fill") or [])]
    interactions = [str(c) for c in model.interactions]
    categorical = {"region": (region_levels, region_levels[0])}
    coefficient_rows, effect_rows, cv_rows, notes = [], [], [], []

    # pooled encoder model with protein features and encoder interactions
    design = pm.build_design(
        encoder_frame,
        [*continuous, *protein],
        categorical,
        factor=("encoder", levels),
        interactions=interactions,
        zero_fill=zero,
    )
    collinear = pm.collinearity(design.X, [*continuous, *protein])
    fit = fit_with_clusters(design, confidence)
    notes.append(
        f"encoder model: {len(design.y):,} rows ({design.dropped:,} dropped for a missing "
        f"value), {design.X.shape[1]} terms, {fit['clipped']} variances clipped"
    )
    coefficient_rows.append(fit["table"].assign(model="encoders (pooled)"))
    base_terms = [c for c in design.X.columns if ":" not in c and not c.startswith("encoder=")]
    effects = pm.combined_effects(
        list(design.X.columns),
        fit["beta"],
        fit["covariance"],
        base_terms,
        "encoder",
        levels,
        confidence,
    )
    effect_rows.append(effects.assign(model="encoders (pooled)"))

    # within-experiment model per encoder (experiment fixed effects; RNA-side features only)
    for run, level in zip(encoders, levels, strict=True):
        frame = encoder_frame[encoder_frame["run"] == run].copy()
        frame["experiment"] = frame["rbp"].astype(str) + "|" + frame["cell_line"].astype(str)
        experiments = sorted(frame["experiment"].unique())
        within = pm.build_design(
            frame,
            continuous,
            categorical | {"experiment": (experiments, experiments[0])},
            zero_fill=zero,
        )
        fit_e = fit_with_clusters(within, confidence)
        table = fit_e["table"]
        table = table[~table["term"].str.startswith("experiment=")]
        coefficient_rows.append(table.assign(model=f"within experiment: {level}"))
        notes.append(f"within-experiment model {level}: {len(within.y):,} rows")

    # grouped cross-validation of nested feature sets (pooled encoder rows, capped)
    capped = _cap_pairs(encoder_frame, model.get("max_rows"), seed)
    full = pm.build_design(
        capped,
        [*continuous, *protein],
        categorical,
        factor=("encoder", levels),
        interactions=interactions,
        zero_fill=zero,
    )
    columns = list(full.X.columns)
    enc_cols = [c for c in columns if c.startswith("encoder=")]
    rna_cols = [c for c in columns if ":" not in c and (c in continuous or c.startswith("region="))]
    prot_cols = [c for c in columns if c in protein]
    inter_cols = [c for c in columns if ":" in c]
    sets = {
        "encoder only": enc_cols,
        "+ RNA and site features": enc_cols + rna_cols,
        "+ protein features": enc_cols + rna_cols + prot_cols,
        "+ encoder interactions": enc_cols + rna_cols + prot_cols + inter_cols,
    }
    X_full = full.X.to_numpy(float)
    best_c, penalty = pm.choose_penalty(
        X_full, full.y, full.gene, [float(c) for c in model.c_grid], folds, seed
    )
    penalty["grouping"] = "gene"
    for name, cols in sets.items():
        idx = [columns.index(c) for c in cols]
        for grouping, groups in (("gene", full.gene), ("rbp", full.rbp)):
            result = pm.grouped_cv(X_full[:, idx], full.y, groups, best_c, folds, seed)
            cv_rows.append(
                {"model": name, "grouping": grouping, "C": best_c, "terms": len(idx)} | result
            )
    l2 = pm.l2_logistic(X_full, full.y, best_c)
    coefficient_rows.append(
        pd.DataFrame(
            {"term": ["intercept", *columns], "estimate": np.r_[l2.intercept_, l2.coef_[0]]}
        ).assign(model=f"encoders (L2, C={best_c:g}, capped sample)")
    )

    # shallow trees, one per encoder
    trees, leaves = [], []
    for run, level in zip(encoders, levels, strict=True):
        sub = capped[capped["run"] == run]
        d = pm.build_design(sub, [*continuous, *protein], categorical, zero_fill=zero)
        tree = pm.shallow_tree(
            d.raw,
            d.y,
            {"gene": d.gene, "rbp": d.rbp},
            int(model.tree_depth),
            float(model.tree_min_leaf),
            folds,
            seed,
        )
        trees.append((level, tree))
        leaves.append(
            tree["leaves"].assign(
                encoder=level,
                cv_auroc_gene=tree["cv_auroc_gene"],
                cv_auroc_rbp=tree["cv_auroc_rbp"],
            )
        )

    # window-length model of the released checkpoint
    length_effects = None
    if length_frame is not None and len(length_frame):
        length_levels = [str(v) for v in sorted(length_frame["window"].astype(int).unique())]
        frame = length_frame.assign(window=length_frame["window"].astype(int).astype(str))
        length_design = pm.build_design(
            frame,
            [*continuous, *protein],
            categorical,
            factor=("window", length_levels),
            interactions=[str(c) for c in model.length_interactions],
            zero_fill=zero,
        )
        fit_l = fit_with_clusters(length_design, confidence)
        coefficient_rows.append(fit_l["table"].assign(model="window length (released)"))
        base = [c for c in length_design.X.columns if ":" not in c and not c.startswith("window=")]
        length_effects = pm.combined_effects(
            list(length_design.X.columns),
            fit_l["beta"],
            fit_l["covariance"],
            base,
            "window",
            length_levels,
            confidence,
        ).assign(model="window length (released)")
        effect_rows.append(length_effects)
        notes.append(
            f"window-length model: {len(length_design.y):,} rows, {fit_l['clipped']} variances "
            "clipped"
        )
    coefficients = pd.concat(coefficient_rows, ignore_index=True)
    effects_table = _add_q(pd.concat(effect_rows, ignore_index=True), "p", ["model"])
    return {
        "collinearity": collinear,
        "coefficients": coefficients,
        "effects": effects_table,
        "cv": pd.concat(
            [penalty.assign(model="penalty choice (all terms)"), pd.DataFrame(cv_rows)],
            ignore_index=True,
        ),
        "trees": trees,
        "tree_leaves": pd.concat(leaves, ignore_index=True),
        "notes": notes,
        "scale": design.scale,
    }


# ---------------------------------------------------------------------------------------------
# Report
# ---------------------------------------------------------------------------------------------


def forest_variables(cfg: DictConfig) -> list[str]:
    """Pair variables of the univariate figure: shared ones, the positive-minus-negative
    difference of site features and the negative-only features."""
    names = []
    for name, spec in feature_specs(cfg).items():
        level = str(spec.get("level", "site"))
        if spec.get("categories") is not None:
            names += [f"{name}={c}" for c in spec.categories]
        elif level == "shared":
            names.append(name)
        elif level == "negative":
            names.append(f"{name}_neg")
        else:
            names.append(f"{name}_diff")
    return names


def _label(cfg: DictConfig, run: str) -> str:
    return str(cfg.baseline.figures.labels.get(run, run))


def write_report(out: Path, results: dict[str, Any], cfg: DictConfig) -> Path:
    """``report.md``: the tables a reader needs, everything else in the CSVs."""
    fdr = float(cfg.baseline.fdr)
    pct = f"{float(cfg.baseline.confidence) * 100:g} %"
    lab = lambda r: _label(cfg, r)
    s8 = results["stage8_summary"]
    lines = [
        "# P5: success and failure on matched pairs (stages 8 and 10)",
        "",
        (
            f"Written by `src/failure_analysis/pairs_combine.py` (commit {git_commit()}). Population: "
            f"P2's `{cfg.baseline.subset}` sites. A pair is a positive and a negative of the same "
            "rbpkit cell (gene, region, centre base); every such pair is weighted 1 / (negatives of "
            "the cell), so each positive counts once and the weighted share of correctly ranked "
            "pairs is P2's within-cell concordance. A tie counts one half. All results are "
            "associations on these checkpoints and the eCLIP annotation, not causes."
        ),
        "",
    ]
    summaries = results["summaries"]
    lines += [
        (
            f"Pairs: {int(summaries['pairs'].sum()):,} within-cell pairs of "
            f"{int(summaries['positives'].sum()):,} positives in {len(summaries)} experiments; "
            f"{int(summaries['two_site_pairs'].sum()):,} two-site pairs. Pair sample of stage 10.2: "
            f"one random negative of each positive's cell ({len(results['sample']):,} pairs)."
        ),
        "",
        "## Stage 8: do the encoders succeed and fail on the same pairs?",
        "",
        (
            f"Means over RBPs (each RBP once) with the {pct} t interval over RBPs. The three frozen "
            "encoders share fold, head and recipe; the released model is shown as a reference."
        ),
        "",
        "### Score correlations (Spearman, within experiment)",
        "",
    ]
    corr = s8[s8["kind"] == "correlation"]
    if len(corr):
        wide = corr.assign(
            pair=lambda d: d["run_a"].map(lab) + " vs " + d["run_b"].map(lab),
            text=lambda d: [
                _ci(a, b, c) for a, b, c in zip(d["mean"], d["low"], d["high"], strict=True)
            ],
        ).pivot(index="pair", columns="statistic", values="text")
        lines += [
            (
                "`all`: margins over the experiment's sites; `positives` / `negatives`: within a "
                "class; `cell_centred`: each margin minus its cell's mean (the part that can rank a "
                "positive against its own negatives); `pair_difference`: weighted Spearman of the "
                "two runs' pair score differences."
            ),
            "",
            _markdown(wide.reset_index()),
        ]
    agree = s8[
        (s8["kind"] == "agreement")
        & s8["statistic"].isin(["observed", "expected", "kappa", "difference"])
    ]
    if len(agree):
        rows = []
        for (a, b), part in agree.groupby(["run_a", "run_b"], sort=False):
            get = part.set_index("statistic")
            row = {"runs": f"{lab(a)} vs {lab(b)}"}
            for stat in ("observed", "expected", "kappa", "difference"):
                if stat in get.index:
                    r = get.loc[stat]
                    row[stat] = _ci(r["mean"], r.get("low"), r.get("high"))
            if "kappa" in get.index:
                r = get.loc["kappa"]
                row["experiments kappa > 0 / < 0"] = (
                    f"{int(r.get('experiments_above', 0) or 0)} / {int(r.get('experiments_below', 0) or 0)}"
                )
            rows.append(row)
        lines += [
            "### Agreement on the pairs",
            "",
            (
                "`observed`: share of pairs both runs rank right or both wrong; `expected`: the same "
                "if their errors were independent at each run's accuracy in the experiment; `kappa`: "
                "chance-corrected agreement; `difference`: concordance of the first minus the "
                f"second. Experiment counts: gene-bootstrap BH q < {fdr}."
            ),
            "",
            _markdown(pd.DataFrame(rows)),
        ]
    cat = s8[s8["kind"] == "category"]
    if len(cat):
        rows = []
        for category in CATEGORIES:
            get = cat[cat["category"] == category].set_index("statistic")
            if get.empty:
                continue
            row = {"category": category}
            for stat in ("observed", "expected", "excess"):
                if stat in get.index:
                    r = get.loc[stat]
                    row[stat] = _ci(r["mean"], r.get("low"), r.get("high"))
            if "excess" in get.index:
                r = get.loc["excess"]
                row["q"] = r.get("q")
                row["experiments above / below"] = (
                    f"{int(r.get('experiments_above', 0) or 0)} / {int(r.get('experiments_below', 0) or 0)}"
                )
            rows.append(row)
        lines += [
            "### Categories of the three encoders",
            "",
            (
                "Share of pairs (weighted) per category, and the share expected if the encoders erred "
                "independently with their own accuracies in each experiment. `one_right` includes "
                "`dnabert2_only`, `one_wrong` includes `rna_native_only`."
            ),
            "",
            _markdown(pd.DataFrame(rows)),
        ]
    contrasts = results["category_contrasts"]
    if len(contrasts):
        top = int(cfg.pairs.report.top)
        lines += [
            "### Pair features by category",
            "",
            (
                "Standardised difference of each pair variable's mean between two categories (in SDs "
                f"of the variable over all pairs of the experiment); largest {top} at BH q < {fdr} "
                "per contrast (all: `category_contrasts.csv`)."
            ),
            "",
        ]
        for contrast, part in contrasts.groupby("contrast", sort=False):
            part = (
                part[part["q"] < fdr]
                .reindex(part[part["q"] < fdr]["mean"].abs().sort_values(ascending=False).index)
                .head(top)
            )
            shown = part.assign(
                smd=[
                    _ci(a, b, c)
                    for a, b, c in zip(part["mean"], part["low"], part["high"], strict=True)
                ]
            )
            lines += [f"**{contrast}**", "", _markdown(shown[["variable", "smd", "rbps", "q"]])]
    diffs = results["binned_differences"]
    if len(diffs) and "contrast_q" in diffs:
        top = int(cfg.pairs.report.top)
        sig = diffs[diffs["contrast_q"] < fdr].copy()
        sig = sig.reindex(sig["contrast"].abs().sort_values(ascending=False).index).head(top)
        sig["runs"] = sig["run_a"].map(lab) + " - " + sig["run_b"].map(lab)
        sig["difference (CI)"] = [
            _ci(a, b, c) for a, b, c in zip(sig["difference"], sig["low"], sig["high"], strict=True)
        ]
        sig["vs reference bin"] = [
            _ci(a, b, c)
            for a, b, c in zip(
                sig["contrast"], sig["contrast_low"], sig["contrast_high"], strict=True
            )
        ]
        lines += [
            "### Where the encoders differ",
            "",
            (
                "Pooled within-experiment concordance difference of two encoders per bin, and its "
                "contrast with the bin of most weight (`reference`), with RBP-bootstrap intervals; "
                f"largest {top} contrasts at BH q < {fdr} (all: `binned_differences.csv`)."
            ),
            "",
            _markdown(
                sig[
                    [
                        "runs",
                        "binned",
                        "stratum",
                        "reference",
                        "difference (CI)",
                        "vs reference bin",
                        "contrast_q",
                    ]
                ]
            ),
        ]
    uni = results["univariate_pooled"]
    if len(uni):
        runs = compared_runs(cfg)
        wide = uni.assign(
            text=[
                ("" if pd.isna(e) else f"{np.exp(e):.3f} [{np.exp(lo):.3f}, {np.exp(hi):.3f}]")
                + ("*" if pd.notna(q) and q < fdr else "")
                for e, lo, hi, q in zip(
                    uni["estimate"], uni["low"], uni["high"], uni["q"], strict=True
                )
            ]
        ).pivot(index="feature", columns="run", values="text")
        wide = wide[[r for r in runs if r in wide.columns]].rename(columns=lab)
        lines += [
            "## Stage 10.1: univariate associations with a correctly ranked pair",
            "",
            (
                "Odds ratio of a correctly ranked pair per SD of the feature (region: against "
                f"intron), each feature alone, pair sample, two-way cluster-robust (gene, RBP) {pct} "
                f"interval; `*`: BH q < {fdr} within the run. Per-experiment statistics (weighted "
                "Spearman with the pair score difference, AUC and SMD of correct vs wrong pairs) "
                "summarised over RBPs are in `univariate_summary.csv`; binned concordance in "
                "`binned.csv` and the figures."
            ),
            "",
            _markdown(wide.reset_index()),
        ]
    prot = results["protein_level"]
    if len(prot):
        part = prot[(prot["metric"] == "concordance_cell")]
        wide = part.assign(
            text=[
                ("" if pd.isna(r) else f"{r:+.2f} [{lo:+.2f}, {hi:+.2f}]")
                + ("*" if pd.notna(q) and q < fdr else "")
                for r, lo, hi, q in zip(
                    part["rho"], part["low"], part["high"], part["q"], strict=True
                )
            ]
        ).pivot(index="feature", columns="run", values="text")
        wide = wide[[r for r in compared_runs(cfg) if r in wide.columns]].rename(columns=lab)
        lines += [
            "### Protein level",
            "",
            (
                "Spearman over RBPs between P2's per-RBP within-cell concordance and protein features "
                f"(P3; each run's own training set) and the RBP's pair composition; RBP bootstrap {pct} "
                f"interval, `*`: BH q < {fdr} within run and metric (AUROC too: `protein_level.csv`)."
            ),
            "",
            _markdown(wide.reset_index()),
        ]
    mod = results["models"]
    lines += [
        "## Stage 10.2: multivariate models of a correctly ranked pair",
        "",
        (
            "Logistic regression on the pair sample, features standardised (log-odds per SD; region "
            "against intron); two-way cluster-robust (gene, RBP) intervals. The pooled model has the "
            "three encoders' rows with encoder indicators (reference DNABERT-2) and the interactions "
            "of `pairs.model.interactions`; the within-experiment models (one per encoder) add "
            "experiment fixed effects, so they use only differences within an RBP and cell line and "
            "leave the protein features out."
        ),
        "",
        *[f"- {note}" for note in mod["notes"]],
        "",
        "### Collinearity",
        "",
        _markdown(mod["collinearity"]),
        "### Effects at each encoder (pooled model)",
        "",
    ]
    eff = mod["effects"]
    enc = eff[eff["model"] == "encoders (pooled)"]
    if len(enc):
        wide = enc.assign(
            text=[
                _ci(e, lo, hi) + ("*" if q < fdr else "")
                for e, lo, hi, q in zip(
                    enc["estimate"], enc["low"], enc["high"], enc["q"], strict=True
                )
            ]
        ).pivot(index="term", columns="level", values="text")
        wide = wide[list(dict.fromkeys(enc["level"]))]
        wide = wide.reindex(list(dict.fromkeys(enc["term"])))
        lines += [
            (
                "Log-odds per SD at each encoder (main effect plus interaction; a term without an "
                "interaction has one effect for all encoders), `*`: BH q < "
                f"{fdr} over the model's effects. Coefficients of every model: "
                "`model_coefficients.csv`."
            ),
            "",
            _markdown(wide.reset_index()),
        ]
    within = mod["coefficients"][mod["coefficients"]["model"].str.startswith("within experiment")]
    if len(within):
        within = within[within["term"] != "intercept"]
        wide = within.assign(
            text=[
                _ci(e, lo, hi)
                for e, lo, hi in zip(within["estimate"], within["low"], within["high"], strict=True)
            ]
        ).pivot(index="term", columns="model", values="text")
        lines += ["### Within-experiment models", "", _markdown(wide.reset_index())]
    cv = mod["cv"]
    lines += [
        "### Grouped cross-validation",
        "",
        (
            "L2 logistic regression with the penalty chosen by out-of-fold log loss (folds grouped by "
            "gene); nested feature sets evaluated with folds grouped by gene and by RBP: AUROC of the "
            "predicted probability of a correctly ranked pair and the deviance explained out of fold."
        ),
        "",
        _markdown(
            cv[cv["model"] != "penalty choice (all terms)"][
                ["model", "grouping", "terms", "auroc", "deviance_explained"]
            ]
        ),
        "### Shallow trees",
        "",
    ]
    lines += [
        (
            "Depth-limited trees on the raw features (exploratory). `weights`: weighted mass of "
            "wrongly / correctly ranked pairs in the leaf (a tie counts half each). Protein "
            "features are constant within an RBP: with folds by gene the same RBPs are in training "
            "and test, so only the AUROC with folds by RBP shows whether a split carries to other "
            "RBPs."
        ),
        "",
    ]
    for level, tree in mod["trees"]:
        lines += [
            (
                f"**{level}** (out-of-fold AUROC, folds by gene: {tree['cv_auroc_gene']:.3f}; by RBP: "
                f"{tree['cv_auroc_rbp']:.3f})"
            ),
            "",
            "```",
            tree["rules"].rstrip(),
            "```",
            "",
        ]
    lw = eff[eff["model"] == "window length (released)"]
    if len(lw):
        wide = lw.assign(
            text=[
                _ci(e, lo, hi) + ("*" if q < fdr else "")
                for e, lo, hi, q in zip(lw["estimate"], lw["low"], lw["high"], lw["q"], strict=True)
            ]
        ).pivot(index="term", columns="level", values="text")
        wide = wide[list(dict.fromkeys(lw["level"]))]
        wide = wide.reindex(list(dict.fromkeys(lw["term"])))
        lines += [
            "### Window length (released model)",
            "",
            (
                "Log-odds per SD at each window length in nt (features at the run's own length; "
                f"main effect plus interaction), `*`: BH q < {fdr} over the model's effects."
            ),
            "",
            _markdown(wide.reset_index()),
        ]
    lines += [
        "## Reading these results",
        "",
        (
            "- The outcome is agreement with the eCLIP annotation: an annotated negative is not a "
            "confirmed non-binding site."
        ),
        (
            "- Each arm is one trained checkpoint; encoder differences include epoch choice and "
            "run-to-run variance."
        ),
        (
            "- Pair variables computed from the labels' construction (crosslink distances, "
            "`site_exonic_any`) can act as label proxies; they describe the annotation, not what a "
            "model saw."
        ),
        (
            "- Features are entangled (length, region, repeats, GC): coefficients are conditional on "
            "the other terms and on the chosen set; the collinearity table shows the strongest "
            "dependencies."
        ),
        "- Feature importance and tree splits are exploratory, not causal.",
        "",
    ]
    path = out / "report.md"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


# ---------------------------------------------------------------------------------------------
# Entry
# ---------------------------------------------------------------------------------------------


def combine_pairs(cfg: DictConfig) -> Path:
    """Write every P5 table, figure and the report (module docstring)."""
    from src.failure_analysis import figures as fg

    out = pairs_dir(cfg)
    model = cfg.pairs.model
    needed = list(
        dict.fromkeys(
            [
                *model.continuous,
                "region",
                "repeat_fraction_diff",
                "gc_diff",
                "motif_site_max_pos",
                "motif_site_max_diff",
            ]
        )
    )
    loaded = load_results(cfg, sample_columns=needed)
    experiments = stage8_experiments(loaded["stage8"], loaded["replicates"], cfg)
    results: dict[str, Any] = {
        "summaries": loaded["summaries"],
        "sample": loaded["sample"],
        "stage8_experiments": experiments,
        "stage8_summary": stage8_summary(experiments, cfg),
        "category_contrasts": category_contrasts(loaded["category_features"], cfg),
        "univariate_summary": univariate_summary(loaded["univariate"], cfg),
    }
    results["binned"], results["binned_differences"] = binned_pooled(loaded["binned"], cfg)
    proteins = protein_columns(cfg, loaded["sample_features"])
    labels = dict(cfg.baseline.figures.labels)
    encoders = encoder_runs(cfg)
    s8 = stage8_runs(cfg)
    encoder_frame = model_frame(
        cfg,
        loaded["sample"],
        loaded["sample_features"],
        proteins,
        encoders,
        {r: labels.get(r, r) for r in encoders},
        "encoder",
    )
    reference_frames = {
        r: model_frame(
            cfg,
            loaded["sample"],
            loaded["sample_features"],
            proteins,
            [r],
            {r: labels.get(r, r)},
            "encoder",
        )
        for r in s8["reference"]
    }
    length_runs = [str(r) for r in cfg.pairs.get("lengths") or []]
    length_frame = (
        model_frame(
            cfg,
            loaded["sample"],
            loaded["sample_features"],
            proteins,
            length_runs,
            {r: str(feature_key(cfg, r)[1]) for r in length_runs},
            "window",
        )
        if length_runs
        else None
    )
    frames = {r: encoder_frame[encoder_frame["run"] == r] for r in encoders} | reference_frames
    results["univariate_pooled"] = univariate_pooled(frames, cfg)
    results["protein_level"] = protein_level(
        cfg, pd.concat([encoder_frame, *reference_frames.values()], ignore_index=True)
    )
    results["models"] = fit_models(cfg, encoder_frame, length_frame)

    tables = {
        "stage8_experiments": results["stage8_experiments"],
        "stage8_summary": results["stage8_summary"],
        "category_features": loaded["category_features"],
        "category_contrasts": results["category_contrasts"],
        "univariate_summary": results["univariate_summary"],
        "univariate_pooled": results["univariate_pooled"],
        "binned": results["binned"],
        "binned_differences": results["binned_differences"],
        "protein_level": results["protein_level"],
        "model_collinearity": results["models"]["collinearity"],
        "model_coefficients": results["models"]["coefficients"],
        "model_effects": results["models"]["effects"],
        "model_cv": results["models"]["cv"],
        "model_scale": results["models"]["scale"],
        "tree_leaves": results["models"]["tree_leaves"],
        "experiments": loaded["summaries"].drop(columns=["shared_mismatches"], errors="ignore"),
    }
    for name, table in tables.items():
        table.to_csv(out / f"{name}.csv", index=False)
    (out / "tree_rules.txt").write_text(
        "\n\n".join(
            f"{level} (out-of-fold AUROC, folds by gene {t['cv_auroc_gene']:.3f}, "
            f"by RBP {t['cv_auroc_rbp']:.3f})\n{t['rules']}"
            for level, t in results["models"]["trees"]
        )
        + "\n",
        encoding="utf-8",
    )
    mismatches: dict[str, int] = {}
    for item in loaded["summaries"].get("shared_mismatches", []):
        for k, v in (item or {}).items():
            mismatches[k] = mismatches.get(k, 0) + int(v)
    figures_dir = out / "figures"
    runs = compared_runs(cfg)
    colors = fg.run_colors(runs, s8["reference"])
    confidence = float(cfg.baseline.confidence)
    fg.agreement_matrix(results["stage8_summary"], runs, labels, figures_dir, "agreement")
    fg.category_bars(
        results["stage8_summary"], list(CATEGORIES), figures_dir, "categories", confidence
    )
    uni = results["univariate_summary"]
    uni = uni[uni["feature"].isin(forest_variables(cfg))].assign(
        null=lambda d: d["statistic"].map(UNIVARIATE)
    )
    fg.continuous_forest(
        uni,
        ["spearman", "smd"],
        runs,
        labels,
        colors,
        figures_dir,
        "univariate",
        {
            "spearman": "Spearman with the pair score difference",
            "smd": "SMD, correct - wrong pairs",
        },
        confidence,
    )
    fg.binned_lines(results["binned"], runs, labels, colors, figures_dir, "binned", confidence)
    fg.effect_forest(results["models"]["effects"], figures_dir, "model_effects", confidence)
    fg.tree_panels(results["models"]["trees"], figures_dir, "trees")
    write_report(out, results, cfg)
    meta = {
        "commit": git_commit(),
        "pairs": int(loaded["summaries"]["pairs"].sum()),
        "sample_pairs": len(loaded["sample"]),
        "shared_mismatches": mismatches,
        "notes": results["models"]["notes"],
    }
    (out / "metadata.json").write_text(json.dumps(meta, indent=1) + "\n", encoding="utf-8")
    log.info("P5 combine written to %s", out)
    return out
