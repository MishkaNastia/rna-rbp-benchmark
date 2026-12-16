"""Class-specific errors by site feature, for the features of the later stages (P3, P4).

Stage-1 features are analysed in P2 (:data:`appendix.failure_analysis.baseline.FEATURES`). This module
does the same for features computed later, per site and run (a run sees the features of its own
training set and window length), with the same population, gene weights and statistics:

- **Strata** (``features.categorical``): every feature is cut into strata; per experiment, run
  and stratum, :func:`appendix.failure_analysis.baseline.stratum_metrics` gives TPR, TNR, the
  fraction predicted positive, AUROC, within-cell concordance and class means with gene
  bootstrap replicates. The combine step summarises them over RBPs exactly as P2
  (:func:`appendix.failure_analysis.baseline_combine.strata_summary`).
- **Continuous** (``features.continuous``): per experiment and run, threshold-free associations
  within each annotated class (Spearman correlation of the feature with the margin among
  positives and among negatives), the separation of the outcome groups by the feature
  (probability that a random true positive has a larger value than a random false negative,
  and likewise TN vs FP, TP vs FP, TN vs FN) and the feature's own separation of the classes
  (``label_auc``: a feature that differs between annotated positives and negatives can act as a
  shortcut). The combine step averages each over RBPs (each RBP once) with a t interval and a
  Wilcoxon test against the null (0 or 0.5), BH within the statistic.

Feature values come from providers (:data:`PROVIDERS`): functions of the config and RBP that
return, for a run, a frame indexed by ``site_id``.
"""

from __future__ import annotations

import hashlib
import json
import logging
import warnings
from collections.abc import Callable
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from omegaconf import DictConfig, OmegaConf
from scipy import stats

from appendix.failure_analysis.baseline import (
    STRATUM_METRICS,
    Experiment,
    baseline_rbps,
    build_strata,
    code_fingerprint,
    gene_universe,
    gene_weights,
    input_fingerprint,
    load_experiments,
    run_ids,
    run_lengths,
    strata_resamples,
    stratum_metrics,
    weights_fingerprint,
)
from appendix.failure_analysis.unify import runs as unify_runs

log = logging.getLogger(__name__)

#: Statistics of a continuous feature per experiment and run, with their null value.
CONTINUOUS_STATS = {
    "rho_pos": 0.0,
    "rho_neg": 0.0,
    "auc_tp_fn": 0.5,
    "auc_tn_fp": 0.5,
    "auc_tp_fp": 0.5,
    "auc_tn_fn": 0.5,
    "label_auc": 0.5,
}

Provider = Callable[[DictConfig, str], Callable[[str], pd.DataFrame]]


class FeatureError(RuntimeError):
    """A feature table is missing or does not cover the population."""


# ---------------------------------------------------------------------------------------------
# Providers
# ---------------------------------------------------------------------------------------------


def run_arms(cfg: DictConfig) -> dict[str, str]:
    """Arm of every run id."""
    return {run.id: run.arm for run in unify_runs(cfg)}


def similarity_provider(cfg: DictConfig, rbp: str) -> Callable[[str], pd.DataFrame]:
    """Similarity features (P3) of one RBP's sites, for a run: its training set and window.

    Columns: ``rna_window_<feature>``, ``rna_context_<feature>`` and ``rna_gene_<feature>`` of
    :data:`appendix.failure_analysis.similarity_sites.SITE_FEATURES`.
    """
    from appendix.failure_analysis.similarity_sites import sites_file
    from appendix.failure_analysis.training import arm_training

    table = pd.read_parquet(sites_file(cfg, rbp))
    by_arm, arms, lengths = arm_training(cfg), run_arms(cfg), run_lengths(cfg)
    cache: dict[tuple[str, int], pd.DataFrame] = {}

    def frame(run: str) -> pd.DataFrame:
        key = (by_arm[arms[run]], lengths[run])
        if key not in cache:
            part = table[table["training"] == key[0]]
            pieces = []
            for level, prefix in (
                (f"window_{key[1]}", "rna_window"),
                ("context", "rna_context"),
                ("gene", "rna_gene"),
            ):
                sub = part[part["level"] == level].set_index("site_id")
                if sub.empty:
                    raise FeatureError(f"{rbp}: no similarity rows for {key[0]} {level}")
                sub = sub.drop(columns=["training", "level", "start", "end"])
                familiar = sub["familiar"].astype(bool)
                # unfamiliar RNA / familiar RNA without a pair with a familiar protein / the
                # classes of such pairs; and the classes of the closest familiar RNA's pairs
                sub["pair_class"] = np.where(familiar, sub["joint"].astype(str), "unfamiliar")
                sub["rna_class"] = np.where(
                    familiar, sub["closest_class"].astype(str), "unfamiliar"
                )
                pieces.append(sub.add_prefix(f"{prefix}_"))
            cache[key] = pd.concat(pieces, axis=1)
        return cache[key]

    return frame


def site_provider(cfg: DictConfig, rbp: str) -> Callable[[str], pd.DataFrame]:
    """Per-site features (P4) of one RBP's sites, for a run: its window length.

    Columns: those of :func:`appendix.failure_analysis.site_features.rbp_features`, with the
    composition score of the run's own training set as ``composition_training`` (the scores of
    the other training sets dropped), ``crosses_region`` (the window overlaps two or more region
    classes) and from the stage-1 sites ``region``, ``centre_base`` and ``gene_type``
    (:data:`GENE_TYPES`, else ``other``). The motif columns of an RBP without a known motif
    are NaN.
    """
    from appendix.failure_analysis.baseline import unify_tables
    from appendix.failure_analysis.site_features import MOTIF_COLUMNS, site_features_file
    from appendix.failure_analysis.training import arm_training

    table = pd.read_parquet(site_features_file(cfg, rbp))
    for column in MOTIF_COLUMNS:  # an RBP without a known motif: missing, not zero
        if column not in table:
            table[column] = np.nan
    sites = pd.read_parquet(
        unify_tables(cfg)["sites"],
        columns=["site_id", "region_col", "gene_type", "centre_base"],
        filters=[("RBP", "==", rbp)],
    ).set_index("site_id")
    gene_type = sites.pop("gene_type").astype(str)
    sites["gene_type"] = np.where(gene_type.isin(GENE_TYPES), gene_type, "other")
    sites["region"] = sites.pop("region_col").astype(str)
    by_arm, arms, lengths = arm_training(cfg), run_arms(cfg), run_lengths(cfg)
    cache: dict[tuple[str, int], pd.DataFrame] = {}

    def frame(run: str) -> pd.DataFrame:
        key = (by_arm[arms[run]], lengths[run])
        if key not in cache:
            sub = table[table["length"] == key[1]].set_index("site_id")
            if sub.empty:
                raise FeatureError(f"{rbp}: no site features at {key[1]} nt")
            own = f"composition_{key[0]}"
            if own not in sub.columns:
                raise FeatureError(f"{rbp}: no composition score for {key[0]}")
            other = [c for c in sub.columns if c.startswith("composition_") and c != own]
            sub = sub.drop(columns=["length", *other]).rename(columns={own: "composition_training"})
            sub["crosses_region"] = sub["window_regions"] >= 2
            cache[key] = sub.join(sites, how="left")
        return cache[key]

    return frame


#: Gene types kept apart by the site provider (the others are ``other``).
GENE_TYPES = ("protein_coding", "lncRNA")

#: Feature providers by name.
PROVIDERS: dict[str, Provider] = {"similarity": similarity_provider, "site": site_provider}


# ---------------------------------------------------------------------------------------------
# Strata and statistics
# ---------------------------------------------------------------------------------------------


def feature_codes(values: pd.Series, spec: DictConfig) -> tuple[np.ndarray, list[str]]:
    """Stratum codes (-1: missing) and labels of one feature (``features.categorical.<name>``).

    ``spec.bins``: upper bounds (inclusive) of numeric bins, the last bin open; ``spec.zero``:
    put exact zeros in a stratum of their own (``"0"``) before the bins. ``spec.categories``:
    the values in stratum order, each its own stratum (others: -1). Booleans without either
    become ``no`` / ``yes``.
    """
    if spec.get("categories") is not None:
        categories = [str(c) for c in spec.categories]
        mapping = {c: k for k, c in enumerate(categories)}
        codes = values.astype(str).map(mapping).fillna(-1).astype(np.int64).to_numpy()
        return codes, categories
    if spec.get("bins") is None:
        flag = values.astype("boolean")
        codes = np.where(flag.isna(), -1, flag.fillna(False).astype(int)).astype(np.int64)
        return codes, ["no", "yes"]
    x = values.astype(float).to_numpy()
    bounds = [float(b) for b in spec.bins]
    labels = []
    lower = None
    for b in bounds:
        labels.append(f"<={b:g}" if lower is None else f"{lower:g}-{b:g}")
        lower = b
    labels.append(f">{bounds[-1]:g}")
    codes = np.searchsorted(np.asarray(bounds), x, side="left").astype(np.int64)
    if spec.get("zero", False):
        codes = np.where(x == 0, 0, codes + 1)
        labels = ["0", *[lab.replace(f"<={bounds[0]:g}", f"0-{bounds[0]:g}") for lab in labels]]
    codes = np.where(np.isnan(x), -1, codes)
    return codes, labels


def cross_codes(parts: list[tuple[np.ndarray, list[str]]]) -> tuple[np.ndarray, list[str]]:
    """Strata of the combinations of several features (``features.categorical.<name>.cross``).

    The codes of the parts are combined in order (the last varies fastest); a site missing in
    any part is missing (-1). Labels are the parts' labels joined by `` | ``.
    """
    codes = np.zeros(len(parts[0][0]), np.int64)
    missing = np.zeros(len(codes), bool)
    labels = [""]
    for part_codes, part_labels in parts:
        missing |= part_codes < 0
        codes = codes * len(part_labels) + np.maximum(part_codes, 0)
        labels = [f"{a} | {b}" if a else b for a in labels for b in part_labels]
    return np.where(missing, -1, codes), labels


def subset_keep(values: pd.Series, label: np.ndarray, spec: DictConfig) -> np.ndarray:
    """Sites kept in one exclusion subset (``features.subsets.<name>``).

    Sites of class ``spec.label`` are dropped where the value is above ``spec.above`` or below
    ``spec.below`` (either or both); missing values are kept (unknown, not excluded).
    """
    x = values.astype(float).to_numpy()
    drop = np.zeros(len(x), bool)
    with np.errstate(invalid="ignore"):
        if spec.get("above") is not None:
            drop |= x > float(spec.above)
        if spec.get("below") is not None:
            drop |= x < float(spec.below)
    return ~(drop & (label == int(spec.label)))


def subset_stats(
    margin: np.ndarray, label: np.ndarray, keep: np.ndarray, min_sites: int
) -> dict[str, float]:
    """AUROC of all sites and of the kept sites, with the Mann-Whitney sums for pooling."""
    pos, neg = label == 1, label == 0
    out: dict[str, float] = {
        "n_pos": int(pos.sum()),
        "n_neg": int(neg.sum()),
        "kept_pos": int((pos & keep).sum()),
        "kept_neg": int((neg & keep).sum()),
    }
    for name, mask in (("all", np.ones(len(label), bool)), ("kept", keep)):
        p, n = margin[pos & mask], margin[neg & mask]
        auc = _auc(p, n)
        out[f"u_{name}"] = auc * len(p) * len(n) if np.isfinite(auc) else 0.0
        out[f"pairs_{name}"] = float(len(p) * len(n))
        out[f"auroc_{name}"] = auc if len(p) >= min_sites and len(n) >= min_sites else np.nan
    out["delta_auroc"] = out["auroc_kept"] - out["auroc_all"]
    return out


def _auc(x: np.ndarray, y: np.ndarray) -> float:
    """P(X > Y) + P(X = Y) / 2 for samples ``x``, ``y`` (NaN if either is empty)."""
    if len(x) == 0 or len(y) == 0:
        return np.nan
    u = stats.mannwhitneyu(x, y, alternative="two-sided", method="asymptotic").statistic
    return float(u) / (len(x) * len(y))


def _spearman(x: np.ndarray, y: np.ndarray) -> float:
    if len(x) < 3 or np.ptp(x) == 0 or np.ptp(y) == 0:
        return np.nan
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return float(stats.spearmanr(x, y).statistic)


def continuous_stats(
    values: np.ndarray,
    margin: np.ndarray,
    label: np.ndarray,
    prediction: np.ndarray,
    min_sites: int,
) -> dict[str, float]:
    """:data:`CONTINUOUS_STATS`, group sizes and group means of one feature (NaN values left out).

    A statistic needs ``min_sites`` sites in each group it compares.
    """
    ok = np.isfinite(values)
    v, s, y, hit = values[ok], margin[ok], label[ok] == 1, prediction[ok] == 1
    groups = {"tp": y & hit, "fn": y & ~hit, "tn": ~y & ~hit, "fp": ~y & hit}
    out: dict[str, float] = {f"n_{g}": int(mask.sum()) for g, mask in groups.items()}
    out |= {
        f"mean_{g}": float(v[mask].mean()) if mask.any() else np.nan for g, mask in groups.items()
    }
    out["n_missing"] = int((~ok).sum())
    enough = {g: mask.sum() >= min_sites for g, mask in groups.items()}
    out["rho_pos"] = _spearman(v[y], s[y]) if y.sum() >= min_sites else np.nan
    out["rho_neg"] = _spearman(v[~y], s[~y]) if (~y).sum() >= min_sites else np.nan
    for a, b in (("tp", "fn"), ("tn", "fp"), ("tp", "fp"), ("tn", "fn")):
        out[f"auc_{a}_{b}"] = (
            _auc(v[groups[a]], v[groups[b]]) if enough[a] and enough[b] else np.nan
        )
    out["label_auc"] = (
        _auc(v[y], v[~y]) if y.sum() >= min_sites and (~y).sum() >= min_sites else np.nan
    )
    return out


# ---------------------------------------------------------------------------------------------
# One RBP
# ---------------------------------------------------------------------------------------------


def features_dir(cfg: DictConfig) -> Path:
    """``<paths.failure_analysis_dir>/features``."""
    return Path(cfg.paths.failure_analysis_dir) / "features"


def rbp_dir(cfg: DictConfig, rbp: str) -> Path:
    """Folder of one RBP's feature results."""
    return features_dir(cfg) / "rbps" / rbp


def feature_settings(cfg: DictConfig) -> dict[str, Any]:
    """Settings that decide the per-RBP results (compared on resume)."""
    f = cfg.features
    return {
        "categorical": OmegaConf.to_container(f.categorical, resolve=True),
        "continuous": OmegaConf.to_container(f.continuous, resolve=True),
        "subsets": OmegaConf.to_container(f.get("subsets") or {}, resolve=True),
        "min_sites": int(f.min_sites),
        "strata": OmegaConf.to_container(cfg.baseline.strata, resolve=True),
        "subset": str(cfg.baseline.subset),
        "resamples": int(cfg.baseline.resamples),
        "seed": int(cfg.baseline.seed),
        "threshold": float(cfg.baseline.threshold),
        "code": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }


def provider_inputs(cfg: DictConfig, rbp: str, providers: set[str]) -> list[list[Any]]:
    """Path, size and modification time of each provider's input of the RBP."""
    from appendix.failure_analysis.similarity_sites import sites_file
    from appendix.failure_analysis.site_features import site_features_file

    paths = {"similarity": sites_file(cfg, rbp), "site": site_features_file(cfg, rbp)}
    extra = cfg.features.get("provider_files") or {}
    rows = []
    for name in sorted(providers):
        path = Path(paths[name]) if name in paths else Path(str(extra[name]).format(rbp=rbp))
        if not path.exists():
            raise FeatureError(f"{rbp}: input of provider {name} missing: {path}")
        stat = path.stat()
        rows.append([name, str(path), stat.st_size, stat.st_mtime_ns])
    return rows


def analyse_rbp(
    cfg: DictConfig, rbp: str, weights: np.ndarray, universe: np.ndarray
) -> dict[str, Any]:
    """Strata rows and replicates and continuous rows of every experiment and run of one RBP."""
    f, b = cfg.features, cfg.baseline
    categorical = {str(k): v for k, v in f.categorical.items()}
    continuous = {str(k): v for k, v in f.continuous.items()}
    subsets = {str(k): v for k, v in (f.get("subsets") or {}).items()}
    frames = {name: PROVIDERS[name](cfg, rbp) for name in feature_providers(cfg)}
    experiments = load_experiments(cfg, rbp, universe)
    min_sites, min_genes = int(b.strata.min_sites), int(b.strata.get("min_genes", 1))
    strata_rows, strata_values, continuous_rows, subset_rows = [], [], [], []
    for experiment in experiments:
        strata_rows_e, values_e, cont_e, subsets_e = analyse_experiment_features(
            experiment,
            frames,
            categorical,
            continuous,
            subsets,
            weights,
            cfg,
            min_sites,
            min_genes,
            int(f.min_sites),
        )
        strata_rows += strata_rows_e
        strata_values += values_e
        continuous_rows += cont_e
        subset_rows += subsets_e
    return {
        "strata": pd.DataFrame(strata_rows),
        "strata_replicates": np.stack(strata_values)
        if strata_values
        else np.zeros((0, len(STRATUM_METRICS), 0), np.float32),
        "continuous": pd.DataFrame(continuous_rows),
        "subsets": pd.DataFrame(subset_rows),
    }


def feature_providers(cfg: DictConfig) -> set[str]:
    """Providers the configured features and subsets read (cross features read none)."""
    f = cfg.features
    specs = [*f.categorical.values(), *f.continuous.values(), *(f.get("subsets") or {}).values()]
    return {str(v.provider) for v in specs if v.get("provider") is not None}


def analyse_experiment_features(
    experiment: Experiment,
    frames: dict[str, Callable[[str], pd.DataFrame]],
    categorical: dict[str, DictConfig],
    continuous: dict[str, DictConfig],
    subsets: dict[str, DictConfig],
    weights: np.ndarray,
    cfg: DictConfig,
    min_sites: int,
    min_genes: int,
    feature_min_sites: int | None = None,
) -> tuple[list[dict[str, Any]], list[np.ndarray], list[dict[str, Any]], list[dict[str, Any]]]:
    """Strata, continuous and exclusion-subset results of one experiment, for every run.

    ``min_sites`` and ``min_genes`` (``baseline.strata``) gate the per-experiment stratum
    metrics; ``feature_min_sites`` (``features.min_sites``; default ``min_sites``) the
    continuous statistics and the exclusion subsets.
    """
    feature_min = min_sites if feature_min_sites is None else int(feature_min_sites)
    b = cfg.baseline
    genes, local_gene = np.unique(experiment.gene, return_inverse=True)
    block = np.vstack([np.ones((1, len(genes))), weights[: strata_resamples(cfg), genes]])
    strata = build_strata(experiment, local_gene)
    label = experiment.sites["label"].to_numpy()
    ids = experiment.sites["site_id"]
    rows, values_out, cont_rows, subset_rows = [], [], [], []
    for run in experiment.margin:
        margin = experiment.margin[run]
        probability = experiment.probability[run]
        prediction = experiment.prediction[run]
        if float(b.threshold) != 0.0:
            prediction = (margin >= float(b.threshold)).astype(np.int8)
        key = {"run": run, "rbp": experiment.rbp, "cell_line": experiment.cell_line}
        tables = {}
        for name, frame in frames.items():
            table = frame(run).reindex(ids)
            tables[name] = table
        coded = {
            feature: feature_codes(tables[str(spec.provider)][str(spec.column)], spec)
            for feature, spec in categorical.items()
            if spec.get("cross") is None
        }
        for feature, spec in categorical.items():
            if spec.get("cross") is not None:
                coded[feature] = cross_codes([coded[str(part)] for part in spec.cross])
        for feature in categorical:
            codes, labels = coded[feature]
            counts, values = stratum_metrics(
                margin,
                probability,
                prediction,
                label,
                codes,
                len(labels),
                block,
                local_gene,
                strata,
                min_sites,
                min_genes,
            )
            for k, stratum in enumerate(labels):
                here = codes == k
                pos_k, neg_k = here & (label == 1), here & (label == 0)
                rows.append(
                    key
                    | {
                        "feature": feature,
                        "stratum": stratum,
                        "order": k,
                        "n_genes": int(np.unique(local_gene[here]).size),
                        "n_pos": int(counts[k, 0]),
                        "n_neg": int(counts[k, 1]),
                        "tp": int(counts[k, 2]),
                        "fn": int(counts[k, 3]),
                        "tn": int(counts[k, 4]),
                        "fp": int(counts[k, 5]),
                        "missing": int((codes < 0).sum()),
                        # Mann-Whitney AUROC without the minimum (pooled over experiments in
                        # the combine step: pairs within experiments only)
                        "auroc_raw": _auc(margin[pos_k], margin[neg_k]),
                    }
                    | {name: float(values[k, j, 0]) for j, name in enumerate(STRATUM_METRICS)}
                )
                values_out.append(values[k, :, 1:].astype(np.float32))
        for feature, spec in continuous.items():
            column = tables[str(spec.provider)][str(spec.column)].astype(float).to_numpy()
            if spec.get("transform") == "log1p":
                column = np.log1p(np.maximum(column, 0))
            cont_rows.append(
                key
                | {"feature": feature}
                | continuous_stats(column, margin, label, prediction, feature_min)
            )
        for name, spec in subsets.items():
            keep = subset_keep(tables[str(spec.provider)][str(spec.column)], label, spec)
            subset_rows.append(
                key | {"subset": name} | subset_stats(margin, label, keep, feature_min)
            )
    return rows, values_out, cont_rows, subset_rows


def rbp_settings(cfg: DictConfig, rbp: str, weights_hash: str) -> dict[str, Any]:
    """Everything one RBP's results depend on: :func:`feature_settings`, the provider files,
    the RBP's stage-1 tables, P2's code (``baseline.code_fingerprint``) and the gene weights.

    Compared on resume (a difference recomputes the RBP) and by the combine step (a difference
    stops it).
    """
    return feature_settings(cfg) | {
        "inputs": provider_inputs(cfg, rbp, feature_providers(cfg)),
        "stage1": input_fingerprint(cfg, rbp),
        "baseline_code": code_fingerprint(),
        "weights": weights_hash,
    }


def features_rbp(cfg: DictConfig, rbp: str, overwrite: bool = False) -> Path:
    """Write one RBP's ``strata.parquet``, ``strata_replicates.npz``, ``continuous.parquet``.

    Skipped if ``settings.json`` holds the same :func:`rbp_settings`, unless ``overwrite``.
    """
    out = rbp_dir(cfg, rbp)
    universe = gene_universe(cfg)
    weights = gene_weights(cfg, len(universe))
    settings = rbp_settings(cfg, rbp, weights_fingerprint(universe, weights))
    marker = out / "settings.json"
    if (
        marker.is_file()
        and not overwrite
        and json.loads(marker.read_text()) == json.loads(json.dumps(settings))
    ):
        return out
    result = analyse_rbp(cfg, rbp, weights, universe)
    out.mkdir(parents=True, exist_ok=True)
    result["strata"].to_parquet(out / "strata.parquet", index=False)
    np.savez_compressed(out / "strata_replicates.npz", values=result["strata_replicates"])
    result["continuous"].to_parquet(out / "continuous.parquet", index=False)
    result["subsets"].to_parquet(out / "subsets.parquet", index=False)
    marker.write_text(json.dumps(settings, indent=1) + "\n")
    return out


# ---------------------------------------------------------------------------------------------
# Combine
# ---------------------------------------------------------------------------------------------


def continuous_summary(table: pd.DataFrame, cfg: DictConfig) -> pd.DataFrame:
    """Mean over RBPs (each RBP once) of every continuous statistic, per run and feature.

    t interval over RBPs and Wilcoxon test against the statistic's null (both need
    ``baseline.min_rbps`` RBPs), BH q within the statistic over runs and features.
    """
    confidence, min_rbps = float(cfg.baseline.confidence), int(cfg.baseline.min_rbps)
    rows = []
    for (run, feature), part in table.groupby(["run", "feature"], sort=False):
        for stat, null in CONTINUOUS_STATS.items():
            per_rbp = part.groupby("rbp")[stat].mean().dropna()
            n = len(per_rbp)
            row = {"run": run, "feature": feature, "statistic": stat, "null": null, "rbps": n}
            if n:
                mean = float(per_rbp.mean())
                row |= {"mean": mean, "median": float(per_rbp.median())}
                if n >= max(min_rbps, 2):
                    half = (
                        stats.t.ppf(0.5 + confidence / 2, n - 1) * per_rbp.std(ddof=1) / np.sqrt(n)
                    )
                    centred = per_rbp.to_numpy() - null
                    row |= {
                        "low": mean - half,
                        "high": mean + half,
                        "wilcoxon_p": float(stats.wilcoxon(centred).pvalue)
                        if (centred != 0).any()
                        else np.nan,
                        "rbps_above": int((centred > 0).sum()),
                    }
            rows.append(row)
    out = pd.DataFrame(rows)
    if "wilcoxon_p" in out:
        from appendix.failure_analysis import metrics as m

        out["q"] = np.nan
        for _, part in out.groupby("statistic"):
            out.loc[part.index, "q"] = m.bh_qvalues(part["wilcoxon_p"].to_numpy(float))
    return out


def load_rbp_results(cfg: DictConfig) -> dict[str, Any]:
    """Every RBP's results, concatenated (``row``: the strata row's replicate index).

    Raises
    ------
    FeatureError
        If an RBP is missing or its ``settings.json`` differs from the current
        :func:`rbp_settings` (other settings, code, inputs or gene weights): rerun the rbps step.
    """
    universe = gene_universe(cfg)
    weights_hash = weights_fingerprint(universe, gene_weights(cfg, len(universe)))
    stale = []
    for rbp in baseline_rbps(cfg):
        marker = rbp_dir(cfg, rbp) / "settings.json"
        if not marker.is_file():
            raise FeatureError(f"{rbp}: features not computed ({marker.parent})")
        wanted = json.loads(json.dumps(rbp_settings(cfg, rbp, weights_hash)))
        if json.loads(marker.read_text()) != wanted:
            stale.append(rbp)
    if stale:
        raise FeatureError(
            f"{len(stale)} RBPs were computed with other settings, code, inputs or gene weights "
            f"(e.g. {', '.join(stale[:5])}): rerun the rbps step"
        )
    strata, replicates, continuous, subsets = [], [], [], []
    offset = 0
    for rbp in baseline_rbps(cfg):
        out = rbp_dir(cfg, rbp)
        s = pd.read_parquet(out / "strata.parquet")
        r = np.load(out / "strata_replicates.npz")["values"]
        if len(s) != len(r):
            raise FeatureError(f"{rbp}: strata rows and replicates differ")
        s["row"] = np.arange(offset, offset + len(s))
        offset += len(s)
        strata.append(s)
        replicates.append(r)
        continuous.append(pd.read_parquet(out / "continuous.parquet"))
        if (out / "subsets.parquet").is_file():
            subsets.append(pd.read_parquet(out / "subsets.parquet"))
    return {
        "strata": pd.concat(strata, ignore_index=True),
        "replicates": np.concatenate(replicates) if replicates else np.zeros((0, 0, 0)),
        "continuous": pd.concat(continuous, ignore_index=True),
        "subsets": pd.concat(subsets, ignore_index=True) if subsets else pd.DataFrame(),
    }


def features(cfg: DictConfig) -> Path:
    """Run ``features.step``: ``rbps`` (one RBP with ``rbp_index``, else all), ``combine`` or ``all``."""
    f = cfg.features
    step = str(f.step)
    if step not in ("all", "rbps", "combine"):
        raise ValueError(f"features.step={step}: use all, rbps or combine")
    if step in ("all", "rbps"):
        names = baseline_rbps(cfg)
        if f.rbp_index is not None:
            if step == "all":
                raise ValueError("features.rbp_index needs features.step=rbps")
            if not 0 <= int(f.rbp_index) < len(names):
                raise IndexError(f"features.rbp_index={f.rbp_index}: {len(names)} RBPs")
            return features_rbp(cfg, names[int(f.rbp_index)], bool(f.overwrite))
        for rbp in names:
            features_rbp(cfg, rbp, bool(f.overwrite))
    if step in ("all", "combine"):
        from appendix.failure_analysis.features_combine import combine_features

        return combine_features(cfg)
    return features_dir(cfg) / "rbps"


def check_runs(cfg: DictConfig) -> list[str]:
    """The analysed runs (those of ``baseline.subset``)."""
    return run_ids(cfg)
