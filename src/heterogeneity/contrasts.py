"""Tertile contrasts for every continuous explanatory variable.

Each hypothesis gets a baseline AUROC, a comparison AUROC and a difference with an interval,
alongside - never instead of - the continuous Spearman association of the RBP-level stage: a
contrast is readable, a correlation uses every RBP.
"""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path

import numpy as np
import pandas as pd
from omegaconf import DictConfig

from src.heterogeneity import statlib

#: Columns a contrast reports sample sizes from, besides the variable and the outcome.
SIZE_COLUMNS = ["n_sites", "n_pos", "n_genes", "rbp"]


def tertile_contrast(
    frame: pd.DataFrame,
    feature: str,
    n_boot: int,
    rng: np.random.Generator,
    min_units: int,
    ci_percentiles: Sequence[float],
    bins: int,
    labels: Sequence[str],
    min_rbps: int,
    min_values: int,
) -> dict[str, object] | None:
    """Difference in AUROC between the top and the bottom bin of ``feature``.

    Parameters
    ----------
    frame : pandas.DataFrame
        One row per RBP, holding ``feature``, ``auroc`` and the size columns.
    feature : str
        Variable to bin.
    n_boot : int
        Bootstrap and permutation replicates of the unpaired mean difference.
    rng : numpy.random.Generator
        Generator of the stage.
    min_units : int
        Fewest RBPs per bin (``statlib.boot_mean_diff``).
    ci_percentiles : sequence of float
        Lower and upper percentile of the bootstrap interval.
    bins : int
        Number of equal-count bins.
    labels : sequence of str
        Bin labels; the first and the last are the bins compared.
    min_rbps : int
        Fewest RBPs with both the variable and the outcome.
    min_values : int
        Fewest distinct values of the variable before it can be binned.

    Returns
    -------
    dict or None
        The contrast row, or None when the variable cannot be binned into ``bins`` full bins.
    """
    columns = list(dict.fromkeys([feature, "auroc", *SIZE_COLUMNS]))
    v = frame[columns].dropna(subset=[feature, "auroc"])
    if len(v) < min_rbps or v[feature].nunique() < min_values:
        return None
    try:
        binned = pd.qcut(v[feature], bins, labels=list(labels), duplicates="drop")
    except (TypeError, ValueError):
        return None
    if binned.nunique() < bins:
        return None
    low = v.loc[binned == labels[0]]
    high = v.loc[binned == labels[-1]]
    result = statlib.boot_mean_diff(
        high["auroc"].to_numpy(),
        low["auroc"].to_numpy(),
        n_boot=n_boot,
        rng=rng,
        min_units=min_units,
        ci_percentiles=ci_percentiles,
        paired=False,
    )
    if result is None:
        return None
    return {
        "feature": feature,
        "baseline_auroc_low_tertile": low["auroc"].mean(),
        "comparison_auroc_high_tertile": high["auroc"].mean(),
        "delta_auroc_high_minus_low": result["diff"],
        "ci_low": result["ci_low"],
        "ci_high": result["ci_high"],
        "p_perm": result["p"],
        "n_rbps_low": len(low),
        "n_rbps_high": len(high),
        "n_sites_low": int(low["n_sites"].sum()),
        "n_sites_high": int(high["n_sites"].sum()),
        "n_pos_low": int(low["n_pos"].sum()),
        "n_pos_high": int(high["n_pos"].sum()),
        "n_genes_low": int(low["n_genes"].sum()),
        "n_genes_high": int(high["n_genes"].sum()),
        "tertile_cut_low": float(v[feature].quantile(1 / bins)),
        "tertile_cut_high": float(v[feature].quantile((bins - 1) / bins)),
    }


def contrasts(cfg: DictConfig) -> None:
    """Contrast the top against the bottom tertile of every variable, in every primary arm.

    Also tests the embedding distances to CORAL's training proteins, including whether they add
    anything beyond blastp identity.

    Parameters
    ----------
    cfg : omegaconf.DictConfig
        Composed ``conf/heterogeneity.yaml``. Reads the RBP-level table and ``T2``, writes
        ``T10`` and ``T11`` to ``paths.heterogeneity_tables_dir``.
    """
    settings = cfg.heterogeneity
    minimum = settings.min_units
    ci = list(settings.ci_percentiles)
    labels = list(settings.tertile_labels)
    primary = list(settings.primary_runs)
    rng = np.random.default_rng(settings.seed)
    data_dir = Path(cfg.paths.heterogeneity_data_dir)
    tables_dir = Path(cfg.paths.heterogeneity_tables_dir)

    rbp = pd.read_csv(data_dir / "rbp_level_table.csv")
    assoc = pd.read_csv(tables_dir / "T2_associations_rbp_level.csv")
    distances = data_dir / "protein_embedding_distances.csv"
    if distances.exists():
        rbp = rbp.merge(pd.read_csv(distances), on="rbp", how="left")

    embedding_features = [c for c in rbp.columns if c.startswith("emb_")]
    features = (
        sorted(assoc.loc[assoc["scope"] == "all_RBPs", "feature"].unique()) + embedding_features
    )

    rows = []
    for run in primary:
        per_run = rbp[rbp["run"] == run]
        for feature in features:
            if feature not in per_run.columns:
                continue
            row = tertile_contrast(
                per_run,
                feature,
                n_boot=settings.n_boot,
                rng=rng,
                min_units=minimum.mean_diff,
                ci_percentiles=ci,
                bins=settings.tertiles,
                labels=labels,
                min_rbps=minimum.contrast_rbps,
                min_values=minimum.contrast_values,
            )
            if row is not None:
                rows.append({"run": run, **row})
    contrast_table = pd.DataFrame(rows)
    contrast_table["q_bh"] = contrast_table.groupby("run")["p_perm"].transform(statlib.bh)
    contrast_table.to_csv(tables_dir / "T10_tertile_contrasts.csv", index=False)
    print("contrasts:", len(contrast_table))

    # The frozen arms share the fold-256 training set these distances are measured against.
    out = []
    for run in primary if embedding_features else []:
        per_run = rbp[rbp["run"] == run]
        for feature in embedding_features:
            result = statlib.spearman_rbp(
                per_run,
                feature,
                outcome="auroc",
                n_boot=settings.n_boot,
                n_perm=settings.n_perm,
                rng=rng,
                min_units=minimum.spearman_rbp,
                ci_percentiles=ci,
            )
            result.update(
                {
                    "run": run,
                    "scope": "all_RBPs",
                    "block": "Pair/embedding",
                    "description": feature,
                }
            )
            out.append(result)
        # Does the embedding distance add anything beyond blastp identity?
        partial = statlib.partial_spearman(
            per_run,
            "emb_cos_nearest_train",
            "auroc",
            ["max_identity"],
            n_boot=settings.partial_n_boot,
            rng=rng,
            min_units=minimum.partial,
            ci_percentiles=ci,
        )
        if partial:
            partial.update({"run": run, "kind": "partial_given_blastp_identity"})
            out.append(partial)
    if out:
        embedding = pd.DataFrame(out)
        if "p_perm" in embedding:
            embedding["q_bh"] = embedding.groupby("run")["p_perm"].transform(statlib.bh)
        embedding.to_csv(tables_dir / "T11_embedding_distance.csv", index=False)
        print("\n== Distance to CORAL's training proteins in its own ESM-2 space ==")
        shown = [
            c
            for c in [
                "run",
                "description",
                "n_rbps",
                "rho",
                "ci_low",
                "ci_high",
                "p_perm",
                "q_bh",
                "rho_partial",
                "kind",
            ]
            if c in embedding.columns
        ]
        print(embedding[shown].round(4).to_string(index=False))

    print("\ntop contrasts (frozen DNABERT-2, by |delta|):")
    one_arm = contrast_table[contrast_table["run"] == "frozen_dnabert2_l1001"]
    top = one_arm.reindex(
        one_arm["delta_auroc_high_minus_low"].abs().sort_values(ascending=False).index
    ).head(15)
    print(
        top[
            [
                "feature",
                "baseline_auroc_low_tertile",
                "comparison_auroc_high_tertile",
                "delta_auroc_high_minus_low",
                "ci_low",
                "ci_high",
                "q_bh",
            ]
        ]
        .round(4)
        .to_string(index=False)
    )
