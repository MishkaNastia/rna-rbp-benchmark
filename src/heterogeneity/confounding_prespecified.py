"""Confounder survival with pre-specified contrast levels.

:mod:`.confounding` chose the best and the worst level of each variable from the same data,
which makes the contrast positive by construction and the p-value anti-conservative. Here the
two levels of every contrast are fixed in advance (high vs low tertile; 5'UTR vs intron; CDS vs
intron), so the sign carries information and the test is honest. Paired over RBPs: each RBP
contributes its own difference between the two levels inside one level of the confounder.
"""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path

import numpy as np
import pandas as pd
from omegaconf import DictConfig

from src.heterogeneity import statlib

#: (label, variable, level A, level B, confounder): A minus B, both fixed in advance.
CONTRASTS = [
    ("5'UTR vs intron", "region", "five_prime_UTR", "intron", "gene_length_t"),
    ("5'UTR vs intron", "region", "five_prime_UTR", "intron", "repeat_t"),
    ("5'UTR vs intron", "region", "five_prime_UTR", "intron", "region_length_t"),
    ("CDS vs intron", "region", "CDS", "intron", "gene_length_t"),
    ("CDS vs intron", "region", "CDS", "intron", "repeat_t"),
    ("CDS vs intron", "region", "CDS", "intron", "region_length_t"),
    ("3'UTR vs intron", "region", "three_prime_UTR", "intron", "repeat_t"),
    ("long vs short pre-mRNA", "gene_length_t", "high", "low", "region"),
    ("long vs short pre-mRNA", "gene_length_t", "high", "low", "train_sim_t"),
    ("long vs short pre-mRNA", "gene_length_t", "high", "low", "verbatim_cov_t"),
    ("long vs short pre-mRNA", "gene_length_t", "high", "low", "repeat_t"),
    ("repeat-rich vs repeat-poor", "repeat_t", "high", "low", "gc_t"),
    ("repeat-rich vs repeat-poor", "repeat_t", "high", "low", "region"),
    ("repeat-rich vs repeat-poor", "repeat_t", "high", "low", "gene_length_t"),
    ("distant vs near negatives", "negdist_t", "high", "low", "repeat_t"),
    ("distant vs near negatives", "negdist_t", "high", "low", "region"),
    ("high vs low training composition", "train_sim_t", "high", "low", "biotype"),
    ("high vs low training composition", "train_sim_t", "high", "low", "gene_length_t"),
    ("high vs low verbatim training coverage", "verbatim_cov_t", "high", "low", "repeat_t"),
    ("high vs low verbatim training coverage", "verbatim_cov_t", "high", "low", "gene_length_t"),
    ("GC-rich vs GC-poor", "gc_t", "high", "low", "repeat_t"),
]


def rank_tertile(values: pd.Series, labels: Sequence[str], bins: int) -> pd.Series:
    """Equal-count bins of the ranks of ``values``.

    Ranking first breaks ties in order of appearance, so the bins are always equal-sized even
    where a variable has many identical values (a repeat fraction of zero, for instance).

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
        The bin of each value.
    """
    return pd.qcut(values.rank(method="first"), bins, labels=list(labels))


def add_strata(pair: pd.DataFrame, labels: Sequence[str], bins: int) -> pd.DataFrame:
    """Add the pre-specified stratifying variables to the pair table.

    Parameters
    ----------
    pair : pandas.DataFrame
        Pair table from :func:`src.heterogeneity.confounding.build_pair_table`.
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
    pair["gene_length_t"] = rank_tertile(pair["gene_length_pos"], labels, bins)
    pair["repeat_t"] = rank_tertile(pair["repeat_fraction_mean"], labels, bins)
    pair["gc_t"] = rank_tertile(pair["gc_mean"], labels, bins)
    pair["train_sim_t"] = rank_tertile(pair["composition_fold1596_train_val_mean"], labels, bins)
    pair["negdist_t"] = rank_tertile(pair["xl_nearest_neg"], labels, bins)
    pair["region_length_t"] = rank_tertile(pair["region_length_pos"], labels, bins)
    pair["verbatim_cov_t"] = rank_tertile(pair["rna_verbatim_cov_mean"], labels, bins)
    pair["biotype"] = np.where(pair["gene_type"] == "protein_coding", "protein_coding", "other")
    return pair


def confounding_prespecified(cfg: DictConfig) -> None:
    """Test every pre-specified contrast marginally and inside each level of its confounder.

    Parameters
    ----------
    cfg : omegaconf.DictConfig
        Composed ``conf/heterogeneity.yaml``. Reads the cached pair table from
        ``paths.heterogeneity_data_dir``, writes ``T8b`` and ``T8c`` to
        ``paths.heterogeneity_tables_dir``.
    """
    settings = cfg.heterogeneity
    minimum = settings.min_units
    ci = list(settings.ci_percentiles)
    rng = np.random.default_rng(settings.seed)
    tables_dir = Path(cfg.paths.heterogeneity_tables_dir)
    tables_dir.mkdir(parents=True, exist_ok=True)

    pair = pd.read_parquet(Path(cfg.paths.heterogeneity_data_dir) / "matched_pairs.parquet")
    pair = add_strata(pair, list(settings.tertile_labels), settings.tertiles)

    def paired_levels(
        frame: pd.DataFrame, column: str, variable: str, level_a: str, level_b: str
    ) -> pd.DataFrame | None:
        """Per-RBP concordance at the two levels, for the RBPs that have both."""
        per_rbp = frame.groupby(["RBP", variable], observed=True)[column].mean().unstack()
        if level_a not in per_rbp.columns or level_b not in per_rbp.columns:
            return None
        return per_rbp[[level_a, level_b]].dropna()

    def difference(both: pd.DataFrame, level_a: str, level_b: str) -> dict[str, float | int]:
        return statlib.boot_mean_diff(
            both[level_a].to_numpy(),
            both[level_b].to_numpy(),
            n_boot=settings.contrast_n_boot,
            rng=rng,
            min_units=minimum.mean_diff,
            ci_percentiles=ci,
            paired=True,
        )

    rows = []
    for run in settings.primary_runs:
        column = f"correct_{run}"
        for label, variable, level_a, level_b, confounder in CONTRASTS:
            d = pair.dropna(subset=[variable, confounder, column])
            shared = {
                "run": run,
                "contrast": label,
                "variable": variable,
                "level_a": level_a,
                "level_b": level_b,
                "confounder": confounder,
            }
            both = paired_levels(d, column, variable, level_a, level_b)
            if both is None:
                continue
            result = difference(both, level_a, level_b)
            selected = d[d[variable].isin([level_a, level_b])]
            rows.append(
                {
                    **shared,
                    "confounder_level": "ALL (marginal)",
                    "diff": result["diff"],
                    "ci_low": result["ci_low"],
                    "ci_high": result["ci_high"],
                    "p": result["p"],
                    "n_rbps": result["n"],
                    "n_pairs": int(selected.shape[0]),
                    "n_genes": int(selected["gene_id"].nunique()),
                }
            )
            for level, within in d.groupby(confounder, observed=True):
                both = paired_levels(within, column, variable, level_a, level_b)
                if both is None or len(both) < minimum.paired_levels_prespecified:
                    continue
                result = difference(both, level_a, level_b)
                selected = within[within[variable].isin([level_a, level_b])]
                rows.append(
                    {
                        **shared,
                        "confounder_level": str(level),
                        "diff": result["diff"],
                        "ci_low": result["ci_low"],
                        "ci_high": result["ci_high"],
                        "p": result["p"],
                        "n_rbps": result["n"],
                        "n_pairs": int(selected.shape[0]),
                        "n_genes": int(selected["gene_id"].nunique()),
                    }
                )

    out = pd.DataFrame(rows)
    out["q_bh"] = out.groupby("run")["p"].transform(statlib.bh)
    out.to_csv(tables_dir / "T8b_confounder_survival_prespecified.csv", index=False)

    summary = (
        out.groupby(["contrast", "confounder", "confounder_level"])
        .agg(
            mean_diff=("diff", "mean"),
            ci_low=("ci_low", "mean"),
            ci_high=("ci_high", "mean"),
            arms_q_lt_05=("q_bh", lambda s: int((s < settings.q_threshold).sum())),
            same_sign_all_arms=("diff", lambda s: bool((np.sign(s) == np.sign(s.iloc[0])).all())),
            n_rbps=("n_rbps", "mean"),
            n_pairs=("n_pairs", "mean"),
            n_genes=("n_genes", "mean"),
        )
        .reset_index()
    )
    summary.to_csv(tables_dir / "T8c_confounder_survival_summary.csv", index=False)
    with pd.option_context("display.width", 250, "display.max_rows", 300):
        print(summary.round(4).to_string(index=False))
