"""The experiment-level (RBP x cell line) master table.

Performance metrics, protein characteristics, RNA and site aggregates and assay metadata in
one frame, one row per run x RBP x cell line.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from omegaconf import DictConfig

PERFORMANCE_COLUMNS = [
    "run",
    "rbp",
    "cell_line",
    "auroc",
    "auprc",
    "mcc",
    "balanced_accuracy",
    "predicted_positive",
    "mean_probability",
    "mean_probability_pos",
    "mean_probability_neg",
    "probability_gap",
    "mean_margin",
    "margin_gap",
    "sd_margin",
    "calibration_offset",
    "calibration_slope",
    "top_scored_neg_rate",
    "bottom_scored_pos_rate",
]

PROTEIN_COLUMNS = [
    "rbp",
    "training",
    "length",
    "max_identity",
    "closest_identity",
    "closest_qcov",
    "closest_scov",
    "identity_group",
    "familiar",
    "exact_sequence",
    "n_similar_30",
    "n_similar_familiar",
    "exact_n_pos",
    "exact_n_neg",
    "exact_pos_fraction",
    "family_n_pos",
    "family_n_neg",
    "family_pos_fraction",
    "pfam",
    "rbd",
    "n_rbd_domains",
]


def _protein_table(path: Path) -> pd.DataFrame:
    """CORAL's protein characteristics per RBP and training fold, with derived columns."""
    table = pd.read_csv(path)[PROTEIN_COLUMNS].copy()
    table["train_pairs"] = table[["exact_n_pos", "exact_n_neg"]].fillna(0).sum(axis=1)
    table["log1p_train_pairs"] = np.log1p(table["train_pairs"])
    table["protein_length"] = table["length"]
    table = table.drop(columns=["length"])
    table["rbd_family"] = table["rbd"].fillna("none")
    table["rbd_family_main"] = table["rbd_family"].str.split(";").str[0]
    table["has_rbd"] = (table["n_rbd_domains"].fillna(0) > 0).astype(int)
    table["n_rbd_distinct"] = (
        table["rbd"].fillna("").apply(lambda s: len({x for x in s.split(";") if x}))
    )
    return table


def master_table(cfg: DictConfig) -> None:
    """Join performance, protein, RNA and assay characteristics into one experiment table.

    Parameters
    ----------
    cfg : omegaconf.DictConfig
        Composed ``conf/heterogeneity.yaml``. Reads ``paths.failure_analysis_dir`` and the
        tables of the earlier stages, writes ``master_experiment_table.csv`` to
        ``paths.heterogeneity_data_dir``.
    """
    settings = cfg.heterogeneity
    analysis_dir = Path(cfg.paths.failure_analysis_dir)
    data_dir = Path(cfg.paths.heterogeneity_data_dir)

    metrics = pd.read_csv(analysis_dir / "baseline/metrics.csv")
    intervals = pd.read_csv(analysis_dir / "baseline/intervals.csv")
    intervals = intervals[intervals["metric"] == "auroc"][
        ["run", "rbp", "cell_line", "estimate", "low", "high", "se", "p", "q"]
    ].rename(
        columns={
            "estimate": "auroc_ci_est",
            "low": "auroc_low",
            "high": "auroc_high",
            "se": "auroc_se",
            "p": "auroc_p_vs_chance",
            "q": "auroc_q_vs_chance",
        }
    )
    performance = metrics[PERFORMANCE_COLUMNS].merge(
        intervals, on=["run", "rbp", "cell_line"], how="left"
    )

    # Within-cell concordance: matched-pair discrimination under the original rbpkit matching.
    concordance = pd.read_csv(analysis_dir / "baseline/concordance.csv")
    concordance = concordance[concordance["level"] == "cell"][
        ["run", "rbp", "cell_line", "value", "positives"]
    ].rename(columns={"value": "concordance_cell", "positives": "n_pos_cells"})
    performance = performance.merge(concordance, on=["run", "rbp", "cell_line"], how="left")

    proteins = _protein_table(analysis_dir / "similarity/protein_table.csv")
    performance["training"] = performance["run"].map(dict(settings.fold_of_run))
    df = performance.merge(proteins, on=["rbp", "training"], how="left")

    # The RNA, site and assay characteristics do not depend on the run.
    df = df.merge(
        pd.read_csv(data_dir / "site_aggregates.csv"), on=["rbp", "cell_line"], how="left"
    )
    df = df.merge(
        pd.read_csv(data_dir / "experiment_metadata.csv"), on=["rbp", "cell_line"], how="left"
    )

    # Logs of the heavy-tailed covariates; the lower clips only keep log10 finite.
    df["log_gene_length_mean"] = np.log10(df["gene_length_mean"])
    df["log_region_length_mean"] = np.log10(df["region_length_mean"].clip(lower=1))
    df["log_total_positions"] = np.log10(df["total_positions"])
    df["log_n_sites"] = np.log10(df["n_sites"])
    df["log_protein_length"] = np.log10(df["protein_length"])
    df["log_xl_reads_pos"] = np.log10(df["xl_reads_in_window_pos"].clip(lower=1e-3))
    df["log_xl_nearest_neg"] = np.log10(df["xl_nearest_neg"].clip(lower=1))

    runs = pd.read_csv(analysis_dir / "baseline/runs.csv")[
        ["run", "label", "encoder", "length", "arm"]
    ]
    df = df.merge(runs, on="run", how="left")

    data_dir.mkdir(parents=True, exist_ok=True)
    df.to_csv(data_dir / "master_experiment_table.csv", index=False)
    print(
        "rows:",
        len(df),
        "runs:",
        df["run"].nunique(),
        "experiments:",
        df.drop_duplicates(["rbp", "cell_line"]).shape[0],
        "columns:",
        df.shape[1],
    )
    print(df.groupby("run")["auroc"].agg(["count", "mean"]).to_string())
    missing = df[df["run"] == "frozen_rna_fm_l1001"].isna().sum()
    print("\ncolumns with missing values (RNA-FM arm):")
    print(missing[missing > 0].to_string())
