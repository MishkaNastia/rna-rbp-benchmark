"""Per-experiment (RBP x cell line) aggregates of the site-level features.

Computed on exactly the P2 population (the sites scored by all eight runs), separately for
positives and negatives, so that a positive-minus-negative gap measures how much of the label
contrast is a property of the sequence rather than of the binding. These become the RNA,
sequence and experimental covariates of the RBP-level analysis.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
from omegaconf import DictConfig

#: Site-level features aggregated per experiment (``failure_analysis/site_features/rbps/``).
FEATURES = [
    "gene_length",
    "relative_position",
    "region_length",
    "splice_distance",
    "boundary_distance",
    "max_mature_length",
    "n_transcripts",
    "retained_fraction",
    "gc",
    "cpg_oe",
    "entropy",
    "entropy3",
    "dust",
    "longest_homopolymer",
    "homopolymer_fraction",
    "repeat_fraction",
    "repeat_at_site",
    "site_exonic_any",
    "splice_in_window",
    "xl_nearest",
    "xl_in_window",
    "xl_reads_in_window",
    "partner_overlap",
    "composition_fold1596_train_val",
    "composition_fold256_train",
]

#: Boolean features that must become floats before they are averaged.
BOOLEAN_FEATURES = ["repeat_at_site", "site_exonic_any", "splice_in_window"]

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


def site_aggregates(cfg: DictConfig) -> None:
    """Aggregate the site features of the P2 population per experiment.

    Parameters
    ----------
    cfg : omegaconf.DictConfig
        Composed ``conf/heterogeneity.yaml``. Reads ``paths.failure_analysis_dir``, writes
        ``site_aggregates.csv`` to ``paths.heterogeneity_data_dir``.
    """
    settings = cfg.heterogeneity
    analysis_dir = Path(cfg.paths.failure_analysis_dir)
    out_dir = Path(cfg.paths.heterogeneity_data_dir)

    sites = pd.read_parquet(analysis_dir / "unify/sites.parquet", columns=SITE_COLUMNS)
    sites = sites[sites["in_all_runs"]].copy()
    print("population sites:", len(sites))

    frames = []
    for path in sorted((analysis_dir / "site_features/rbps").glob("*.parquet")):
        frame = pd.read_parquet(path, columns=["site_id", *FEATURES, "length"])
        frame = frame[frame["length"] == settings.site_length].drop(columns=["length"])
        frames.append(frame)
    features = pd.concat(frames, ignore_index=True)
    print(f"feature rows (length {settings.site_length}):", len(features))

    d = sites.merge(features, on="site_id", how="left")
    print("merged, missing gene_length:", d["gene_length"].isna().sum())
    for column in BOOLEAN_FEATURES:
        d[column] = d[column].astype(float)

    grouped = d.groupby(["RBP", "cell_line"], observed=True)
    counts = grouped.agg(
        n_sites=("site_id", "size"),
        n_pos=("label", "sum"),
        n_genes=("gene_id", "nunique"),
        n_cells=("match_cell", "nunique"),
        frac_unambiguous=("unambiguous_pair", "mean"),
        frac_intron=("region_col", lambda s: float((s == "intron").mean())),
        frac_cds=("region_col", lambda s: float((s == "CDS").mean())),
        frac_utr3=("region_col", lambda s: float((s == "three_prime_UTR").mean())),
        frac_utr5=("region_col", lambda s: float((s == "five_prime_UTR").mean())),
        frac_protein_coding=("gene_type", lambda s: float((s == "protein_coding").mean())),
    ).reset_index()

    positive = d[d["label"] == 1].groupby(["RBP", "cell_line"], observed=True)[FEATURES].mean()
    negative = d[d["label"] == 0].groupby(["RBP", "cell_line"], observed=True)[FEATURES].mean()
    positive.columns = [f"{c}_pos" for c in positive.columns]
    negative.columns = [f"{c}_neg" for c in negative.columns]
    gap = pd.DataFrame(
        {f"{c}_gap": positive[f"{c}_pos"] - negative[f"{c}_neg"] for c in FEATURES},
        index=positive.index,
    )
    # The two classes are matched one to one, so the unweighted average of the class means is
    # the experiment's level of the feature with the class contrast taken out.
    mean = pd.DataFrame(
        {f"{c}_mean": (positive[f"{c}_pos"] + negative[f"{c}_neg"]) / 2 for c in FEATURES},
        index=positive.index,
    )

    aggregates = counts.merge(
        pd.concat([positive, negative, gap, mean], axis=1).reset_index(),
        on=["RBP", "cell_line"],
        how="left",
    ).rename(columns={"RBP": "rbp"})
    out_dir.mkdir(parents=True, exist_ok=True)
    aggregates.to_csv(out_dir / "site_aggregates.csv", index=False)
    print("experiments:", len(aggregates), "columns:", aggregates.shape[1])
    print(
        aggregates[
            [
                "rbp",
                "cell_line",
                "n_sites",
                "n_genes",
                "frac_intron",
                "gc_gap",
                "repeat_fraction_gap",
                "xl_nearest_neg",
                "gene_length_mean",
                "xl_reads_in_window_pos",
            ]
        ]
        .head(4)
        .to_string()
    )
