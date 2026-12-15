"""RBP-level analysis of AUROC heterogeneity.

Separates three questions that are easy to conflate:

1. how high the raw predicted probabilities are,
2. how well an experiment's sites are discriminated (AUROC),
3. whether an experiment is systematically *below* chance.

Then tests the association of every candidate explanatory variable with (2), with RBPs as the
unit of resampling, and replicates each association in HepG2, in K562, across the four encoder
arms and across the five window lengths.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from omegaconf import DictConfig

from src.heterogeneity import statlib

#: Features of the P4 continuous table merged in here, under the names used below.
CONTINUOUS_FEATURES = {
    "motif_max": "motif_max",
    "motif_hits_per_kb": "motif_hits_per_kb",
    "motif_site_max": "motif_site_max",
    "rna_window_best_identity": "rna_identity",
    "rna_window_coverage": "rna_coverage",
    "rna_window_verbatim_coverage": "rna_verbatim_coverage",
    "composition_training": "composition_training",
}

#: Candidate explanations: variable -> (block, description). The block groups a hypothesis
#: family in the tables and figures; the description is the label a reader sees.
FEATURES = {
    # RNA characteristics
    "log_gene_length_mean": ("RNA", "Original pre-mRNA length (log10 mean nt)"),
    "log_region_length_mean": ("RNA", "RNA region length (log10 mean nt)"),
    "retained_fraction_mean": ("RNA", "Fraction of the RNA covered by the input window"),
    "max_mature_length_mean": ("RNA", "Longest mature transcript (mean nt)"),
    "n_transcripts_mean": ("RNA", "Transcripts per gene (mean)"),
    "frac_protein_coding": ("RNA", "Share of sites in protein-coding genes (biotype)"),
    "frac_intron": ("RNA", "Share of sites in introns"),
    "frac_cds": ("RNA", "Share of sites in CDS"),
    "frac_utr3": ("RNA", "Share of sites in 3'UTR"),
    "frac_utr5": ("RNA", "Share of sites in 5'UTR"),
    "gc_mean": ("RNA", "GC content (mean over sites)"),
    "gc_gap": ("RNA", "GC content, positive minus negative"),
    "entropy_mean": ("RNA", "Sequence entropy (mean)"),
    "dust_mean": ("RNA", "DUST low-complexity score (mean)"),
    "dust_gap": ("RNA", "DUST score, positive minus negative"),
    "cpg_oe_mean": ("RNA", "CpG observed/expected (mean)"),
    "repeat_fraction_mean": ("RNA", "Repeat fraction of the window (mean)"),
    "repeat_fraction_gap": ("RNA", "Repeat fraction, positive minus negative"),
    "longest_homopolymer_mean": ("RNA", "Longest homopolymer run (mean nt)"),
    "homopolymer_fraction_mean": ("RNA", "Homopolymer fraction (mean)"),
    "relative_position_mean": ("RNA", "Relative position within the gene (mean)"),
    "splice_distance_mean": ("RNA", "Distance to the nearest splice junction (mean nt)"),
    "boundary_distance_mean": ("RNA", "Distance to the transcript boundary (mean nt)"),
    "splice_in_window_mean": ("RNA", "Share of windows containing a splice junction"),
    "site_exonic_any_mean": ("RNA", "Share of sites that are exonic in some transcript"),
    # RNA similarity to CORAL's training sequences (blastn)
    "rna_identity_pos": ("RNA-similarity", "Best blastn identity to a training RNA (positives)"),
    "rna_coverage_pos": ("RNA-similarity", "Alignment coverage of the window by a training RNA"),
    "rna_verbatim_coverage_pos": (
        "RNA-similarity",
        "Verbatim (100% identity) coverage by a training RNA",
    ),
    "rna_verbatim_coverage_gap": (
        "RNA-similarity",
        "Verbatim training coverage, positive minus negative",
    ),
    "composition_training_pos": (
        "RNA-similarity",
        "4-mer composition similarity to the training RNAs",
    ),
    "composition_training_gap": (
        "RNA-similarity",
        "Composition similarity to training, positive minus negative",
    ),
    # Protein characteristics
    "log_protein_length": ("Protein", "Protein length (log10 aa)"),
    "max_identity": ("Protein", "Best blastp identity to a training protein (%)"),
    "closest_identity": ("Protein", "Identity to the closest training protein (%)"),
    "closest_qcov": ("Protein", "Query coverage of the closest training alignment"),
    "n_similar_30": ("Protein", "Training proteins at >=30% identity"),
    "n_similar_familiar": ("Protein", "Similar training proteins that are themselves familiar"),
    "n_rbd_domains": ("Protein", "Number of annotated RNA-binding domains"),
    "n_rbd_distinct": ("Protein", "Number of distinct RNA-binding-domain families"),
    "has_rbd": ("Protein", "Any annotated RNA-binding domain"),
    "log1p_train_pairs": ("Protein", "Training frequency (log1p pairs with this protein)"),
    "exact_pos_fraction": ("Protein", "Positive share of this protein's training pairs"),
    "family_pos_fraction": ("Protein", "Positive share of the protein family's training pairs"),
    # RNA-protein pair and motif
    "has_motif": ("Pair/motif", "A known binding motif is available for this RBP"),
    "motif_max_pos": ("Pair/motif", "Best motif score in the window (positives)"),
    "motif_site_max_pos": ("Pair/motif", "Best motif score near the crosslink (positives)"),
    "motif_hits_per_kb_pos": ("Pair/motif", "Motif hit density (positives)"),
    "motif_site_max_gap": ("Pair/motif", "Motif score at the site, positive minus negative"),
    # Experimental and dataset characteristics
    "rep_jaccard": ("Experimental", "Replicate reproducibility (Jaccard of crosslink sets)"),
    "rep_frac_shared_mean": ("Experimental", "Replicate reproducibility (mean shared fraction)"),
    "score_frac_gt1": ("Experimental", "Share of crosslinks with more than one read"),
    "log_xl_reads_pos": ("Experimental", "Crosslink reads in the window (log10 mean, positives)"),
    "xl_in_window_pos": ("Experimental", "Local crosslink density in the window (positives)"),
    "xl_per_gene_median": ("Experimental", "Crosslinks per gene (median, source data)"),
    "log_total_positions": (
        "Experimental",
        "Total crosslink positions in the experiment (log10)",
    ),
    "log_xl_nearest_neg": (
        "Experimental",
        "Distance of negatives from the nearest crosslink (log10 nt)",
    ),
    "gc_pos_minus_neg": ("Experimental", "GC difference, positives minus negatives (50 nt)"),
    "base_comp_tvd": ("Experimental", "Base-composition distance, positives vs negatives"),
    "log_n_sites": ("Experimental", "Number of evaluated sites (log10)"),
    "n_genes": ("Experimental", "Number of genes contributing sites"),
    "neg_yield": ("Experimental", "Negative-sampling yield (sampled / target)"),
    "frac_unambiguous": ("Experimental", "Share of positives in unambiguous matched pairs"),
    "test_homolog_frac": ("Experimental", "Test genes with a homolog in the train split"),
}

#: Grouping variables tested with a permutation test instead of a correlation.
CATEGORICAL = {
    "rbd_family_main": ("Protein", "RNA-binding-domain family (first Pfam RBD)"),
    "identity_group": ("Protein", "Similarity cluster to training proteins (identity band)"),
}


def add_continuous_features(df: pd.DataFrame, continuous: pd.DataFrame) -> pd.DataFrame:
    """Merge the motif and RNA-similarity features of the P4 continuous table into ``df``.

    The P4 table stores a feature's mean per outcome class (true/false positive/negative); the
    positive and negative means here are the counts-weighted averages of those.

    Parameters
    ----------
    df : pandas.DataFrame
        Experiment-level master table, one row per run x RBP x cell line.
    continuous : pandas.DataFrame
        ``failure_analysis/features/continuous.csv``.

    Returns
    -------
    pandas.DataFrame
        ``df`` with ``<feature>_pos``, ``<feature>_neg``, ``<feature>_gap`` and ``has_motif``.
    """
    c = continuous[continuous["feature"].isin(CONTINUOUS_FEATURES)].copy()
    c["feature"] = c["feature"].map(CONTINUOUS_FEATURES)
    classes = {
        "pos": ("mean_tp", "mean_fn", "n_tp", "n_fn"),
        "neg": ("mean_tn", "mean_fp", "n_tn", "n_fp"),
    }
    for name, (mean_a, mean_b, n_a, n_b) in classes.items():
        numerator = c[mean_a].fillna(0) * c[n_a].fillna(0) + c[mean_b].fillna(0) * c[n_b].fillna(0)
        denominator = c[n_a].fillna(0) + c[n_b].fillna(0)
        c[f"m_{name}"] = np.where(denominator > 0, numerator / denominator, np.nan)
    wide = c.pivot_table(
        index=["run", "rbp", "cell_line"],
        columns="feature",
        values=["m_pos", "m_neg"],
        observed=True,
    )
    wide.columns = [f"{feature}_{side.split('_')[1]}" for side, feature in wide.columns]
    wide = wide.reset_index()
    for feature in set(CONTINUOUS_FEATURES.values()):
        if f"{feature}_pos" in wide and f"{feature}_neg" in wide:
            wide[f"{feature}_gap"] = wide[f"{feature}_pos"] - wide[f"{feature}_neg"]
    df = df.merge(wide, on=["run", "rbp", "cell_line"], how="left", suffixes=("", "_c"))
    df["has_motif"] = df["motif_max_pos"].notna().astype(int)
    return df


def collapse_to_rbp(df: pd.DataFrame) -> pd.DataFrame:
    """Average the experiments of one RBP, so that each RBP contributes one row per run.

    Parameters
    ----------
    df : pandas.DataFrame
        Experiment-level table.

    Returns
    -------
    pandas.DataFrame
        One row per run x RBP: the mean of every numeric column, the first value of the
        grouping columns and the number of cell lines behind the row.
    """
    numeric = df.select_dtypes(include=[np.number]).columns
    grouped = df.groupby(["run", "rbp"], observed=True)
    out = grouped[list(numeric)].mean().reset_index()
    first = grouped[["identity_group", "rbd_family_main", "pfam", "rbd"]].first().reset_index()
    out = out.merge(first, on=["run", "rbp"])
    out["n_cell_lines"] = grouped["cell_line"].nunique().to_numpy()
    return out


def rbp_level(cfg: DictConfig) -> None:
    """Separate the three questions and test every explanatory variable against AUROC.

    Parameters
    ----------
    cfg : omegaconf.DictConfig
        Composed ``conf/heterogeneity.yaml``. Reads the master table of the previous stage and
        ``paths.failure_analysis_dir``, writes ``T1``-``T5`` to ``paths.heterogeneity_tables_dir``
        and the RBP-level table and settings to ``paths.heterogeneity_data_dir``.
    """
    settings = cfg.heterogeneity
    rng = np.random.default_rng(settings.seed)
    minimum = settings.min_units
    ci = list(settings.ci_percentiles)
    primary = list(settings.primary_runs)
    lengths = list(settings.length_runs)
    data_dir = Path(cfg.paths.heterogeneity_data_dir)
    tables_dir = Path(cfg.paths.heterogeneity_tables_dir)
    tables_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(data_dir / "master_experiment_table.csv")
    df = add_continuous_features(
        df, pd.read_csv(Path(cfg.paths.failure_analysis_dir) / "features/continuous.csv")
    )
    df.to_csv(data_dir / "master_experiment_table.csv", index=False)

    rbp_table = collapse_to_rbp(df)
    rbp_table.to_csv(data_dir / "rbp_level_table.csv", index=False)
    print("RBP-level rows:", len(rbp_table), "RBPs:", rbp_table["rbp"].nunique())

    def correlate(x: pd.Series, y: pd.Series) -> float:
        return statlib.spearman(x.to_numpy(float), y.to_numpy(float), minimum.spearman)[0]

    rows = []
    for run in primary + [r for r in lengths if r not in primary]:
        experiments = df[df["run"] == run]
        per_rbp = rbp_table[rbp_table["run"] == run]
        chance = experiments["auroc_q_vs_chance"] < settings.q_threshold
        rows.append(
            {
                "run": run,
                "label": experiments["label"].iloc[0],
                "n_experiments": len(experiments),
                "n_rbps": len(per_rbp),
                "mean_auroc_over_rbps": per_rbp["auroc"].mean(),
                "sd_auroc_over_rbps": per_rbp["auroc"].std(),
                "mean_predicted_positive": experiments["predicted_positive"].mean(),
                "mean_probability": experiments["mean_probability"].mean(),
                "mean_probability_gap": experiments["probability_gap"].mean(),
                "experiments_sig_below_chance": int((chance & (experiments["auroc"] < 0.5)).sum()),
                "experiments_sig_above_chance": int((chance & (experiments["auroc"] > 0.5)).sum()),
                "rho_auroc_vs_predicted_positive": correlate(
                    per_rbp["auroc"], per_rbp["predicted_positive"]
                ),
                "rho_auroc_vs_mean_probability": correlate(
                    per_rbp["auroc"], per_rbp["mean_probability"]
                ),
                "rho_auroc_vs_probability_gap": correlate(
                    per_rbp["auroc"], per_rbp["probability_gap"]
                ),
                "rho_predpos_vs_training_pos_share": correlate(
                    per_rbp["predicted_positive"], per_rbp["exact_pos_fraction"]
                ),
                "rho_auroc_vs_concordance": correlate(
                    per_rbp["auroc"], per_rbp["concordance_cell"]
                ),
            }
        )
    three = pd.DataFrame(rows)
    three.to_csv(tables_dir / "T1_three_questions.csv", index=False)
    print("\n== Step 3: probability level vs discrimination vs inversion ==")
    print(
        three[
            [
                "label",
                "mean_auroc_over_rbps",
                "mean_predicted_positive",
                "experiments_sig_below_chance",
                "experiments_sig_above_chance",
                "rho_auroc_vs_predicted_positive",
                "rho_predpos_vs_training_pos_share",
            ]
        ].to_string(index=False)
    )

    def associations(sub: pd.DataFrame, run: str, scope: str) -> pd.DataFrame:
        out = []
        for feature, (block, description) in FEATURES.items():
            if feature not in sub.columns:
                continue
            result = statlib.spearman_rbp(
                sub,
                feature,
                outcome="auroc",
                n_boot=settings.n_boot,
                n_perm=settings.n_perm,
                rng=rng,
                min_units=minimum.spearman_rbp,
                ci_percentiles=ci,
            )
            result.update({"run": run, "scope": scope, "block": block, "description": description})
            out.append(result)
        result_frame = pd.DataFrame(out)
        result_frame["q_bh"] = statlib.bh(result_frame["p_perm"])  # BH within run x scope
        return result_frame

    assoc = []
    for run in primary:
        assoc.append(associations(rbp_table[rbp_table["run"] == run], run, "all_RBPs"))
        for cell_line in cfg.data.cell_lines:
            sub = df[(df["run"] == run) & (df["cell_line"] == cell_line)]
            assoc.append(associations(sub, run, cell_line))
    for run in lengths:
        if run not in primary:
            assoc.append(associations(rbp_table[rbp_table["run"] == run], run, "all_RBPs"))
    assoc = pd.concat(assoc, ignore_index=True)
    assoc.to_csv(tables_dir / "T2_associations_rbp_level.csv", index=False)

    main = assoc[(assoc["scope"] == "all_RBPs") & (assoc["run"].isin(primary))]
    index = ["block", "feature", "description"]
    rho = main.pivot_table(index=index, columns="run", values="rho", observed=True)
    q = main.pivot_table(index=index, columns="run", values="q_bh", observed=True)
    summary = rho.copy()
    summary["n_runs_q<0.05"] = (q < settings.q_threshold).sum(axis=1)
    summary["mean_rho"] = rho.mean(axis=1)
    summary = summary.sort_values("n_runs_q<0.05", ascending=False)
    summary.to_csv(tables_dir / "T3_association_summary.csv")
    print("\n== Associations with AUROC at RBP level, significant in >=2 of 4 primary arms ==")
    print(summary[summary["n_runs_q<0.05"] >= 2].round(3).to_string())

    category_rows, group_rows = [], []
    for run in primary:
        per_rbp = rbp_table[rbp_table["run"] == run]
        for column, (block, description) in CATEGORICAL.items():
            result = statlib.group_permutation(
                per_rbp,
                column,
                outcome="auroc",
                n_perm=settings.n_perm,
                rng=rng,
                min_group=minimum.group,
                min_total=minimum.group_total,
            )
            if result is None:
                continue
            category_rows.append(
                {
                    "run": run,
                    "variable": column,
                    "block": block,
                    "description": description,
                    "k_groups": result["k_groups"],
                    "n_rbps": result["n_rbps"],
                    "eta_squared": result["eta_squared"],
                    "p_perm": result["p_perm"],
                }
            )
            group_rows.append(result["groups"].assign(run=run, variable=column))
    categorical = pd.DataFrame(category_rows)
    categorical["q_bh"] = statlib.bh(categorical["p_perm"])
    categorical.to_csv(tables_dir / "T4_categorical_permutation.csv", index=False)
    pd.concat(group_rows, ignore_index=True).to_csv(tables_dir / "T4b_group_means.csv", index=False)
    print("\n== Permutation tests on protein families and similarity clusters ==")
    print(categorical.round(4).to_string(index=False))

    paired_rows = []
    first_cell, second_cell = cfg.data.cell_lines
    for run in primary + [r for r in lengths if r not in primary]:
        experiments = df[df["run"] == run][["rbp", "cell_line", "auroc"]]
        wide = experiments.pivot_table(
            index="rbp", columns="cell_line", values="auroc", observed=True
        ).dropna()
        result = statlib.boot_mean_diff(
            wide[first_cell].to_numpy(),
            wide[second_cell].to_numpy(),
            n_boot=settings.n_boot,
            rng=rng,
            min_units=minimum.mean_diff,
            ci_percentiles=ci,
            paired=True,
        )
        if result:
            result.update(
                {
                    "run": run,
                    "comparison": f"{first_cell} minus {second_cell}, paired within RBP",
                    "n_rbps_both": len(wide),
                    "spearman_between_cells": statlib.spearman(
                        wide[first_cell].to_numpy(), wide[second_cell].to_numpy(), minimum.spearman
                    )[0],
                }
            )
            paired_rows.append(result)
    cells = pd.DataFrame(paired_rows)
    cells["q_bh"] = statlib.bh(cells["p"])
    cells.to_csv(tables_dir / "T5_cell_line_paired.csv", index=False)
    print("\n== Cell line, paired within RBP ==")
    print(
        cells[
            [
                "run",
                "n_rbps_both",
                "diff",
                "ci_low",
                "ci_high",
                "p",
                "q_bh",
                "spearman_between_cells",
            ]
        ]
        .round(4)
        .to_string(index=False)
    )

    record = {
        "primary_runs": primary,
        "window_length_runs": lengths,
        "n_features_continuous": len(FEATURES),
        "n_features_categorical": len(CATEGORICAL),
        "seed": settings.seed,
        "n_boot": settings.n_boot,
        "n_perm": settings.n_perm,
    }
    (data_dir / "04_settings.json").write_text(json.dumps(record, indent=1))
    print("\ndone")
