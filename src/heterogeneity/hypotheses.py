"""The comprehensive hypothesis table, the confounder-adjusted associations and the ranking.

Every row carries its own sample sizes and the provenance of its numbers: rows marked
"confirmatory" quote a saved result from P3/P4/P5 of the failure analysis on a new unit of
analysis, rows marked "exploratory" are the first test of that hypothesis.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from omegaconf import DictConfig

from src.heterogeneity import statlib

#: One hypothesis per entry: variable, block, hypothesis, biological rationale, confounders to
#: adjust for, and where the existing evidence for it is (or that there is none).
HYPOTHESES = [
    # ---- RNA
    (
        "log_gene_length_mean",
        "RNA",
        "Longer pre-mRNAs are harder",
        (
            "A long intronic pre-mRNA puts the crosslink in a window of mostly unrelated sequence "
            "and pushes the input far outside the short, mature RNAs CORAL was trained on."
        ),
        ["frac_intron", "repeat_fraction_mean", "composition_training_pos"],
        "P4 strata source_length; P5 gene_length odds ratio",
    ),
    (
        "log_region_length_mean",
        "RNA",
        "Longer host regions are harder",
        (
            "Short regions (UTRs, exons) constrain where a site can be, so a model with only "
            "coarse positional information can still rank within them."
        ),
        ["frac_intron", "log_gene_length_mean"],
        "P4 strata region_length",
    ),
    (
        "retained_fraction_mean",
        "RNA",
        "Covering more of the RNA helps",
        (
            "CORAL scored whole transcripts in training; a window covering most of the RNA is "
            "closer to that input distribution."
        ),
        ["log_gene_length_mean"],
        "P4 strata retained_fraction",
    ),
    (
        "frac_intron",
        "RNA",
        "Intronic sites are harder",
        "Introns are repeat-rich, AT-rich and absent from CORAL's mature-RNA training set.",
        ["repeat_fraction_mean", "log_gene_length_mean"],
        "P4 region strata (intron 0.46-0.49)",
    ),
    (
        "frac_cds",
        "RNA",
        "CDS sites are easier",
        (
            "Coding sequence is constrained, GC-richer and resembles the mature transcripts in "
            "training."
        ),
        ["repeat_fraction_mean"],
        "P4 region strata",
    ),
    (
        "frac_utr3",
        "RNA",
        "3'UTR sites are easier",
        (
            "3'UTRs host most sequence-specific regulatory binding and are well represented in "
            "interaction databases."
        ),
        ["repeat_fraction_mean"],
        "P4 region strata",
    ),
    (
        "frac_utr5",
        "RNA",
        "5'UTR sites are easier",
        "5'UTRs are short, GC-rich and structured, the regime where the models score best.",
        ["gc_mean"],
        "P4 region strata (0.62-0.68)",
    ),
    (
        "frac_protein_coding",
        "RNA",
        "Biotype matters",
        "Non-coding genes differ in length, composition and database coverage.",
        ["log_gene_length_mean"],
        "P4 strata gene_type",
    ),
    (
        "gc_mean",
        "RNA",
        "GC content drives the ranking",
        (
            "GC alone separates these positives from these negatives (AUROC 0.58-0.59), so any "
            "model sensitive to composition inherits that signal."
        ),
        ["frac_intron", "repeat_fraction_mean"],
        "P4 strata gc; GC-only baseline 0.58-0.59",
    ),
    (
        "gc_gap",
        "RNA",
        "The positive-negative GC gap drives the ranking",
        (
            "The matching did not control composition; where positives are GC-richer than their "
            "controls, a composition-sensitive model is right for the wrong reason."
        ),
        ["repeat_fraction_gap"],
        "P5 gc_diff odds ratio",
    ),
    (
        "entropy_mean",
        "RNA",
        "Low-complexity sequence is harder",
        "Low-entropy windows carry little sequence information for either encoder.",
        ["repeat_fraction_mean"],
        "P4 continuous entropy",
    ),
    (
        "dust_mean",
        "RNA",
        "Low-complexity (DUST) sequence is harder",
        "DUST flags the simple repeats that dominate intronic negatives.",
        ["repeat_fraction_mean"],
        "P4 continuous dust; P5 dust_diff is the strongest pair term",
    ),
    (
        "dust_gap",
        "RNA",
        "The positive-negative complexity gap drives the ranking",
        (
            "If the control is the simpler sequence, a complexity-sensitive model ranks it lower "
            "without seeing the binding site."
        ),
        ["repeat_fraction_gap"],
        "P5 dust_diff",
    ),
    (
        "repeat_fraction_mean",
        "RNA",
        "Repeat-rich windows are harder",
        "Repeats are over-represented among negatives and absent from CORAL's training RNAs.",
        ["frac_intron", "log_gene_length_mean"],
        "P4 repeat strata 0.44-0.46; dropping repeat-rich negatives +0.048/+0.065",
    ),
    (
        "repeat_fraction_gap",
        "RNA",
        "The positive-negative repeat gap drives the ranking",
        "Same confound as composition, in the repeat channel.",
        ["gc_gap"],
        "P5 repeat_fraction_diff",
    ),
    (
        "longest_homopolymer_mean",
        "RNA",
        "Homopolymers are harder",
        "Homopolymer runs tokenise degenerately in both DNABERT-2 and the RNA encoders.",
        ["repeat_fraction_mean"],
        "P4 continuous longest_homopolymer",
    ),
    (
        "relative_position_mean",
        "RNA",
        "Position within the gene matters",
        "5' and 3' ends differ in composition, annotation quality and read coverage.",
        ["frac_intron"],
        "P4 strata relative_position",
    ),
    (
        "splice_distance_mean",
        "RNA",
        "Distance to splice junctions matters",
        (
            "Many eCLIP RBPs are spliceosomal; proximity to a junction is both biology and an "
            "annotation artefact."
        ),
        ["frac_intron"],
        "P4 strata splice_distance",
    ),
    (
        "splice_in_window_mean",
        "RNA",
        "A junction inside the window helps",
        (
            "A junction gives an exon-intron composition contrast that a composition-sensitive "
            "model can use."
        ),
        ["frac_intron"],
        "P5 splice_in_window_diff",
    ),
    (
        "boundary_distance_mean",
        "RNA",
        "Distance to the transcript boundary matters",
        ("Windows near gene ends are shifted by the window builder and sit in different sequence."),
        ["log_gene_length_mean"],
        "P4 strata boundary_distance",
    ),
    # ---- RNA similarity to training
    (
        "rna_identity_pos",
        "RNA-similarity",
        "RNA identity to training sequences helps",
        (
            "If the window aligns to an RNA CORAL was trained on, the model may be recalling "
            "a pair rather than generalising."
        ),
        ["log_gene_length_mean"],
        "P3: windows inside a training RNA pool at 0.59-0.67 (1,382 sites)",
    ),
    (
        "rna_coverage_pos",
        "RNA-similarity",
        "Alignment coverage by a training RNA helps",
        "Coverage, not identity alone, says how much of the input the model has seen before.",
        ["log_gene_length_mean"],
        "P3 rna_window_coverage",
    ),
    (
        "rna_verbatim_coverage_pos",
        "RNA-similarity",
        "Verbatim training coverage helps",
        "A 100%-identity overlap is the cleanest form of training familiarity.",
        ["log_gene_length_mean", "repeat_fraction_mean"],
        "P3; P5 rna_window_verbatim_cov_diff (one of the strongest pair terms)",
    ),
    (
        "composition_training_pos",
        "RNA-similarity",
        "4-mer similarity to training RNAs helps",
        "Composition similarity is the weak, diffuse version of training familiarity.",
        ["gc_mean", "frac_intron"],
        "P5 composition_training_diff",
    ),
    # ---- protein
    (
        "log_protein_length",
        "Protein",
        "Protein length matters",
        "ESM-2 pooling degrades for long proteins and CORAL truncates at 1,250 aa.",
        ["n_rbd_domains"],
        "not previously tested against AUROC",
    ),
    (
        "max_identity",
        "Protein",
        "Protein identity to training proteins helps",
        (
            "A protein CORAL has seen should be better conditioned, if the model uses the protein "
            "for anything beyond a prior."
        ),
        ["log1p_train_pairs"],
        "P3: exact protein match changes the positive rate by +0.19-+0.26 but not AUROC",
    ),
    (
        "closest_qcov",
        "Protein",
        "Alignment coverage to the closest training protein helps",
        "Partial-domain hits may not transfer the conditioning that a full-length hit would.",
        ["max_identity"],
        "P3 closest_qcov",
    ),
    (
        "n_similar_30",
        "Protein",
        "Many similar training proteins help",
        "Density of neighbours in training, not just the single best hit.",
        ["max_identity"],
        "P3",
    ),
    (
        "n_rbd_domains",
        "Protein",
        "More RNA-binding domains help",
        (
            "Multi-domain RBPs have more sequence-specific, higher-affinity binding, which should "
            "be easier to predict."
        ),
        ["log_protein_length"],
        "never tested",
    ),
    (
        "n_rbd_distinct",
        "Protein",
        "Domain diversity helps",
        "Distinct domain families imply composite specificity.",
        ["n_rbd_domains"],
        "never tested",
    ),
    (
        "has_rbd",
        "Protein",
        "Having any annotated RBD helps",
        "Proteins with no canonical RBD often crosslink indirectly, giving noisier labels.",
        ["log_protein_length"],
        "never tested against AUROC",
    ),
    (
        "log1p_train_pairs",
        "Protein",
        "Training frequency changes performance",
        ("Frequently seen proteins have the strongest learned prior, which may crowd out the RNA."),
        ["max_identity"],
        "P3/P5 train_pairs",
    ),
    (
        "exact_pos_fraction",
        "Protein",
        "The protein's training positive share hurts AUROC",
        (
            "A protein that was mostly positive in training gets a high score everywhere, which "
            "cannot rank sites and can invert the ranking."
        ),
        ["log1p_train_pairs"],
        "P3: rho(pos share, AUROC) -0.24 to -0.52; rho(pos share, predicted positive) 0.69-0.73",
    ),
    (
        "family_pos_fraction",
        "Protein",
        "The family's training positive share hurts AUROC",
        (
            "The same prior at family level, which is what a model generalising by homology would "
            "use."
        ),
        ["exact_pos_fraction"],
        "P3 family_pos_fraction",
    ),
    # ---- motif
    (
        "has_motif",
        "Pair/motif",
        "Having a known motif helps",
        "A sequence-specific RBP should be the easiest case for a sequence model.",
        ["n_rbd_domains"],
        "P4: per-RBP motif strength does not predict AUROC (q > 0.4)",
    ),
    (
        "motif_site_max_pos",
        "Pair/motif",
        "Motif strength at the crosslink helps",
        "If the model reads the motif, stronger motifs should give better ranking.",
        ["has_motif"],
        "P4 motif_site_max; P5 motif_site_max_diff null",
    ),
    (
        "motif_site_max_gap",
        "Pair/motif",
        "The positive-negative motif gap helps",
        ("The matched control may also contain the motif, which removes the discriminative value."),
        ["gc_gap"],
        "P5 motif_site_max_diff",
    ),
    # ---- experimental
    (
        "rep_jaccard",
        "Experimental",
        "Reproducible experiments are easier",
        (
            "An experiment whose two replicates agree has less label noise, so its positives "
            "should be more learnable."
        ),
        ["log_total_positions"],
        "never tested",
    ),
    (
        "rep_frac_shared_mean",
        "Experimental",
        "Replicate agreement is easier",
        "Same hypothesis, asymmetry-free version of the overlap.",
        ["log_total_positions"],
        "never tested",
    ),
    (
        "score_frac_gt1",
        "Experimental",
        "Multi-read crosslinks are easier",
        (
            "Single-read crosslinks include PCR and mapping noise; deeper sites are more likely "
            "real."
        ),
        ["log_total_positions"],
        "P4 xl_reads_in_window at site level, not per experiment",
    ),
    (
        "log_xl_reads_pos",
        "Experimental",
        "Read depth at the site helps",
        "Read count is the direct evidence that the site was crosslinked.",
        ["xl_in_window_pos"],
        "P4 continuous xl_reads_in_window (label AUC 0.951)",
    ),
    (
        "xl_in_window_pos",
        "Experimental",
        "Local crosslink density helps",
        (
            "A dense crosslink cluster is a real binding region rather than a single stochastic "
            "event."
        ),
        ["log_total_positions"],
        "P4 continuous xl_in_window",
    ),
    (
        "log_xl_nearest_neg",
        "Experimental",
        "Negatives far from crosslinks are easier",
        (
            "A control 513 nt from a crosslink may still be bound; pushing it further makes the "
            "label contrast real, and also makes it a different kind of sequence."
        ),
        ["repeat_fraction_mean"],
        "P4: keeping only negatives >=2 kb away gives +0.026 to +0.047",
    ),
    (
        "gc_pos_minus_neg",
        "Experimental",
        "The experiment's composition confound drives AUROC",
        (
            "The per-experiment GC gap between classes measures how much of the label is "
            "composition."
        ),
        ["repeat_fraction_gap"],
        "GC-only baseline 0.58-0.59, not per experiment",
    ),
    (
        "base_comp_tvd",
        "Experimental",
        "Base-composition distance between classes drives AUROC",
        "A multi-base version of the same confound.",
        ["gc_pos_minus_neg"],
        "never tested",
    ),
    (
        "log_n_sites",
        "Experimental",
        "More evaluated sites change AUROC",
        (
            "Sample size per experiment should not change the estimand, only its precision; an "
            "association would point to a selection effect."
        ),
        ["log_total_positions"],
        "never tested",
    ),
    (
        "n_genes",
        "Experimental",
        "More contributing genes change AUROC",
        ("Gene diversity governs how much of the ranking is between-gene rather than within-gene."),
        ["log_n_sites"],
        "never tested",
    ),
    (
        "neg_yield",
        "Experimental",
        "Negative-sampling yield matters",
        "A low yield means the matching had to accept worse controls.",
        ["log_total_positions"],
        "never tested",
    ),
    (
        "frac_unambiguous",
        "Experimental",
        "Matching cleanliness matters",
        "Experiments where most positives have exactly one control have the cleanest contrast.",
        ["log_n_sites"],
        "never tested",
    ),
    (
        "test_homolog_frac",
        "Experimental",
        "Split homology leakage matters",
        (
            "Homologous genes across the split would inflate any supervised comparison; for a "
            "zero-shot model it should be irrelevant."
        ),
        ["log_gene_length_mean"],
        "never tested",
    ),
]

#: The embedding hypothesis, added when the embedding-distance stage has run.
EMBEDDING_HYPOTHESIS = (
    "emb_cos_nearest_train",
    "Pair/embedding",
    "Embedding-space closeness to a training protein helps",
    (
        "Distance in CORAL's own ESM-2 space is the representation-level version of sequence "
        "familiarity and may capture what blastp identity misses."
    ),
    ["max_identity"],
    "never tested",
)

#: The two categorical hypotheses: block, hypothesis, rationale, existing evidence.
CATEGORICAL_HYPOTHESES = {
    "rbd_family_main": (
        "Protein",
        "RNA-binding-domain family explains AUROC",
        (
            "Homologous RBPs bind similar motifs, so family should group performance if the model "
            "uses protein identity biologically."
        ),
        "E13 (unsaved) reported similar AUROC across paralog families",
    ),
    "identity_group": (
        "Protein",
        "Similarity cluster to training proteins explains AUROC",
        (
            "Clusters, not single best hits, are how CORAL's own MMseqs2-based splits define "
            "familiarity."
        ),
        "P3 rbp_groups by identity band",
    ),
}

METHOD = (
    "Spearman of AUROC on the variable across RBPs (one value per RBP, cell lines averaged); "
    "95% CI by bootstrap over RBPs; permutation p over RBPs; BH-FDR within arm over all "
    "variables; tertile contrast by RBP bootstrap"
)
CATEGORICAL_METHOD = (
    "One-way permutation test over RBP groups (between-group sum of squares, 10,000 "
    "permutations of AUROC across RBPs); groups with fewer than 3 RBPs pooled; BH-FDR over arms"
)
GRADE_ORDER = {
    "Strong": 0,
    "Moderate": 1,
    "Weak": 2,
    "Very weak": 3,
    "None (no association detected)": 4,
}


def format_ci(low: float, high: float, digits: int = 3) -> str:
    """Bootstrap interval as ``[+x, +y]``, or empty when either bound is missing."""
    if pd.isna(low) or pd.isna(high):
        return ""
    return f"[{low:+.{digits}f}, {high:+.{digits}f}]"


def format_p(p: float) -> str:
    """A p- or q-value, with values below the resolution of the permutation reported as such."""
    if pd.isna(p):
        return ""
    return "< 1e-4" if p < 1e-4 else f"{p:.4f}"


def hypotheses(cfg: DictConfig) -> None:
    """Adjust every association for its confounders and rank the hypotheses by evidence.

    Parameters
    ----------
    cfg : omegaconf.DictConfig
        Composed ``conf/heterogeneity.yaml``. Reads the RBP-level table and ``T2``, ``T4``,
        ``T10`` and ``T11``, writes ``T12_partial_correlations.csv`` and
        ``MASTER_TABLE_hypotheses.csv`` to ``paths.heterogeneity_tables_dir``.
    """
    settings = cfg.heterogeneity
    grading = settings.hypotheses
    minimum = settings.min_units
    ci = list(settings.ci_percentiles)
    primary = list(settings.primary_runs)
    lengths = list(settings.length_runs)
    q_threshold = settings.q_threshold
    rng = np.random.default_rng(settings.seed)
    data_dir = Path(cfg.paths.heterogeneity_data_dir)
    tables_dir = Path(cfg.paths.heterogeneity_tables_dir)

    rbp = pd.read_csv(data_dir / "rbp_level_table.csv")
    distances = data_dir / "protein_embedding_distances.csv"
    if distances.exists():
        rbp = rbp.merge(pd.read_csv(distances), on="rbp", how="left")
    assoc = pd.read_csv(tables_dir / "T2_associations_rbp_level.csv")
    contrasts = pd.read_csv(tables_dir / "T10_tertile_contrasts.csv")
    categorical = pd.read_csv(tables_dir / "T4_categorical_permutation.csv")
    embedding_file = tables_dir / "T11_embedding_distance.csv"
    embedding = pd.read_csv(embedding_file) if embedding_file.exists() else None

    catalogue = list(HYPOTHESES)
    if embedding is not None:
        catalogue.append(EMBEDDING_HYPOTHESIS)

    partial_rows = []
    for feature, _, _, _, controls, _ in catalogue:
        for run in primary:
            per_run = rbp[rbp["run"] == run]
            if feature not in per_run.columns:
                continue
            present = [c for c in controls if c in per_run.columns and c != feature]
            if not present:
                continue
            result = statlib.partial_spearman(
                per_run,
                feature,
                "auroc",
                present,
                n_boot=settings.partial_n_boot,
                rng=rng,
                min_units=minimum.partial,
                ci_percentiles=ci,
            )
            if result:
                result.update({"run": run, "feature": feature})
                partial_rows.append(result)
    partial = pd.DataFrame(partial_rows)
    partial.to_csv(tables_dir / "T12_partial_correlations.csv", index=False)
    print("partial correlations:", len(partial))

    rows = []
    for feature, block, hypothesis, rationale, controls, existing in catalogue:
        arms = assoc[
            (assoc["feature"] == feature)
            & (assoc["scope"] == "all_RBPs")
            & (assoc["run"].isin(primary))
        ]
        if embedding is not None and feature.startswith("emb_") and "description" in embedding:
            arms = embedding[
                (embedding["description"] == feature) & (embedding["run"].isin(primary))
            ]
        if arms.empty:
            continue
        n_sig = int((arms["q_bh"] < q_threshold).sum())

        # Replication across cell lines: same sign everywhere and significant in at least two
        # of the eight cell-line fits.
        cells = {
            cell: assoc[
                (assoc["feature"] == feature)
                & (assoc["scope"] == cell)
                & (assoc["run"].isin(primary))
            ]
            for cell in cfg.data.cell_lines
        }
        signs = [np.sign(frame["rho"].mean()) for frame in cells.values()]
        same_sign_cells = (
            all(not frame.empty for frame in cells.values())
            and len(set(signs)) == 1
            and signs[0] == np.sign(arms["rho"].mean())
        )
        cells_sig = int(sum((frame["q_bh"] < q_threshold).sum() for frame in cells.values()))

        # Replication across window lengths, released arm only.
        window = assoc[
            (assoc["feature"] == feature)
            & (assoc["scope"] == "all_RBPs")
            & (assoc["run"].isin(lengths))
        ]
        window_same_sign = (
            not window.empty
            and (np.sign(window["rho"]) == np.sign(arms["rho"].mean())).mean()
            >= grading.sign_replication_fraction
        )

        # Does the sign survive dropping any single RBP?
        loo_stable = (
            bool(
                (
                    (np.sign(arms["loo_min"]) == np.sign(arms["loo_max"]))
                    & (np.sign(arms["loo_min"]) == np.sign(arms["rho"]))
                ).all()
            )
            if "loo_min" in arms.columns
            else False
        )

        adjusted = partial[(partial["feature"] == feature) & (partial["run"].isin(primary))]
        adjusted_survives = bool(
            (not adjusted.empty)
            and ((adjusted["ci_low"] > 0) | (adjusted["ci_high"] < 0)).sum() >= max(1, n_sig - 1)
        )

        contrast = contrasts[(contrasts["feature"] == feature) & (contrasts["run"].isin(primary))]
        score = sum(
            [
                n_sig >= len(primary) - 1,
                same_sign_cells and cells_sig >= grading.min_cell_line_fits,
                bool(window_same_sign),
                loo_stable,
                adjusted_survives,
            ]
        )
        if n_sig == 0:
            grade = "None (no association detected)"
        elif score >= grading.evidence_score_strong and n_sig >= len(primary) - 1:
            grade = "Strong"
        elif score >= grading.evidence_score_moderate:
            grade = "Moderate"
        elif score >= 1:
            grade = "Weak"
        else:
            grade = "Very weak"
        analysis_type = (
            "confirmatory (replication of a saved P3/P4/P5 result on a new unit)"
            if "never tested" not in existing and "not previously" not in existing
            else "exploratory (first test)"
        )

        mean_rho = arms["rho"].mean()
        interpretation = []
        if n_sig == 0:
            interpretation.append("No association with AUROC survives correction in any arm.")
        else:
            interpretation.append(
                f"AUROC {'rises' if mean_rho > 0 else 'falls'} with this variable in "
                f"{n_sig}/{len(primary)} arms (mean rho {mean_rho:+.2f})."
            )
        if not contrast.empty:
            interpretation.append(
                f"Top vs bottom tertile: {contrast['baseline_auroc_low_tertile'].mean():.3f} "
                f"-> {contrast['comparison_auroc_high_tertile'].mean():.3f}."
            )
        if n_sig and not adjusted_survives:
            interpretation.append("Does not survive adjustment for " + ", ".join(controls) + ".")
        if n_sig and not loo_stable:
            interpretation.append("Sign is not stable to dropping a single RBP.")
        if n_sig and not same_sign_cells:
            interpretation.append(
                "Sign does not agree between " + " and ".join(cfg.data.cell_lines) + "."
            )

        rows.append(
            {
                "block": block,
                "hypothesis": hypothesis,
                "variable": feature,
                "biological_rationale": rationale,
                "method": METHOD,
                "analysis_type": analysis_type,
                "n_rbps": int(arms["n_rbps"].mean()) if "n_rbps" in arms else np.nan,
                "n_experiments": int(rbp[rbp["run"] == primary[0]]["n_cell_lines"].sum()),
                "n_positives": int(contrast["n_pos_low"].mean() + contrast["n_pos_high"].mean())
                if not contrast.empty
                else np.nan,
                "n_genes": int(contrast["n_genes_low"].mean() + contrast["n_genes_high"].mean())
                if not contrast.empty
                else np.nan,
                "baseline_auroc": round(contrast["baseline_auroc_low_tertile"].mean(), 4)
                if not contrast.empty
                else np.nan,
                "comparison_auroc": round(contrast["comparison_auroc_high_tertile"].mean(), 4)
                if not contrast.empty
                else np.nan,
                "effect_size_spearman_rho": round(mean_rho, 3),
                "effect_size_delta_auroc": round(contrast["delta_auroc_high_minus_low"].mean(), 4)
                if not contrast.empty
                else np.nan,
                "ci95_spearman": format_ci(arms["ci_low"].mean(), arms["ci_high"].mean(), 2),
                "ci95_delta_auroc": format_ci(contrast["ci_low"].mean(), contrast["ci_high"].mean())
                if not contrast.empty
                else "",
                "p_raw_min_over_arms": format_p(arms["p_perm"].min()),
                "q_adjusted_min_over_arms": format_p(arms["q_bh"].min()),
                "arms_significant_of_4": n_sig,
                "replicates_both_cell_lines": bool(
                    same_sign_cells and cells_sig >= grading.min_cell_line_fits
                ),
                "replicates_across_window_lengths": bool(window_same_sign),
                "stable_to_leaving_one_rbp_out": loo_stable,
                "survives_confounder_adjustment": adjusted_survives,
                "potential_confounders": "; ".join(controls),
                "existing_evidence": existing,
                "interpretation": " ".join(interpretation),
                "strength_of_evidence": grade,
                "evidence_score_0_5": score,
            }
        )

    for _, group in categorical.groupby("variable"):
        variable = group["variable"].iloc[0]
        block, hypothesis, rationale, existing = CATEGORICAL_HYPOTHESES[variable]
        n_sig = int((group["q_bh"] < q_threshold).sum())
        rows.append(
            {
                "block": block,
                "hypothesis": hypothesis,
                "variable": variable,
                "biological_rationale": rationale,
                "method": CATEGORICAL_METHOD,
                "analysis_type": "exploratory (first formal test)",
                "n_rbps": int(group["n_rbps"].mean()),
                "n_experiments": grading.categorical_n_experiments,
                "n_positives": np.nan,
                "n_genes": np.nan,
                "baseline_auroc": np.nan,
                "comparison_auroc": np.nan,
                "effect_size_spearman_rho": np.nan,
                "effect_size_delta_auroc": np.nan,
                "ci95_spearman": "",
                "ci95_delta_auroc": "",
                "p_raw_min_over_arms": format_p(group["p_perm"].min()),
                "q_adjusted_min_over_arms": format_p(group["q_bh"].min()),
                "arms_significant_of_4": n_sig,
                "replicates_both_cell_lines": False,
                "replicates_across_window_lengths": False,
                "stable_to_leaving_one_rbp_out": False,
                "survives_confounder_adjustment": False,
                "potential_confounders": (
                    "training frequency; protein length; number of RBPs per group"
                ),
                "existing_evidence": existing,
                "interpretation": (
                    f"eta-squared {group['eta_squared'].mean():.3f} over "
                    f"{int(group['k_groups'].mean())} groups; significant in "
                    f"{n_sig}/{len(primary)} arms."
                ),
                "strength_of_evidence": "None (no association detected)"
                if n_sig == 0
                else ("Moderate" if n_sig >= len(primary) - 1 else "Weak"),
                "evidence_score_0_5": n_sig,
            }
        )

    master = pd.DataFrame(rows)
    master["_grade"] = master["strength_of_evidence"].map(GRADE_ORDER)
    master = master.sort_values(
        ["_grade", "arms_significant_of_4", "effect_size_spearman_rho"],
        ascending=[True, False, True],
    ).drop(columns="_grade")
    master.to_csv(tables_dir / "MASTER_TABLE_hypotheses.csv", index=False)
    print("\nmaster table rows:", len(master))
    print(master["strength_of_evidence"].value_counts().to_string())
    print("\n== Ranking by strength of evidence ==")
    print(
        master[
            [
                "strength_of_evidence",
                "block",
                "hypothesis",
                "effect_size_spearman_rho",
                "ci95_spearman",
                "q_adjusted_min_over_arms",
                "arms_significant_of_4",
                "baseline_auroc",
                "comparison_auroc",
            ]
        ]
        .head(28)
        .to_string(index=False)
    )
