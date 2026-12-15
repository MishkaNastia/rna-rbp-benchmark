"""Per-experiment (RBP x cell line) dataset and assay metadata from the rbpkit build reports.

These are the experimental characteristics no existing analysis used: replicate
reproducibility, the crosslink read-count distribution, crosslink density, the
positive/negative composition difference, the negative-sampling yield and split homology.
Nothing is recomputed from sequence; every field is read from the ``rep1_report.json`` written
when the dataset was built.
"""

from __future__ import annotations

import json
from collections.abc import Sequence
from pathlib import Path

import numpy as np
import pandas as pd
from omegaconf import DictConfig

#: Regions of the source crosslinks whose share the report gives.
SOURCE_REGIONS = ("intron", "CDS", "three_prime_UTR", "five_prime_UTR")


def score_quantiles(
    labels: Sequence[object], counts: Sequence[float], quantiles: Sequence[float]
) -> dict[str, float]:
    """Quantiles of an experiment's crosslink read-count distribution, from its histogram.

    Parameters
    ----------
    labels : sequence
        Score values as strings. The last may be an open bin such as ``"10+"``, which is read
        as its lower edge, so a quantile above that edge is truncated to it.
    counts : sequence of float
        Number of crosslinks in each bin.
    quantiles : sequence of float
        Quantiles to report, e.g. ``(0.5, 0.75, 0.9)``.

    Returns
    -------
    dict
        ``score_q<percent>`` per quantile, plus ``score_mean`` and ``score_frac_gt1``.
    """
    values, weights = [], []
    for label, count in zip(labels, counts):
        try:
            value = float(str(label).rstrip("+"))
        except ValueError:
            continue
        values.append(value)
        weights.append(float(count))
    if not values:
        return {f"score_q{int(q * 100)}": np.nan for q in quantiles} | {
            "score_mean": np.nan,
            "score_frac_gt1": np.nan,
        }
    value_array = np.asarray(values)
    weight_array = np.asarray(weights)
    order = np.argsort(value_array)
    value_array, weight_array = value_array[order], weight_array[order]
    cumulative = np.cumsum(weight_array) / weight_array.sum()
    out = {
        f"score_q{int(q * 100)}": float(value_array[np.searchsorted(cumulative, q)])
        for q in quantiles
    }
    out["score_mean"] = float((value_array * weight_array).sum() / weight_array.sum())
    out["score_frac_gt1"] = float(weight_array[value_array > 1].sum() / weight_array.sum())
    return out


def _experiment_record(
    report: dict[str, object], rbp: str, cell_line: str, quantiles: Sequence[float]
) -> dict[str, object]:
    """Every metadata field of one experiment, read from its rbpkit report."""
    rec: dict[str, object] = {"rbp": rbp, "cell_line": cell_line}

    # Replicate reproducibility, on the full raw site sets before downsampling.
    overlap = (report.get("replicate_overlap") or {}).get(rbp) or {}
    rec["n_replicates"] = overlap.get("n_replicates", np.nan)
    rec["rep_jaccard"] = overlap.get("jaccard", np.nan)
    per_replicate = overlap.get("sites_per_replicate") or []
    rec["rep1_sites"] = per_replicate[0] if per_replicate else np.nan
    rec["rep_sites_min"] = min(per_replicate) if per_replicate else np.nan
    pairs = overlap.get("pairs") or []
    if pairs:
        first = pairs[0]
        rec["rep_frac_a_in_b"] = first.get("frac_a_in_b", np.nan)
        rec["rep_frac_b_in_a"] = first.get("frac_b_in_a", np.nan)
        rec["rep_frac_shared_mean"] = np.nanmean(
            [first.get("frac_a_in_b", np.nan), first.get("frac_b_in_a", np.nan)]
        )
    else:
        rec["rep_frac_a_in_b"] = rec["rep_frac_b_in_a"] = rec["rep_frac_shared_mean"] = np.nan

    distribution = report.get("score_distribution") or {}
    rec.update(
        score_quantiles(
            distribution.get("labels") or [], distribution.get("counts") or [], quantiles
        )
    )

    original = report.get("original") or {}
    stats = original.get("descriptive_stats") or {}
    rec["total_positions"] = stats.get("total_positions", np.nan)
    rec["genes_with_positives"] = stats.get("total_genes_with_positives", np.nan)
    per_gene = stats.get("positions_per_gene") or {}
    rec["xl_per_gene_median"] = per_gene.get("median", np.nan)
    rec["xl_per_gene_mean"] = per_gene.get("mean", np.nan)
    rec["xl_per_gene_max"] = per_gene.get("max", np.nan)

    regions = original.get("region_distribution") or {}
    for region in SOURCE_REGIONS:
        rec[f"src_pct_{region}"] = (regions.get(region) or {}).get("pct", np.nan)

    # Composition difference between positives and negatives, on the 50 nt windows the report
    # summarises: how much of the label contrast is composition rather than binding.
    composition = ((report.get("downsampled") or {}).get("window_composition")) or {}
    positives = composition.get("positives") or {}
    negatives = composition.get("negatives") or {}
    rec["gc_pos"] = positives.get("gc_pooled", np.nan)
    rec["gc_neg"] = negatives.get("gc_pooled", np.nan)
    rec["gc_pos_minus_neg"] = (
        rec["gc_pos"] - rec["gc_neg"]
        if pd.notna(rec["gc_pos"]) and pd.notna(rec["gc_neg"])
        else np.nan
    )
    base_pos = positives.get("base_fraction") or {}
    base_neg = negatives.get("base_fraction") or {}
    if base_pos and base_neg:
        # Total variation distance between the two base compositions.
        rec["base_comp_tvd"] = 0.5 * sum(
            abs(base_pos.get(b, 0) - base_neg.get(b, 0)) for b in "ACGT"
        )
    else:
        rec["base_comp_tvd"] = np.nan
    rec["n_sites_downsampled_pos"] = positives.get("n_sites", np.nan)

    sampling = (report.get("negative_sampling") or [{}])[0]
    rec["neg_target"] = sampling.get("n_negatives_target", np.nan)
    rec["neg_sampled"] = sampling.get("n_negatives_sampled", np.nan)
    rec["neg_yield"] = (
        rec["neg_sampled"] / rec["neg_target"]
        if pd.notna(rec["neg_target"]) and rec["neg_target"]
        else np.nan
    )

    leakage = report.get("split_leakage") or {}
    rec["n_gene_groups"] = leakage.get("n_groups", np.nan)
    rec["n_cross_split_links"] = leakage.get("n_cross_split_links", np.nan)
    rec["n_links"] = leakage.get("n_links", np.nan)
    rec["cross_split_link_frac"] = (
        rec["n_cross_split_links"] / rec["n_links"] if rec["n_links"] else np.nan
    )
    homologs = (leakage.get("genes_with_homolog_in_train") or {}).get("test") or {}
    rec["test_genes_with_train_homolog"] = homologs.get("n", np.nan)
    rec["test_genes"] = homologs.get("of", np.nan)
    rec["test_homolog_frac"] = (
        homologs.get("n", np.nan) / homologs.get("of") if homologs.get("of") else np.nan
    )
    return rec


def experiment_metadata(cfg: DictConfig) -> None:
    """Harvest the per-experiment metadata of every RBP x cell line into one table.

    Parameters
    ----------
    cfg : omegaconf.DictConfig
        Composed ``conf/heterogeneity.yaml``. Reads ``paths.clip_dir``, writes
        ``experiment_metadata.csv`` to ``paths.heterogeneity_data_dir``.
    """
    settings = cfg.heterogeneity
    quantiles = list(settings.score_quantiles)
    out_dir = Path(cfg.paths.heterogeneity_data_dir)

    rows = []
    for cell_dir in sorted(Path(cfg.paths.clip_dir).glob("eCLIP_*")):
        cell_line = cell_dir.name.replace("eCLIP_", "")
        for rbp_dir in sorted(p for p in cell_dir.glob("*") if p.is_dir()):
            report_file = rbp_dir / "rep1_report.json"
            if not report_file.exists():
                continue
            report = json.loads(report_file.read_text())
            rows.append(_experiment_record(report, rbp_dir.name, cell_line, quantiles))

    df = pd.DataFrame(rows)
    out_dir.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_dir / "experiment_metadata.csv", index=False)
    print("experiments:", len(df))
    print(
        df[
            [
                "rbp",
                "cell_line",
                "rep_jaccard",
                "rep_frac_shared_mean",
                "score_q50",
                "score_frac_gt1",
                "total_positions",
                "xl_per_gene_median",
                "gc_pos_minus_neg",
                "neg_yield",
                "test_homolog_frac",
            ]
        ]
        .describe()
        .T.to_string()
    )
    print("\nmissing per column:")
    print(df.isna().sum()[lambda s: s > 0].to_string())
