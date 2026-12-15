"""Combine step of P3 (stage 5): similarity to the training sets against performance.

Reads the protein features (:func:`src.failure_analysis.similarity.protein_step`), the site
features (:mod:`src.failure_analysis.similarity_sites`), P2's per-experiment metrics
(``baseline/metrics.csv``) and the feature strata of the RNA similarity
(``features/strata.csv``), and writes under ``<paths.failure_analysis_dir>/similarity/``:

- ``protein_table.csv``: every RBP and training set (exact match, identity, coverage, closest
  training protein, training pairs of the protein and of its similar proteins, Pfam/RBD
  annotation where CORAL's scan has it).
- ``rbp_correlations.csv``: per run, Spearman correlation over RBPs between each protein
  feature and each per-RBP metric (mean over the RBP's cell lines), with a 95 % bootstrap
  interval over RBPs and BH q within the run. The RBP is the unit: protein features do not vary
  within an RBP, so site-level tests would count one RBP thousands of times.
- ``rbp_groups.csv``: per run, metric and protein similarity group (and exact vs not, familiar
  vs not), the mean over RBPs with a t interval; the difference exact - not exact with a
  bootstrap interval over RBPs and the Mann-Whitney p.
- ``gene_overlap.csv``, ``overlap_summary.csv``: genes with a training transcript (Ensembl
  identifier mapped to the gene by GENCODE) and genes holding a training RNA by sequence; the
  sites in them, by label; and whether the training set pairs such an RNA with the RBP's own
  protein (the exact supervised overlap).
- ``joint.csv``: experiment-stratified AUROC and within-experiment TPR / TNR differences of
  RNA-familiar against RNA-unfamiliar sites, separately for RBPs with a familiar and an
  unfamiliar protein (the 2 x 2 of stage 5.3).
- ``figures/`` and ``report.md``.
"""

from __future__ import annotations

import logging
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from omegaconf import DictConfig
from scipy import stats

from src.failure_analysis import figures as fig
from src.failure_analysis import metrics as m
from src.failure_analysis.baseline import baseline_dir, baseline_rbps, run_ids, unify_tables
from src.failure_analysis.features import features_dir, run_arms
from src.failure_analysis.features_combine import _by_run, _ci, _markdown, pooled_strata
from src.failure_analysis.similarity import gene_tables, similarity_dir
from src.failure_analysis.similarity_sites import sites_file
from src.failure_analysis.training import arm_training, training_tables
from src.failure_analysis.transcripts import read_transcripts

log = logging.getLogger(__name__)

#: Per-RBP metrics of P2 related to the protein features.
RBP_METRICS = (
    "auroc",
    "concordance_cell",
    "tpr",
    "tnr",
    "predicted_positive",
    "mean_margin",
    "mean_margin_pos",
    "mean_margin_neg",
    "margin_gap",
)
#: Protein features correlated with the metrics (log1p for counts).
#: P2 metrics shown in the report's per-RBP tables (all of RBP_METRICS are in the CSVs)
REPORT_METRICS = ("auroc", "concordance_cell", "predicted_positive", "tpr", "tnr", "mean_margin")

PROTEIN_FEATURES = {
    "max_identity": None,
    "closest_identity": None,
    "closest_qcov": None,
    "n_similar_familiar": "log1p",
    "exact_n_pos": "log1p",
    "exact_n_neg": "log1p",
    "family_n_pos": "log1p",
    "family_n_neg": "log1p",
    "family_pos_fraction": None,
    "exact_pos_fraction": None,
    "length": "log1p",
}


def rbp_metrics(cfg: DictConfig) -> pd.DataFrame:
    """P2's per-experiment metrics averaged over each RBP's cell lines, per run."""
    table = pd.read_csv(baseline_dir(cfg) / "metrics.csv")
    table = table[table["run"].isin(run_ids(cfg))]
    return table.groupby(["run", "rbp"], as_index=False)[list(RBP_METRICS)].mean()


def protein_table(cfg: DictConfig) -> pd.DataFrame:
    """Protein features of every RBP and training set, with the RBP's sequence key and gene
    (``eval_proteins.parquet``) and the Pfam annotation."""
    folder = similarity_dir(cfg) / "proteins"
    features = pd.read_parquet(folder / "features.parquet")
    domains = pd.read_parquet(folder / "domains.parquet")
    keys = pd.read_parquet(folder / "eval_proteins.parquet", columns=["rbp", "gene", "key"])
    return features.merge(keys, on="rbp", how="left").merge(domains, on="rbp", how="left")


def bootstrap_spearman(
    x: np.ndarray, y: np.ndarray, draws: np.ndarray
) -> tuple[float, float, float, float]:
    """Spearman rho, its p value and a percentile interval over the resampled RBPs ``draws``."""
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 5 or np.ptp(x[ok]) == 0 or np.ptp(y[ok]) == 0:
        return np.nan, np.nan, np.nan, np.nan
    rho, p = stats.spearmanr(x[ok], y[ok])
    reps = []
    for idx in draws:
        xi, yi = x[idx], y[idx]
        good = np.isfinite(xi) & np.isfinite(yi)
        if good.sum() >= 5 and np.ptp(xi[good]) > 0 and np.ptp(yi[good]) > 0:
            reps.append(stats.spearmanr(xi[good], yi[good]).statistic)
    low, high = np.percentile(reps, [2.5, 97.5]) if reps else (np.nan, np.nan)
    return float(rho), float(p), float(low), float(high)


def rbp_correlations(
    cfg: DictConfig, proteins: pd.DataFrame, metrics: pd.DataFrame
) -> pd.DataFrame:
    """Spearman correlations over RBPs between protein features and metrics (module docstring)."""
    by_arm, arms = arm_training(cfg), run_arms(cfg)
    rng = np.random.default_rng(int(cfg.features.seed))
    rows = []
    for run, part in metrics.groupby("run", sort=False):
        training = by_arm[arms[run]]
        joined = part.merge(proteins[proteins["training"] == training], on="rbp", how="left")
        draws = rng.integers(0, len(joined), size=(int(cfg.features.pooled_resamples), len(joined)))
        for feature, transform in PROTEIN_FEATURES.items():
            x = joined[feature].astype(float).to_numpy()
            if transform == "log1p":
                x = np.log1p(np.maximum(x, 0))
            for metric in RBP_METRICS:
                rho, p, low, high = bootstrap_spearman(x, joined[metric].to_numpy(float), draws)
                rows.append(
                    {"run": run, "training": training, "feature": feature, "metric": metric}
                    | {
                        "rbps": int(np.isfinite(x).sum()),
                        "rho": rho,
                        "low": low,
                        "high": high,
                        "p": p,
                    }
                )
    out = pd.DataFrame(rows)
    out["q"] = np.nan
    for _, part in out.groupby("run"):
        out.loc[part.index, "q"] = m.bh_qvalues(part["p"].to_numpy(float))
    return out


def _t_interval(values: np.ndarray, confidence: float) -> tuple[float, float, float]:
    values = values[np.isfinite(values)]
    n = len(values)
    if n == 0:
        return np.nan, np.nan, np.nan
    mean = float(values.mean())
    if n < 2:
        return mean, np.nan, np.nan
    half = stats.t.ppf(0.5 + confidence / 2, n - 1) * values.std(ddof=1) / np.sqrt(n)
    return mean, mean - half, mean + half


def rbp_groups(cfg: DictConfig, proteins: pd.DataFrame, metrics: pd.DataFrame) -> pd.DataFrame:
    """Per-RBP metrics by protein similarity group, and exact / familiar contrasts."""
    by_arm, arms = arm_training(cfg), run_arms(cfg)
    confidence = float(cfg.baseline.confidence)
    rng = np.random.default_rng(int(cfg.features.seed) + 1)
    order = ["<30", "30-60", "60-80", "80-95", "95-100", "exact"]
    rows = []
    for run, part in metrics.groupby("run", sort=False):
        training = by_arm[arms[run]]
        joined = part.merge(proteins[proteins["training"] == training], on="rbp", how="left")
        for metric in RBP_METRICS:
            values = joined[metric].to_numpy(float)
            for grouping, column in (
                ("identity_group", "identity_group"),
                ("exact", "exact_sequence"),
                ("familiar", "familiar"),
            ):
                for group, sub in joined.groupby(column, sort=False):
                    mean, low, high = _t_interval(sub[metric].to_numpy(float), confidence)
                    rows.append(
                        {
                            "run": run,
                            "training": training,
                            "metric": metric,
                            "grouping": grouping,
                            "group": str(group),
                            "order": order.index(str(group))
                            if grouping == "identity_group" and str(group) in order
                            else int(bool(group)),
                            "rbps": len(sub),
                            "mean": mean,
                            "low": low,
                            "high": high,
                        }
                    )
                if grouping == "identity_group":
                    continue
                flag = joined[column].astype(bool).to_numpy()
                a, b = values[flag & np.isfinite(values)], values[~flag & np.isfinite(values)]
                if len(a) >= 3 and len(b) >= 3:
                    diff = a.mean() - b.mean()
                    reps = [
                        rng.choice(a, len(a)).mean() - rng.choice(b, len(b)).mean()
                        for _ in range(int(cfg.features.pooled_resamples))
                    ]
                    low, high = np.percentile(reps, [2.5, 97.5])
                    p = stats.mannwhitneyu(a, b, alternative="two-sided").pvalue
                    rows.append(
                        {
                            "run": run,
                            "training": training,
                            "metric": metric,
                            "grouping": grouping,
                            "group": "difference (yes - no)",
                            "order": 2,
                            "rbps": len(a) + len(b),
                            "mean": float(diff),
                            "low": float(low),
                            "high": float(high),
                            "p": float(p),
                        }
                    )
    out = pd.DataFrame(rows)
    if "p" in out:
        out["q"] = np.nan
        for _, part in out.groupby(["run", "grouping"]):
            ok = part["p"].notna()
            out.loc[part.index[ok], "q"] = m.bh_qvalues(part.loc[ok, "p"].to_numpy(float))
    return out


def gene_overlap(cfg: DictConfig, proteins: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Genes with a training transcript (identifier) or a training RNA (sequence), and sites.

    Returns
    -------
    genes : pandas.DataFrame
        Per training set and gene with any overlap: ``id_rnas`` (training RNAs that are
        transcripts of the gene), their ``id_n_pos``/``id_n_neg``, and the gene-level sequence
        features (``seq_familiar``, ``seq_n_familiar``, ``seq_best_rna_coverage``,
        ``seq_exact``).
    summary : pandas.DataFrame
        Per training set and RBP: sites in genes with a training transcript, by label, and
        how many of those genes the training set pairs with the RBP's own protein (positive,
        negative).
    """
    t = training_tables(cfg)
    rnas = pd.read_parquet(t["rnas"], columns=["key", "ids"])
    pairs = pd.read_parquet(t["pairs"])
    sites = pd.read_parquet(
        unify_tables(cfg)["sites"],
        columns=["site_id", "RBP", "gene_id", "label", f"in_{cfg.baseline.subset}"],
    )
    sites = sites[sites[f"in_{cfg.baseline.subset}"]]
    genes = pd.read_parquet(gene_tables(cfg)["genes"], columns=["gene_id"])
    transcripts, _ = read_transcripts(cfg.paths.gencode_gtf, genes["gene_id"])
    tx_gene = dict(
        zip(transcripts["transcript_id"].str.split(".").str[0], transcripts["gene_id"], strict=True)
    )
    key_genes: dict[str, set[str]] = {}
    for key, ids in zip(rnas["key"], rnas["ids"], strict=True):
        for ident in str(ids).split(";"):
            gene = tx_gene.get(ident.split(".")[0])
            if gene is not None:
                key_genes.setdefault(key, set()).add(gene)
    rows = []
    for training, part in pairs.groupby("training", sort=False):
        counts = part.groupby("rna_key")["label"].agg(["sum", "size"])
        gene_rnas: dict[str, list[str]] = {}
        for key in counts.index:
            for gene in key_genes.get(key, ()):
                gene_rnas.setdefault(gene, []).append(key)
        for gene, keys in gene_rnas.items():
            c = counts.loc[keys]
            rows.append(
                {
                    "training": training,
                    "gene_id": gene,
                    "id_rnas": len(keys),
                    "id_keys": ";".join(sorted(keys)),
                    "id_n_pos": int(c["sum"].sum()),
                    "id_n_neg": int((c["size"] - c["sum"]).sum()),
                }
            )
    id_table = pd.DataFrame(
        rows, columns=["training", "gene_id", "id_rnas", "id_keys", "id_n_pos", "id_n_neg"]
    )
    seq_rows = []
    for rbp in baseline_rbps(cfg):
        table = pd.read_parquet(sites_file(cfg, rbp))
        table = table[table["level"] == "gene"]
        table = table.merge(sites[["site_id", "gene_id"]], on="site_id")
        seq_rows.append(
            table.drop_duplicates(["training", "gene_id"])[
                ["training", "gene_id", "familiar", "n_familiar", "best_rna_coverage", "exact"]
            ]
        )
    seq = pd.concat(seq_rows).drop_duplicates(["training", "gene_id"])
    seq = seq.rename(
        columns={
            "familiar": "seq_familiar",
            "n_familiar": "seq_n_familiar",
            "best_rna_coverage": "seq_best_rna_coverage",
            "exact": "seq_exact",
        }
    )
    gene_table = seq.merge(id_table, on=["training", "gene_id"], how="outer")
    gene_table = gene_table[
        (gene_table["id_rnas"].fillna(0) > 0)
        | gene_table["seq_familiar"].fillna(False).astype(bool)
    ]
    summary = []
    protein_keys = proteins.drop_duplicates("rbp").set_index("rbp")["key"]
    for training, part in id_table.groupby("training", sort=False):
        genes_with = set(part["gene_id"])
        gene_keys = dict(zip(part["gene_id"], part["id_keys"].str.split(";"), strict=True))
        here = pairs[pairs["training"] == training]
        by_pair = here.groupby(["rna_key", "protein_key"])["label"].agg(lambda v: set(v))
        for rbp, sub in sites.groupby("RBP", sort=False):
            inside = sub[sub["gene_id"].isin(genes_with)]
            key = protein_keys.get(rbp)
            pos_genes = neg_genes = 0
            for gene in inside["gene_id"].unique():
                labels: set[int] = set()
                for rna_key in gene_keys[gene]:
                    labels |= by_pair.get((rna_key, key), set())
                pos_genes += int(1 in labels)
                neg_genes += int(0 in labels)
            summary.append(
                {
                    "training": training,
                    "rbp": rbp,
                    "sites": len(sub),
                    "sites_in_id_genes": len(inside),
                    "pos_in_id_genes": int((inside["label"] == 1).sum()),
                    "neg_in_id_genes": int((inside["label"] == 0).sum()),
                    "id_genes": int(inside["gene_id"].nunique()),
                    "id_genes_paired_pos_with_rbp": pos_genes,
                    "id_genes_paired_neg_with_rbp": neg_genes,
                }
            )
    return gene_table.reset_index(drop=True), pd.DataFrame(summary)


def joint_table(cfg: DictConfig, proteins: pd.DataFrame) -> pd.DataFrame:
    """Stage 5.3: RNA familiarity strata split by the RBP's protein familiarity (per run)."""
    path = features_dir(cfg) / "strata.csv"
    if not path.is_file():
        log.warning("joint: %s missing; run the features step first", path)
        return pd.DataFrame()
    strata = pd.read_csv(path)
    strata = strata[
        strata["feature"].isin(["rna_window_familiar", "rna_window_verbatim", "rna_gene_familiar"])
    ]
    by_arm, arms = arm_training(cfg), run_arms(cfg)
    familiar = proteins.set_index(["rbp", "training"])["familiar"]
    strata = strata.assign(
        protein=[
            "familiar protein"
            if familiar.get((rbp, by_arm[arms[run]]), False)
            else "unfamiliar protein"
            for rbp, run in zip(strata["rbp"], strata["run"], strict=True)
        ]
    )
    strata["feature"] = strata["feature"] + " | " + strata["protein"]
    return pooled_strata(strata.drop(columns="protein"), cfg)


def _gc(sequence: str) -> float:
    acgt = sum(sequence.count(b) for b in "ACGT")
    return (sequence.count("G") + sequence.count("C")) / acgt if acgt else np.nan


def _label_auc(x: np.ndarray, label: np.ndarray) -> float:
    """P(value of a positive pair > value of a negative pair), ties 1/2."""
    pos, neg = x[label == 1], x[label == 0]
    pos, neg = pos[np.isfinite(pos)], neg[np.isfinite(neg)]
    if not len(pos) or not len(neg):
        return np.nan
    u = stats.mannwhitneyu(pos, neg, alternative="two-sided", method="asymptotic").statistic
    return float(u) / (len(pos) * len(neg))


def identity_aucs(keys: pd.Series, label: np.ndarray) -> tuple[float, float]:
    """Label AUCs of a molecule's own positive share among the pairs: in sample, leave one out.

    In sample, a pair's score is the positive share of its molecule's pairs, the pair included
    (an upper bound on what identity carries: the pair counts itself). Leave one out, the share
    among the molecule's other pairs (a lower bound: removing the pair biases the share against
    its own label, so molecules with exactly balanced pairs give an AUC below 0.5); pairs whose
    molecule occurs once get no score.

    Parameters
    ----------
    keys : pandas.Series
        The molecule of every pair.
    label : numpy.ndarray
        The pair labels (0 or 1), aligned with ``keys``.

    Returns
    -------
    tuple of float
        In-sample AUC and leave-one-out AUC (NaN if a class has no score).
    """
    keys = keys.reset_index(drop=True)
    label = np.asarray(label, float)
    n = keys.map(keys.value_counts()).to_numpy(float)
    k = keys.map(pd.Series(label).groupby(keys).sum()).to_numpy(float)
    with np.errstate(invalid="ignore", divide="ignore"):
        loo = np.where(n > 1, (k - label) / (n - 1), np.nan)
    return _label_auc(k / n, label), _label_auc(loo, label)


def training_statistics(cfg: DictConfig) -> dict[str, pd.DataFrame]:
    """Stage 7.1: how CORAL's training classes differ, per training set (no model involved).

    Returns
    -------
    dict of str to pandas.DataFrame
        ``summary``: pairs and classes; per RNA and per protein the pair counts (degree:
        median, quartiles, maximum), the share with positive pairs only and negative pairs only
        and the median positive fraction; the median RNA length and GC of positive and negative
        pairs and their label AUROC (pair level: how well the RNA's length or GC alone separates
        the classes); the composition model's grouped cross-validated AUROC (P4), if written;
        identity baselines: the label AUROC of the RNA's or protein's own positive share among
        the set's pairs (in sample: upper bound; leave-one-out: lower bound) and of the
        protein having an RNA-binding domain in CORAL's Pfam scan (scanned proteins only).
        ``sources``: per RNA source (:data:`src.failure_analysis.training.RNA_SOURCES`) the
        pairs and their positive share. ``families``: per RNA-binding domain family of CORAL's
        Pfam scan (training proteins matched by exact sequence; ``none``: no RBD domain hit,
        ``unscanned``: not in the scan) the proteins, pairs and positive share.
    """
    t = training_tables(cfg)
    pairs = pd.read_parquet(t["pairs"], columns=["training", "rna_key", "protein_key", "label"])
    rnas = pd.read_parquet(t["rnas"], columns=["key", "sequence", "length", "source"])
    rnas["gc"] = [_gc(s) for s in rnas["sequence"]]
    rnas = rnas.drop(columns="sequence").set_index("key")
    counts = {
        "rna": pd.read_parquet(t["rna_counts"]),
        "protein": pd.read_parquet(t["protein_counts"]),
    }
    composition = {}
    path = Path(cfg.paths.failure_analysis_dir) / "site_features" / "composition_models.json"
    if path.is_file():
        import json

        composition = {k: v["cv_auroc"] for k, v in json.loads(path.read_text()).items()}
    families = _protein_families(cfg)
    rows, source_rows, family_rows = [], [], []
    for training, part in pairs.groupby("training", sort=False):
        label = part["label"].to_numpy()
        row: dict[str, Any] = {
            "training": training,
            "pairs": len(part),
            "positives": int((label == 1).sum()),
            "negatives": int((label == 0).sum()),
        }
        for kind, table in counts.items():
            c = table[table["training"] == training]
            q1, med, q3 = np.percentile(c["n_pairs"], [25, 50, 75])
            row |= {
                f"{kind}s": len(c),
                f"{kind}_degree_median": med,
                f"{kind}_degree_q1": q1,
                f"{kind}_degree_q3": q3,
                f"{kind}_degree_max": int(c["n_pairs"].max()),
                f"{kind}_only_positive": float((c["n_neg"] == 0).mean()),
                f"{kind}_only_negative": float((c["n_pos"] == 0).mean()),
                f"{kind}_pos_fraction_median": float(c["pos_fraction"].median()),
            }
        info = rnas.reindex(part["rna_key"])
        for name in ("length", "gc"):
            x = info[name].to_numpy(float)
            row |= {
                f"rna_{name}_median_pos": float(np.nanmedian(x[label == 1])),
                f"rna_{name}_median_neg": float(np.nanmedian(x[label == 0])),
                f"rna_{name}_label_auc": _label_auc(x, label),
            }
        row["composition_cv_auroc"] = composition.get(training, np.nan)
        # identity baselines: how much of the label one component's identity carries. In-sample
        # positive share of the component (an upper bound: the pair counts itself) and
        # leave-one-out (a lower bound: removing the pair biases against its own label)
        for kind in ("rna", "protein"):
            in_sample, loo = identity_aucs(part[f"{kind}_key"], label)
            row[f"{kind}_identity_auc_in_sample"] = in_sample
            row[f"{kind}_identity_auc_loo"] = loo
        with_rbd = part["protein_key"].isin(set(families.loc[families["family"] != "none", "key"]))
        scanned = part["protein_key"].isin(set(families["key"]))
        row["protein_rbd_auc"] = _label_auc(with_rbd[scanned].to_numpy(float), label[scanned])
        row["protein_scanned_share"] = float(scanned.mean())
        rows.append(row)
        src = pd.DataFrame({"source": info["source"].to_numpy(), "label": label})
        for source, sub in src.groupby("source", sort=False):
            source_rows.append(
                {
                    "training": training,
                    "source": source,
                    "pairs": len(sub),
                    "pos_fraction": float(sub["label"].mean()),
                }
            )
        fam = part.merge(families, left_on="protein_key", right_on="key", how="left")
        fam["family"] = fam["family"].fillna("unscanned")
        for family, sub in fam.groupby("family", sort=False):
            family_rows.append(
                {
                    "training": training,
                    "family": family,
                    "proteins": int(sub["protein_key"].nunique()),
                    "pairs": len(sub),
                    "pos_fraction": float(sub["label"].mean()),
                }
            )
    sources = pd.DataFrame(source_rows).sort_values(["training", "pairs"], ascending=[True, False])
    fams = pd.DataFrame(family_rows).sort_values(["training", "pairs"], ascending=[True, False])
    return {"summary": pd.DataFrame(rows), "sources": sources, "families": fams}


def _protein_families(cfg: DictConfig) -> pd.DataFrame:
    """``key`` (sequence key), ``family``: one row per RBD Pfam family of each protein of
    CORAL's scan (``none`` if it has no RBD hit below ``similarity.protein.domain_evalue``)."""
    import json

    from src.failure_analysis.training import clean_protein, sequence_key

    root = Path(cfg.paths.coral_rbd_dir)
    rbd = set(json.loads((root / "semiconservative_rbd2pfam.json").read_text()))
    sequences: dict[str, str] = {}
    name, parts = None, []
    with open(root / "scanned_proteins.fa", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    sequences[name] = clean_protein("".join(parts))
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        sequences[name] = clean_protein("".join(parts))
    threshold = float(cfg.similarity.protein.domain_evalue)
    found: dict[str, set[str]] = {acc: set() for acc in sequences}
    with open(root / "scanned_proteins.domtbl", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            f = line.split()
            if f[3] in found and f[0] in rbd and float(f[12]) < threshold:
                found[f[3]].add(f[0])
    rows = []
    for acc, seq in sequences.items():
        for family in sorted(found[acc]) or ["none"]:
            rows.append({"key": sequence_key(seq), "family": family})
    return pd.DataFrame(rows).drop_duplicates()


def write_report(out: Path, results: dict[str, Any], cfg: DictConfig) -> Path:
    """``report.md`` of P3."""
    b = cfg.baseline.figures
    labels = {str(k): str(v) for k, v in b.labels.items()}
    proteins, corr, groups = results["proteins"], results["correlations"], results["groups"]
    runs = [r for r in [*b.encoders, *b.reference] if r in set(corr["run"])]
    fdr = float(cfg.baseline.fdr)
    overlap, joint = results["overlap_summary"], results["joint"]
    lines = [
        "# Failure analysis P3: similarity to CORAL's training sets",
        "",
        (
            "Each checkpoint is compared with its own training set: the released model with "
            "redundant fold 1596 (train + val), the frozen-encoder heads with component-wise fold "
            "256 (train). Similar protein: best BLASTP alignment covering at least "
            f"{float(cfg.similarity.protein.coverage):.0%} of both sequences (CORAL's own clustering "
            "rule); familiar protein: exact sequence or at least "
            f"{float(cfg.similarity.protein.familiar_identity):g} % identity. RNA familiarity: see "
            "`docs/FAILURE_ANALYSIS.md` (window inside a training RNA; context or gene holding a "
            "training RNA, at least "
            f"{float(cfg.similarity.rna.familiar_identity):g} % identity, "
            f"{float(cfg.similarity.rna.coverage):.0%} coverage). All associations are observational."
        ),
        "",
        "## Proteins",
        "",
    ]
    counts = (
        proteins.groupby(["training", "identity_group"]).size().unstack(0).fillna(0).astype(int)
    )
    lines += [_markdown(counts.reset_index()), ""]
    lines += [
        (
            f"Exact sequence in training: {', '.join(f'{t}: {int(v)}' for t, v in proteins.groupby('training')['exact_sequence'].sum().items())} "
            f"of {proteins['rbp'].nunique()} RBPs. Pfam annotation from CORAL's scan: "
            f"{int(proteins.drop_duplicates('rbp')['annotated'].sum())} RBPs."
        ),
        "",
        "## Protein features against per-RBP performance (Spearman over RBPs)",
        "",
        (
            "Each run against its own training set; P2's per-RBP metrics (mean of the cell "
            "lines). Interval: bootstrap over RBPs; `*`: BH q < "
            f"{fdr:g} within the run. `mean_margin` and `predicted_positive` move with a "
            "protein-level score offset; AUROC and within-cell concordance cannot (one protein "
            "per experiment). All runs and metrics: `rbp_correlations.csv`."
        ),
        "",
    ]
    c = corr[corr["run"].isin(runs) & corr["metric"].isin(REPORT_METRICS)]
    c = c.assign(
        _m=c["metric"].map({m_: i for i, m_ in enumerate(REPORT_METRICS)}),
        _f=c["feature"].map({f: i for i, f in enumerate(PROTEIN_FEATURES)}),
    ).sort_values(["_f", "_m"], kind="stable")

    def rho(row: Any) -> str:
        text = _ci(row.rho, row.low, row.high)
        return text + ("*" if text and pd.notna(row.q) and row.q < fdr else "")

    wide = _by_run(c, ["feature", "metric"], rho, runs, labels)
    first = c[c["run"] == runs[0]].set_index(["feature", "metric"])["rbps"]
    wide.insert(
        2, "RBPs", [first.get(k, np.nan) for k in zip(wide["feature"], wide["metric"], strict=True)]
    )
    lines += [_markdown(wide), ""]
    lines += [
        "## Per-RBP metrics by protein familiarity",
        "",
        (
            "Mean over RBPs per group (t interval); `difference (yes - no)`: bootstrap interval, "
            f"Mann-Whitney p and BH q (`*`: q < {fdr:g}). Identity groups are in `rbp_groups.csv`."
        ),
        "",
    ]
    g = groups[
        groups["run"].isin(runs)
        & groups["metric"].isin(REPORT_METRICS)
        & (groups["grouping"] != "identity_group")
    ]
    g = g.assign(_m=g["metric"].map({m_: i for i, m_ in enumerate(REPORT_METRICS)}))
    g = g.sort_values(["grouping", "_m", "order"], kind="stable")

    def mean(row: Any) -> str:
        text = _ci(row.mean, row.low, row.high)
        q = getattr(row, "q", np.nan)
        return f"{text} (n={int(row.rbps)})" + ("*" if pd.notna(q) and q < fdr else "")

    lines += [_markdown(_by_run(g, ["grouping", "metric", "group"], mean, runs, labels)), ""]
    lines += ["## Exact supervised overlaps (genes with a training transcript)", ""]
    if not overlap.empty:
        tot = overlap.groupby("training")[
            [
                "sites",
                "sites_in_id_genes",
                "pos_in_id_genes",
                "neg_in_id_genes",
                "id_genes_paired_pos_with_rbp",
                "id_genes_paired_neg_with_rbp",
            ]
        ].sum()
        lines += [_markdown(tot.reset_index()), ""]
    lines += [
        "## Joint RNA and protein familiarity (stage 5.3)",
        "",
        (
            "Experiment-stratified AUROC of RNA familiarity strata, split by the RBP's protein "
            "familiarity (RBP bootstrap interval; empty below the pooled minimum). All columns: "
            "`joint.csv`."
        ),
        "",
    ]
    if not joint.empty:
        j = joint[joint["run"].isin(runs)].sort_values(["feature", "order"], kind="stable")
        wide = _by_run(
            j,
            ["feature", "stratum"],
            lambda r: _ci(r.auroc, r.auroc_low, r.auroc_high),
            runs,
            labels,
        )
        first = j[j["run"] == runs[0]].set_index(["feature", "stratum"])
        wide.insert(
            2,
            "sites (pos / neg)",
            [
                f"{int(first.loc[k, 'n_pos']):,} / {int(first.loc[k, 'n_neg']):,}"
                if k in first.index
                else ""
                for k in zip(wide["feature"], wide["stratum"], strict=True)
            ],
        )
        lines += [_markdown(wide), ""]
    lines += training_report(results.get("training_stats", {}), cfg)
    path = out / "report.md"
    path.write_text("\n".join(lines))
    return path


def training_report(stats: dict[str, pd.DataFrame], cfg: DictConfig) -> list[str]:
    """Report lines of the stage 7.1 training statistics (:func:`training_statistics`)."""
    if not stats or stats["summary"].empty:
        return []
    top = int(cfg.similarity.report_top)
    summary = stats["summary"].set_index("training").T.astype(float)
    summary = summary.map(
        lambda v: (
            "" if pd.isna(v) else (f"{v:.0f}" if abs(v) >= 100 or v == round(v) else f"{v:.3g}")
        )
    )
    summary.index.name = "statistic"
    lines = [
        "## CORAL's training data (stage 7.1, no model involved)",
        "",
        (
            "How the classes of each training set differ. Degree: pairs per RNA or protein. "
            "Label AUC: how well one quantity alone separates the positive from the negative pairs "
            "(0.5: not at all; below 0.5: higher in negatives). Identity baselines: the label AUC "
            "of the RNA's or protein's own positive share among the set's pairs, in sample (an "
            "upper bound, since the pair counts itself) and leave one out (a lower bound, since "
            "removing the pair biases the share against its own label); a pair whose component "
            "occurs once has no leave-one-out value. RBD AUC: the label AUC of the protein having "
            "an RNA-binding domain in CORAL's Pfam scan (scanned proteins only). These are "
            "properties of the training data that a model could exploit; they are not evidence "
            "that CORAL does."
        ),
        "",
        _markdown(summary.reset_index()),
        "",
        f"### Positive share per RNA source (largest {top} per training set)",
        "",
        _markdown(stats["sources"].groupby("training", sort=False).head(top)),
        "",
        (
            f"### Positive share per RNA-binding domain family (largest {top} per training set; "
            "`none`: no RBD hit, `unscanned`: not in CORAL's scan)"
        ),
        "",
        _markdown(stats["families"].groupby("training", sort=False).head(top)),
        "",
    ]
    return lines


def combine_similarity(cfg: DictConfig) -> Path:
    """Write the P3 tables, figures and report (module docstring)."""
    start = time.time()
    out = similarity_dir(cfg)
    proteins = protein_table(cfg)
    metrics = rbp_metrics(cfg)
    corr = rbp_correlations(cfg, proteins, metrics)
    groups = rbp_groups(cfg, proteins, metrics)
    genes, overlap = gene_overlap(cfg, proteins)
    joint = joint_table(cfg, proteins)
    training_stats = training_statistics(cfg)
    for name, table in training_stats.items():
        table.to_csv(out / f"training_{name}.csv", index=False)
    proteins.to_csv(out / "protein_table.csv", index=False)
    corr.to_csv(out / "rbp_correlations.csv", index=False)
    groups.to_csv(out / "rbp_groups.csv", index=False)
    genes.to_csv(out / "gene_overlap.csv", index=False)
    overlap.to_csv(out / "overlap_summary.csv", index=False)
    joint.to_csv(out / "joint.csv", index=False)
    b = cfg.baseline.figures
    focus, reference = list(b.encoders), list(b.reference)
    runs = focus + reference
    colors = fig.run_colors(runs, reference)
    labels = {str(k): str(v) for k, v in b.labels.items()}
    figures = out / "figures"
    figures.mkdir(exist_ok=True)
    by_arm, arms = arm_training(cfg), run_arms(cfg)
    joined = metrics.merge(proteins, on="rbp")
    joined = joined[
        [by_arm[arms[r]] == t for r, t in zip(joined["run"], joined["training"], strict=True)]
    ]
    fig.rbp_scatter(
        joined,
        "max_identity",
        "auroc",
        runs,
        labels,
        colors,
        figures,
        "protein_identity_auroc",
        "max identity to a training protein (%)",
        "AUROC (mean of cell lines)",
        0.5,
    )
    joined = joined.assign(
        log_family_pos=np.log1p(joined["family_n_pos"]),
        log_family_neg=np.log1p(joined["family_n_neg"]),
    )
    fig.rbp_scatter(
        joined,
        "log_family_pos",
        "predicted_positive",
        runs,
        labels,
        colors,
        figures,
        "training_positives_predicted_positive",
        "log(1 + positive training pairs of similar proteins)",
        "fraction predicted positive",
        None,
    )
    fig.rbp_scatter(
        joined,
        "log_family_pos",
        "auroc",
        runs,
        labels,
        colors,
        figures,
        "training_positives_auroc",
        "log(1 + positive training pairs of similar proteins)",
        "AUROC (mean of cell lines)",
        0.5,
    )
    fig.rbp_scatter(
        joined,
        "family_pos_fraction",
        "mean_margin",
        runs,
        labels,
        colors,
        figures,
        "training_ratio_margin",
        "positive share of similar proteins' training pairs",
        "mean margin",
        None,
    )
    if not joint.empty:
        fig.pooled_strata(
            joint,
            "auroc",
            runs,
            labels,
            colors,
            figures,
            "joint_auroc",
            "experiment-stratified AUROC",
            0.5,
        )
    write_report(
        out,
        {
            "proteins": proteins,
            "correlations": corr,
            "groups": groups,
            "overlap_summary": overlap,
            "joint": joint,
            "training_stats": training_stats,
        },
        cfg,
    )
    log.info("similarity combine in %.1f s", time.time() - start)
    return out
