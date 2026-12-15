"""Comparison of the RNA-FM context experiment (:mod:`src.coral_pipeline.rna_fm_context`).

For each cell line and RBP, the margins of the three inputs (``context``, ``window``,
``whole_window``) and the scores of earlier runs on the same test sites
(``compare.references``) are joined by ``site_id``; every metric of the RBP is computed on the
sites all of them scored. For all those sites and for the centred ones only (window not shifted
at a gene end):

- AUROC, AUPRC and within-gene AUROC (only positive-negative pairs of the same gene, pooled
  over genes, so long genes weigh most: ``within_gene_top_share`` and
  ``within_gene_effective_genes`` say how much);
- paired differences of AUROC and within-gene AUROC for ``compare.pairs``, with percentile
  intervals from resampling each file's genes with replacement (``compare.bootstrap``
  times);
- correlations of the scores, and changes of the margin, for positives and negatives apart;
- across RBPs (``summary.csv`` by cell line, ``summary_by_fold.csv`` by whether the protein
  is in the checkpoint's fold): means, how many RBPs' intervals exclude 0, a Wilcoxon
  signed-rank test, a t interval for the mean that treats the RBPs as a sample, and an
  interval over genes for these RBPs (``fixed_rbps_ci``). An RBP measured in both cell lines
  counts once, with its values averaged.

Checked per RBP, and stopped on a mismatch (``coverage.csv``): the scored sites are the
prepared ``data.length`` test sites of the file's cell line and replicate, and each slice is
the prepared ``context.slice_length`` window. All compared folders must have the same
``RESULT_SETTINGS``, with ``length`` and ``slice_length`` those of the config, and hold one
replicate per cell line and RBP (replicates share their test genes). Runs without PyTorch.
"""

from __future__ import annotations

import json
import logging
import re
import zlib
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from omegaconf import OmegaConf
from scipy import stats
from sklearn.metrics import average_precision_score, roc_auc_score

from src.data.pipeline import file_fingerprints
from src.data.prepare import select_source_files
from src.data.windows import window_radius
from src.proteins.registry import read_fasta

if TYPE_CHECKING:
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure
    from omegaconf import DictConfig

log = logging.getLogger(__name__)

ARMS = ("context", "window", "whole_window")
METRICS = ("auroc", "within_gene_auroc")
SUBSETS = ("all", "centred")
UNIT = ["cell_line", "rbp", "replicate"]  # one source file
CHUNK = 250  # resamples per step, to bound memory
# Prediction settings that decide the scores. A finished prediction folder is reused only if
# they equal the config's, and compared folders must agree on them. Defined here, without
# PyTorch, for both this module and src.coral_pipeline.rna_fm_context.
RESULT_SETTINGS = (
    "length",
    "slice_length",
    "autocast",
    "profile_dtype",
    "checkpoint_sha256",
    "rna_fm",
    "rna_fm_revision",
    "protein_encoder",
)
PER_FILE = ("source", "source_sha256", "sites", "sites_sha256")  # not in the results' metadata
COLORS = {"HepG2": "#257de0", "K562": "#f47230"}  # reference palette, categorical slots 1-2
INK, MUTED, GRID = "#191919", "#666666", "#e5e5e5"


def weighted_auroc(scores: np.ndarray, labels: np.ndarray, weights: np.ndarray) -> np.ndarray:
    """AUROC with a weight per site (ties count one half).

    Parameters
    ----------
    scores, labels
        ``[sites]``; labels are 0 or 1.
    weights
        ``[sites]``, or ``[resamples, sites]`` for one AUROC per row (e.g. how often each
        site's gene was drawn).

    Returns
    -------
    numpy.ndarray
        One AUROC per row of ``weights`` (a 0-d array for ``[sites]``).
    """
    order = np.argsort(scores, kind="stable")
    ordered, positive = scores[order], labels[order] == 1
    weights = weights[..., order].astype(np.float64)
    new = np.r_[True, ordered[1:] != ordered[:-1]]  # first site of a run of equal scores
    first = np.maximum.accumulate(np.where(new, np.arange(len(new)), 0))
    last = np.r_[np.flatnonzero(new)[1:] - 1, len(new) - 1][np.cumsum(new) - 1]
    negatives = np.cumsum(weights * ~positive, axis=-1)
    below = np.where(first > 0, negatives[..., first - 1], 0.0)
    tied = negatives[..., last] - below
    positive_weights = weights * positive
    pairs = positive_weights.sum(-1) * negatives[..., -1]
    return (positive_weights * (below + 0.5 * tied)).sum(-1) / pairs


def within_gene_terms(
    scores: np.ndarray, labels: np.ndarray, genes: np.ndarray, gene_count: int
) -> tuple[np.ndarray, np.ndarray]:
    """Per gene (or any group): positive-negative pairs ranked right (ties one half), all pairs.

    The within-gene AUROC is ``right.sum() / pairs.sum()``: the chance that a positive scores
    above a negative of the same gene. Any grouping works the same way (e.g. gene, region and
    centre base for :mod:`src.coral_pipeline.hydra_rna_context_compare`).

    Parameters
    ----------
    scores, labels
        ``[sites]``; labels are 0 or 1.
    genes
        ``[sites]`` gene (group) index in ``0 … gene_count - 1``.
    gene_count
        Number of genes (groups).

    Returns
    -------
    right, pairs
        ``[gene_count]`` each; a gene with one label has no pairs.
    """
    ranks = pd.Series(scores).groupby(genes).rank(method="average").to_numpy()
    positive = labels == 1
    n_positive = np.bincount(genes, weights=positive, minlength=gene_count)
    n_all = np.bincount(genes, minlength=gene_count)
    rank_sum = np.bincount(genes, weights=ranks * positive, minlength=gene_count)
    return rank_sum - n_positive * (n_positive + 1) / 2, n_positive * (n_all - n_positive)


def compare_sites(
    sites: pd.DataFrame,
    sources: list[str],
    pairs: list[tuple[str, str]],
    resamples: int,
    confidence: float,
    rng: np.random.Generator,
    margins: set[str],
    within: dict[str, str] | None = None,
) -> tuple[dict[str, list[dict]], dict[tuple[str, str], np.ndarray]]:
    """Metrics of each source and paired comparisons on one set of sites.

    Parameters
    ----------
    sites
        ``gene_id``, ``label`` and one score column per source.
    sources
        Score columns to evaluate.
    pairs
        ``(a, b)`` source pairs; differences are ``a - b``.
    resamples, confidence, rng
        Gene bootstrap: number of resamples, interval coverage, random generator. Every
        source and pair uses the same resamples.
    margins
        Sources whose scores are margins (class 1 minus class 0): Pearson correlations and
        margin changes are computed for pairs of these only.
    within
        Within-group AUROCs to compute, metric name to grouping column (default
        ``{"within_gene_auroc": "gene_id"}``). Every group must lie in one gene: the bootstrap
        resamples genes. Each gets differences and intervals like ``auroc``.

    Returns
    -------
    tables, bootstrap
        ``tables``: rows of ``metrics``, ``differences``, ``correlations`` and
        ``margin_changes``. ``bootstrap``: per ``(pair, metric)`` the resampled differences.
    """
    within = within or {"within_gene_auroc": "gene_id"}
    genes, gene_names = pd.factorize(sites["gene_id"])
    gene_count, labels = len(gene_names), sites["label"].to_numpy()
    counts = rng.multinomial(gene_count, np.full(gene_count, 1 / gene_count), size=resamples)
    weights = counts[:, genes]
    grouping = {}  # metric -> (group of each site, number of groups, gene of each group)
    for metric, column in within.items():
        groups, names = pd.factorize(sites[column])
        group_gene = np.zeros(len(names), dtype=np.int64)
        group_gene[groups] = genes
        if (group_gene[groups] != genes).any():
            raise ValueError(f"{metric}: a {column} group spans two genes")
        grouping[metric] = (groups, len(names), group_gene)
    tails = 50 * (1 - confidence), 50 * (1 + confidence)
    names = ("metrics", "differences", "correlations", "margin_changes")
    tables: dict[str, list[dict]] = {name: [] for name in names}
    values, boot = {}, {}
    for source in sources:
        scores = sites[source].to_numpy(np.float64)
        _, both = within_gene_terms(scores, labels, genes, gene_count)  # pairs per gene
        values[source] = {"auroc": roc_auc_score(labels, scores)}
        boot[source] = {}
        for metric, (groups, group_count, group_gene) in grouping.items():
            group_right, group_both = within_gene_terms(scores, labels, groups, group_count)
            values[source][metric] = (
                group_right.sum() / group_both.sum() if group_both.sum() else np.nan
            )
            drawn = counts[:, group_gene]
            with np.errstate(invalid="ignore", divide="ignore"):  # a resample without both labels
                boot[source][metric] = (drawn @ group_right) / (drawn @ group_both)
        share = both / both.sum() if both.sum() else np.full(gene_count, np.nan)
        tables["metrics"].append(
            {
                "source": source,
                "sites": len(scores),
                "positives": int(labels.sum()),
                "genes": gene_count,
                "genes_with_both_labels": int((both > 0).sum()),
                **values[source],
                "auprc": average_precision_score(labels, scores),
                # how far the within-gene AUROC rests on few genes (a gene of n sites has
                # about n²/4 pairs): the largest gene's share of the pairs, and 1 / Σ share²
                "within_gene_top_share": share.max(),
                "within_gene_effective_genes": 1 / (share**2).sum(),
            }
        )
        resampled = [
            weighted_auroc(scores, labels, weights[start : start + CHUNK])
            for start in range(0, resamples, CHUNK)
        ]
        boot[source]["auroc"] = np.concatenate(resampled)

    differences = {}
    for a, b in pairs:
        pair = f"{a} - {b}"
        for metric in ("auroc", *within):
            delta = differences[pair, metric] = boot[a][metric] - boot[b][metric]
            low, high = np.nanpercentile(delta, tails)
            tables["differences"].append(
                {
                    "pair": pair,
                    "metric": metric,
                    "a": values[a][metric],
                    "b": values[b][metric],
                    "difference": values[a][metric] - values[b][metric],
                    "ci_low": low,
                    "ci_high": high,
                }
            )
        both_margins = a in margins and b in margins
        groups = {"all": labels >= 0, "positive": labels == 1, "negative": labels == 0}
        for group, mask in groups.items():
            x, y = sites.loc[mask, a].to_numpy(np.float64), sites.loc[mask, b].to_numpy(np.float64)
            enough = len(x) >= 2  # a small file's subset can hold a single positive
            tables["correlations"].append(
                {
                    "pair": pair,
                    "labels": group,
                    "sites": len(x),
                    "spearman": stats.spearmanr(x, y).statistic if enough else np.nan,
                    "pearson": stats.pearsonr(x, y).statistic
                    if both_margins and enough
                    else np.nan,
                }
            )
            if not both_margins or group == "all":
                continue
            delta, truth, group_weights = x - y, group == "positive", weights[:, mask]
            low, high = np.nanpercentile((group_weights @ delta) / group_weights.sum(1), tails)
            right_a, right_b = (x >= 0) == truth, (y >= 0) == truth
            tables["margin_changes"].append(
                {
                    "pair": pair,
                    "labels": group,
                    "sites": len(delta),
                    "mean": delta.mean(),
                    "ci_low": low,
                    "ci_high": high,
                    "median": np.median(delta),
                    "sd": delta.std(ddof=1),
                    "share_up": (delta > 0).mean(),
                    "share_flipped": (right_a != right_b).mean(),
                    "share_only_a_right": (right_a & ~right_b).mean(),
                    "share_only_b_right": (~right_a & right_b).mean(),
                }
            )
    return tables, differences


def prepared_dir(cfg: DictConfig, length: int) -> Path:
    """``paths.rbp_sequences_dir`` of the prepared windows of ``length`` nt (same layout).

    Parameters
    ----------
    cfg
        Config of the ``coral_rna_fm_context`` task.
    length
        Window length in nt.

    Returns
    -------
    Path
        The folder of the per-RBP files at that length.
    """
    return Path(OmegaConf.merge(cfg, {"data": {"length": length}}).paths.rbp_sequences_dir)


def read_sites(
    cfg: DictConfig, folder: Path, cell_line: str, rbp: str, replicate: int
) -> tuple[pd.DataFrame, dict]:
    """Per-site scores of the three inputs and the references, on the sites all of them scored.

    Parameters
    ----------
    cfg
        Config of the ``coral_rna_fm_context`` task.
    folder
        Output folder of one source file (``predict_context``).
    cell_line, rbp, replicate
        Its cell line, RBP and replicate.

    Returns
    -------
    sites, coverage
        ``site_id``, ``gene_id``, ``label``, ``centred`` and one score column per source
        present for this RBP; and a row of site counts and checks.

    Raises
    ------
    ValueError
        If the scored sites, windows or slices differ from the prepared ones, or a reference
        has other labels.
    """
    columns = ["site_id", "gene_id", "label", "clip_index", "slice_start", "seq", "margin"]
    sites = pq.read_table(folder / "context", columns=[*columns, "whole_window_margin"]).to_pandas()
    window = pq.read_table(folder / "window", columns=["site_id", "margin"]).to_pandas()
    if not window["site_id"].equals(sites["site_id"]):
        raise ValueError(f"{folder}: the context and window files hold other sites")
    sites = sites.rename(columns={"margin": "context", "whole_window_margin": "whole_window"})
    sites["window"] = window["margin"].to_numpy()
    sites["centred"] = sites["clip_index"] == window_radius(cfg.data.length)

    def prepared(sequences_dir: str | Path) -> pd.Series:
        path = Path(sequences_dir) / rbp / f"{cfg.data.split}.parquet"
        table = pd.read_parquet(path, columns=["site_id", "seq", "cell_line", "replicate"])
        keep = (table["cell_line"] == cell_line) & (table["replicate"] == replicate)
        return table.loc[keep].set_index("site_id")["seq"]

    length = cfg.context.slice_length
    windows, pieces = prepared(cfg.paths.rbp_sequences_dir), prepared(prepared_dir(cfg, length))
    cut = [seq[start : start + length] for seq, start in zip(sites["seq"], sites["slice_start"])]
    coverage = {
        "cell_line": cell_line,
        "rbp": rbp,
        "sites": len(sites),
        "shifted": int((~sites["centred"]).sum()),
        "same_sites_as_prepared": set(windows.index) == set(sites["site_id"]),
        "windows_equal_prepared": int(
            (windows.reindex(sites["site_id"]).values == sites["seq"]).sum()
        ),
        "slices_equal_prepared": int(
            (pieces.reindex(sites["site_id"]).values == np.array(cut)).sum()
        ),
    }
    failed = [
        check
        for check in ("windows_equal_prepared", "slices_equal_prepared")
        if coverage[check] != len(sites)
    ]
    if failed or not coverage["same_sites_as_prepared"]:
        raise ValueError(
            f"{cell_line} {rbp}: the scored sites differ from the prepared ones: {coverage}"
        )
    sites = sites.drop(columns=["seq", "slice_start", "clip_index"])
    for name, reference in cfg.compare.references.items():
        names = ["site_id", "cell_line", "label", reference.score]
        paths = sorted((Path(reference.dir) / rbp).glob(reference.files))
        scores = pd.concat(
            [pd.read_parquet(path, columns=names) for path in paths]
            or [pd.DataFrame(columns=names)]
        )
        scores = scores.loc[scores["cell_line"] == cell_line].drop(columns="cell_line")
        coverage[f"{name}_sites"] = len(scores)
        if scores.empty:  # this run has no scores for the RBP: left out of its comparisons
            log.warning("%s %s: no scores in the reference %s", cell_line, rbp, name)
            continue
        scores = scores.rename(columns={"label": f"{name}_label", reference.score: name})
        sites = sites.merge(scores, on="site_id", how="inner", validate="one_to_one")
        if (sites[f"{name}_label"] != sites["label"]).any():
            raise ValueError(f"{name}: labels of {rbp} ({cell_line}) differ from the scored sites")
        sites = sites.drop(columns=f"{name}_label")
    coverage["common_sites"] = len(sites)
    return sites, coverage


def fold_membership(cfg: DictConfig) -> dict[str, str]:
    """RBPs whose protein is in the checkpoint's training fold: ``train`` or ``val``.

    A protein matches by UniProt accession (``uniprot=`` in the FASTA header) or by sequence.

    Parameters
    ----------
    cfg
        Config with ``paths.rbp_fasta`` and ``fold.dir`` (``train.csv``, ``val.csv``).

    Returns
    -------
    dict[str, str]
        RBP name to ``train`` or ``val``; RBPs in neither are left out.
    """
    proteins = {
        header.split("|")[0]: (sequence, next(iter(re.findall(r"uniprot=([^|]+)", header)), None))
        for header, sequence in read_fasta(cfg.paths.rbp_fasta)
    }
    found: dict[str, str] = {}
    for split in ("train", "val"):
        fold = pd.read_csv(Path(cfg.fold.dir) / f"{split}.csv", usecols=["Protein_id", "Prot_seqs"])
        ids, sequences = set(fold["Protein_id"]), set(fold["Prot_seqs"].str.upper())
        for rbp, (sequence, uniprot) in proteins.items():
            if rbp not in found and (uniprot in ids or sequence in sequences):
                found[rbp] = split
    return found


def t_half_width(values: pd.Series, confidence: float) -> float:
    """Half width of the t interval for the mean of ``values`` (NaN below two values)."""
    n = values.count()
    return stats.t.ppf(0.5 + confidence / 2, n - 1) * values.sem() if n > 1 else np.nan


def summarize(
    metrics: pd.DataFrame,
    differences: pd.DataFrame,
    boot: dict[tuple, np.ndarray],
    confidence: float,
    by: str,
) -> pd.DataFrame:
    """Across RBPs, per value of ``by`` (and ``all``) and subset: mean metrics and differences.

    Each RBP counts once: in a group that holds both cell lines, an RBP measured in both is
    the average of its two values (and of its two sets of resampled differences). ``units``
    counts source files, ``rbps`` distinct RBPs; the Wilcoxon test and the counts are over RBPs.
    ``ci_low``/``ci_high`` treat the RBPs as a sample: the t interval of the mean over RBPs
    (NaN below two RBPs). Each RBP's value already carries its sampling error over genes, so
    resampling genes again would count that error twice. ``fixed_rbps_ci_low``/``_high``
    resample genes only, for these RBPs, each file's genes on their own: every RBP and cell
    line was split into train and test genes on its own, so RBPs share test genes only by
    chance. Taking the genes themselves as a sample would add the covariance of shared genes
    (about 10-40% wider).

    Parameters
    ----------
    metrics, differences
        The tables of :func:`compare_sites` for all source files, with ``by`` and ``rbp``.
    boot
        ``(cell_line, rbp, replicate, subset, pair, metric)`` to the resampled differences.
    confidence
        Coverage of the intervals.
    by
        Grouping column (``cell_line`` or ``protein_in_fold``).

    Returns
    -------
    pandas.DataFrame
        One row per group, subset, source or pair, and metric.
    """
    tails, rows = (50 * (1 - confidence), 50 * (1 + confidence)), []
    measured = [
        m for m in ("auroc", "auprc", "within_gene_auroc", "within_group_auroc") if m in metrics
    ]
    for value in [*sorted(metrics[by].unique()), "all"]:
        for subset in dict.fromkeys(metrics["subset"]):  # in the order they were computed
            keep = (metrics["subset"] == subset) & ((metrics[by] == value) | (value == "all"))
            for (source, metric), group in (
                metrics[keep]
                .melt(
                    id_vars=["source", "rbp"],
                    value_vars=measured,
                    var_name="metric",
                )
                .groupby(["source", "metric"], sort=False)
            ):
                per_rbp = group.groupby("rbp")["value"].mean()
                half = t_half_width(per_rbp, confidence)
                rows.append(
                    {
                        by: value,
                        "subset": subset,
                        "kind": "source",
                        "name": source,
                        "metric": metric,
                        "units": len(group),
                        "rbps": len(per_rbp),
                        "mean": per_rbp.mean(),
                        "median": per_rbp.median(),
                        "ci_low": per_rbp.mean() - half,
                        "ci_high": per_rbp.mean() + half,
                    }
                )
            keep = (differences["subset"] == subset) & (
                (differences[by] == value) | (value == "all")
            )
            for (pair, metric), group in differences[keep].groupby(["pair", "metric"], sort=False):
                by_rbp = group.groupby("rbp")
                delta = by_rbp["difference"].mean()
                resampled = np.stack(  # [rbps, resamples], in the order of delta
                    [
                        np.mean(
                            [
                                boot[(*key, subset, pair, metric)]
                                for key in units[UNIT].itertuples(index=False)
                            ],
                            axis=0,
                        )
                        for _, units in by_rbp
                    ]
                )
                low, high = np.nanpercentile(resampled, tails, axis=1)
                fixed = np.nanmean(resampled, axis=0)
                half = t_half_width(delta, confidence)
                rows.append(
                    {
                        by: value,
                        "subset": subset,
                        "kind": "difference",
                        "name": pair,
                        "metric": metric,
                        "units": len(group),
                        "rbps": len(delta),
                        "mean": delta.mean(),
                        "median": delta.median(),
                        "ci_low": delta.mean() - half,
                        "ci_high": delta.mean() + half,
                        "fixed_rbps_ci_low": np.nanpercentile(fixed, tails[0]),
                        "fixed_rbps_ci_high": np.nanpercentile(fixed, tails[1]),
                        "rbps_above_0": int((delta > 0).sum()),
                        "rbps_ci_above_0": int((low > 0).sum()),
                        "rbps_ci_below_0": int((high < 0).sum()),
                        "wilcoxon_p": stats.wilcoxon(delta).pvalue
                        if (delta != 0).any()
                        else np.nan,
                    }
                )
    return pd.DataFrame(rows)


def plot_figures(
    frames: dict[str, pd.DataFrame], out: Path, pair: tuple[str, str], confidence: float
) -> list[Path]:
    """Figures of the primary pair ``(a, b)`` and of the mean metrics, on all sites.

    Parameters
    ----------
    frames
        The comparison's tables (``metrics``, ``differences``, ``margin_changes``).
    out
        Folder for the PNG files.
    pair
        The pair ``(a, b)`` of the per-RBP figures.
    confidence
        Coverage of the intervals shown.

    Returns
    -------
    list[Path]
        The written figures.
    """
    import matplotlib as mpl

    mpl.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator

    plt.rcParams.update(
        {
            "font.size": 9,
            "axes.edgecolor": MUTED,
            "axes.labelcolor": INK,
            "xtick.color": MUTED,
            "ytick.color": MUTED,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "grid.color": GRID,
            "grid.linewidth": 0.6,
            "legend.frameon": False,
        }
    )
    a, b = pair
    name = f"{a} - {b}"
    paths = []

    def save(figure: Figure, stem: str) -> None:
        paths.append(out / f"{stem}.png")
        figure.savefig(paths[-1], dpi=200, bbox_inches="tight")
        plt.close(figure)

    def by_cell_line(axis: Axes, table: pd.DataFrame, x: str, y: str) -> None:
        for cell_line, group in table.groupby("cell_line"):
            axis.scatter(
                group[x],
                group[y],
                s=30,
                color=COLORS.get(cell_line, MUTED),
                edgecolor="white",
                linewidth=0.8,
                zorder=3,
                label=f"{cell_line} ({len(group)} RBPs)",
            )
        axis.legend(loc="upper left")

    metrics = frames["metrics"].query("subset == 'all'")
    wide = metrics.pivot_table(index=UNIT, columns="source", values="auroc").reset_index()
    figure, axis = plt.subplots(figsize=(5.2, 5.2))
    limits = [min(wide[a].min(), wide[b].min()) - 0.02, max(wide[a].max(), wide[b].max()) + 0.02]
    axis.plot(limits, limits, color=MUTED, linewidth=1, linestyle="--", zorder=1)
    by_cell_line(axis, wide, b, a)
    for row in wide.assign(gap=(wide[a] - wide[b]).abs()).nlargest(4, "gap").itertuples():
        axis.annotate(
            row.rbp,
            (getattr(row, b), getattr(row, a)),
            xytext=(4, 2),
            textcoords="offset points",
            fontsize=7,
            color=INK,
        )
    axis.set(xlim=limits, ylim=limits, aspect="equal", xlabel=f"AUROC, {b}", ylabel=f"AUROC, {a}")
    axis.set_title("Per RBP, all sites; dashed: equal AUROC", color=INK, fontsize=9)
    save(figure, f"auroc_{a}_vs_{b}")

    differences = frames["differences"].query(
        "subset == 'all' and metric == 'auroc' and pair == @name"
    )
    cell_lines = sorted(differences["cell_line"].unique())
    rows = differences.groupby("cell_line").size().max()
    figure, axes = plt.subplots(
        1,
        len(cell_lines),
        figsize=(4.4 * len(cell_lines), 1.2 + 0.15 * rows),
        squeeze=False,
        sharex=True,
    )
    for axis, cell_line in zip(axes[0], cell_lines):
        group = differences[differences["cell_line"] == cell_line].sort_values("difference")
        y = np.arange(len(group))
        axis.hlines(y, group["ci_low"], group["ci_high"], color=MUTED, linewidth=1)
        excludes = ((group["ci_low"] > 0) | (group["ci_high"] < 0)).to_numpy()
        color = COLORS.get(cell_line, MUTED)
        axis.scatter(
            group["difference"][excludes],
            y[excludes],
            s=18,
            color=color,
            zorder=3,
            label="interval excludes 0",
        )
        axis.scatter(
            group["difference"][~excludes],
            y[~excludes],
            s=18,
            facecolor="white",
            edgecolor=color,
            zorder=3,
            label="interval includes 0",
        )
        axis.axvline(0, color=INK, linewidth=0.8)
        axis.set_yticks(y, group["rbp"], fontsize=6)
        axis.xaxis.set_major_locator(MaxNLocator(5))
        axis.set(ylim=(-1, len(group)), xlabel=f"AUROC difference, {name}")
        axis.set_title(
            f"{cell_line}: {100 * confidence:g}% intervals from resampled genes",
            color=INK,
            fontsize=9,
        )
        axis.grid(axis="y", visible=False)
        axis.legend(loc="lower right", fontsize=7)
    save(figure, f"auroc_difference_{a}_vs_{b}")

    changes = frames["margin_changes"].query("subset == 'all' and pair == @name")
    if not changes.empty:
        wide = changes.pivot_table(index=UNIT, columns="labels", values="mean").reset_index()
        figure, axis = plt.subplots(figsize=(5.2, 5.2))
        limits = [
            min(wide["negative"].min(), wide["positive"].min()),
            max(wide["negative"].max(), wide["positive"].max()),
        ]
        limits = [
            limits[0] - 0.05 * np.ptp(limits) - 0.01,
            limits[1] + 0.05 * np.ptp(limits) + 0.01,
        ]
        axis.plot(limits, limits, color=MUTED, linewidth=1, linestyle="--", zorder=1)
        axis.axhline(0, color=GRID, linewidth=1, zorder=0)
        axis.axvline(0, color=GRID, linewidth=1, zorder=0)
        by_cell_line(axis, wide, "negative", "positive")
        axis.set(
            xlim=limits,
            ylim=limits,
            aspect="equal",
            xlabel=f"Mean margin change of negatives, {name}",
            ylabel=f"Mean margin change of positives, {name}",
        )
        axis.set_title("Per RBP; above the dashed line, positives gain more", color=INK, fontsize=9)
        save(figure, f"margin_change_{a}_vs_{b}")

    sources = list(dict.fromkeys(metrics["source"]))
    labels = {"auroc": "AUROC", "auprc": "AUPRC", "within_gene_auroc": "Within-gene AUROC"}
    figure, axes = plt.subplots(1, 3, figsize=(10, 0.9 + 0.42 * len(sources)), sharey=True)
    for axis, (metric, label) in zip(axes, labels.items()):
        for offset, (cell_line, group) in zip((-0.12, 0.12), metrics.groupby("cell_line")):
            values = group.groupby("source")[metric]
            means = values.mean().reindex(sources)
            half = values.apply(t_half_width, confidence=confidence).reindex(sources)
            y = np.arange(len(sources)) + offset
            axis.errorbar(
                means,
                y,
                xerr=half,
                fmt="o",
                markersize=5,
                linewidth=1,
                color=COLORS.get(cell_line, MUTED),
                label=cell_line,
            )
        axis.axvline(0.5, color=MUTED, linewidth=0.8, linestyle="--")
        axis.set_yticks(np.arange(len(sources)), sources)
        axis.set(xlabel=label)
        axis.grid(axis="y", visible=False)
    axes[0].invert_yaxis()
    title = f"Mean over RBPs, all sites, with {100 * confidence:g}% t intervals; dashed: chance"
    figure.suptitle(title, x=0.01, y=1.02, ha="left", color=INK, fontsize=9)
    handles, names = axes[0].get_legend_handles_labels()
    figure.legend(handles, names, loc="upper right", ncol=2, bbox_to_anchor=(1, 1.05), fontsize=8)
    save(figure, "mean_metrics")
    return paths


def compare_context(cfg: DictConfig) -> Path:
    """Compare the three inputs and the references per RBP and across RBPs.

    Reads the outputs of :func:`src.coral_pipeline.rna_fm_context.predict_context` for the
    source files of ``data.cell_lines`` and writes to
    ``<paths.coral_rna_fm_context_results_dir>/<cell lines>/`` (e.g. ``HepG2_K562``):
    ``coverage``, ``metrics``, ``differences``, ``correlations``, ``margin_changes``,
    ``summary`` and ``summary_by_fold`` (CSV), PNG figures of the first pair of
    ``compare.pairs``, and ``metadata.json`` (with the prediction settings: one value each, or
    under ``prediction_settings_varying`` all values of those that differ between folders, such
    as the checkpoint path). Files not scored yet are listed in ``metadata.json`` and left out.

    Parameters
    ----------
    cfg
        Config of the ``coral_rna_fm_context`` task.

    Returns
    -------
    Path
        The results folder.

    Raises
    ------
    ValueError
        If two replicates of a cell line and RBP are selected, no selected file is scored, the
        scored folders differ in a ``RESULT_SETTINGS`` value or in ``length``/``slice_length``
        from the config, the results folder holds the comparison of other predictions, or a
        check of :func:`read_sites` fails.
    FileNotFoundError
        If a reference folder does not exist.
    """
    files, _ = select_source_files(cfg)
    if files.duplicated(["cell_line", "rbp"]).any():  # each file's genes are resampled alone
        raise ValueError(
            "compare one replicate per cell line and RBP (data.replicates): replicates share "
            "their test genes, which would then count as independent"
        )
    selected = set(files[UNIT].itertuples(index=False, name=None))
    finished, saved = {}, []
    for marker in Path(cfg.paths.coral_rna_fm_context_dir).glob("*/*/rep*/complete.json"):
        metadata = json.loads((marker.parent / "metadata.json").read_text(encoding="utf-8"))
        unit = (metadata["cell_line"], metadata["rbp"], metadata["replicate"])
        if unit in selected:
            finished[unit] = marker.parent
            saved.append(metadata["settings"])
    if not finished:
        raise ValueError(
            f"no scored file of {list(cfg.data.cell_lines)} in {cfg.paths.coral_rna_fm_context_dir}"
        )
    # Each setting's distinct values over the folders; a folder without the key gives null.
    names = sorted(set(RESULT_SETTINGS).union(*saved).difference(PER_FILE))
    distinct = {
        name: [
            json.loads(value)
            for value in sorted({json.dumps(s.get(name), sort_keys=True) for s in saved})
        ]
        for name in names
    }
    varying = [name for name in RESULT_SETTINGS if len(distinct[name]) > 1]
    if varying:
        raise ValueError(f"the scored folders differ in {varying}: compare runs of one setting")
    shared = {name: values[0] for name, values in distinct.items() if len(values) == 1}
    used = {"length": cfg.data.length, "slice_length": cfg.context.slice_length}
    other = sorted(name for name, value in used.items() if shared[name] != value)
    if other:  # these choose the prepared sets the sites are checked against
        raise ValueError(f"the scored folders have other {other} than this config")
    references = cfg.compare.references
    for name, reference in references.items():
        if not Path(reference.dir).is_dir():
            raise FileNotFoundError(f"compare.references.{name}.dir: {reference.dir}")
    out = Path(cfg.paths.coral_rna_fm_context_results_dir) / "_".join(sorted(cfg.data.cell_lines))
    predictions = str(cfg.paths.coral_rna_fm_context_dir)
    if (out / "metadata.json").exists():  # a rerun may replace only a comparison of the same
        earlier = json.loads((out / "metadata.json").read_text(encoding="utf-8"))
        kept = earlier.get("prediction_settings", {})
        if Path(earlier.get("predictions", "")) != Path(predictions) or any(
            kept.get(name) != shared[name] for name in RESULT_SETTINGS
        ):
            raise ValueError(
                f"{out} holds the comparison of other predictions: delete it or set another "
                "paths.coral_rna_fm_context_results_dir"
            )
    out.mkdir(parents=True, exist_ok=True)
    pairs = [tuple(pair) for pair in cfg.compare.pairs]
    margins = {*ARMS, *(name for name in references if references[name].score.endswith("margin"))}
    membership = fold_membership(cfg)
    names = ("coverage", "metrics", "differences", "correlations", "margin_changes")
    tables: dict[str, list[dict]] = {name: [] for name in names}
    boot, missing = {}, []
    for row in files.itertuples():
        unit = (row.cell_line, row.rbp, row.replicate)
        if unit not in finished:
            missing.append("/".join(map(str, unit)))
            continue
        sites, coverage = read_sites(cfg, finished[unit], *unit)
        keys = dict(zip(UNIT, unit, strict=True)) | {
            "protein_in_fold": membership.get(row.rbp, "no")
        }
        tables["coverage"].append(keys | coverage)
        sources = [source for source in [*ARMS, *cfg.compare.references] if source in sites]
        present = [(a, b) for a, b in pairs if a in sites and b in sites]
        for subset in SUBSETS:
            chosen = sites if subset == "all" else sites[sites["centred"]]
            seed = zlib.crc32("/".join(map(str, (*unit, subset))).encode())
            rng = np.random.default_rng([cfg.compare.seed, seed])
            found, deltas = compare_sites(
                chosen,
                sources,
                present,
                cfg.compare.bootstrap,
                cfg.compare.confidence,
                rng,
                margins,
            )
            for name, rows in found.items():
                tables[name].extend(keys | {"subset": subset} | values for values in rows)
            boot.update({(*unit, subset, *key): delta for key, delta in deltas.items()})
        log.info("%s %s: %d common sites", row.cell_line, row.rbp, coverage["common_sites"])

    frames = {name: pd.DataFrame(rows) for name, rows in tables.items()}
    for by, stem in (("cell_line", "summary"), ("protein_in_fold", "summary_by_fold")):
        frames[stem] = summarize(
            frames["metrics"], frames["differences"], boot, cfg.compare.confidence, by
        )
    for name, frame in frames.items():
        frame.to_csv(out / f"{name}.csv", index=False)
    figures = plot_figures(frames, out, pairs[0], cfg.compare.confidence)
    states = Path(cfg.paths.coral_protein_states)
    metadata = {
        "predictions": predictions,
        "prediction_settings": shared,
        "prediction_settings_varying": {
            name: distinct[name] for name in sorted(distinct) if len(distinct[name]) > 1
        },
        "protein_states": str(states),
        "protein_states_sha256": file_fingerprints([states])["sha256"].iloc[0]
        if states.exists()
        else None,
        "references": {name: dict(reference) for name, reference in cfg.compare.references.items()},
        "pairs": [list(pair) for pair in pairs],
        "bootstrap": cfg.compare.bootstrap,
        "confidence": cfg.compare.confidence,
        "seed": cfg.compare.seed,
        "files": len(files),
        "compared": len(frames["coverage"]),
        "missing": missing,
        "figures": [path.name for path in figures],
    }
    (out / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    log.info(
        "compared %d of %d files (missing: %s) in %s",
        len(frames["coverage"]),
        len(files),
        missing,
        out,
    )
    return out
