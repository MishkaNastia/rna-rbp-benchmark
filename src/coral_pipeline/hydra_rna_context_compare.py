"""Comparison of the HydraRNA context experiments (:mod:`src.coral_pipeline.hydra_rna_context_score`).

For each cell line and RBP, the margins of every condition of ``context.experiment`` and the
scores of earlier runs on the same test sites (``compare.references``: RNA-FM CORAL with and
without window context, the original DNABERT-2 CORAL) are joined by ``site_id``; every metric
of the RBP is computed on the sites all of them scored, so the conditions are compared on
identical sites. The statistics are those of the RNA-FM context run
(:func:`src.coral_pipeline.rna_fm_context_compare.compare_sites` and ``summarize``: AUROC,
AUPRC, paired differences with intervals from resampling each file's genes, correlations,
margin changes for positives and negatives apart, means and counts across RBPs), plus:

- ``within_group_auroc``: AUROC over the positive-negative pairs of the same (file, gene,
  region, centre base) group, pooled over groups. rbpkit drew one negative per positive in such
  a group, so it compares each positive with its matched negatives, but it is **not** matched-pair
  concordance: the files do not record which negative was drawn for which positive, and a group
  of several positives compares every positive with every negative of the group;
- subsets: ``all``; ``centred``, the sites on which every window condition is centred (none is
  shifted at a gene end, where negatives are over-represented); ``isolated``, the negatives and
  the positives without another positive of the file within ``compare.isolation_nt`` nt;
- strata (``strata.csv``, ``strata_summary.csv``): region and gene-length bin, per file where
  the stratum holds at least ``compare.min_stratum_positives`` positives and negatives, without
  resampling; summarized across RBPs with t intervals;
- ``few_positives``: files under ``context.min_positives`` eligible positives are flagged in
  every table, and ``summary_by_positives.csv`` repeats the summary without them.

Checked per file, and stopped on a mismatch: every condition scored the same sites with the
same slice, which is the prepared ``context.slice_length`` window; references have the same
labels. Runs without PyTorch.
"""

from __future__ import annotations

import itertools
import json
import logging
import zlib
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from sklearn.metrics import roc_auc_score

from src.coral_pipeline.hydra_rna_context import experiment_settings, inputs_dir, output_dir
from src.coral_pipeline.rna_fm_context_compare import (
    COLORS,
    GRID,
    INK,
    MUTED,
    UNIT,
    compare_sites,
    fold_membership,
    plot_figures,
    prepared_dir,
    summarize,
    t_half_width,
    within_gene_terms,
)

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence

    from omegaconf import DictConfig

log = logging.getLogger(__name__)

WITHIN = {"within_gene_auroc": "gene_id", "within_group_auroc": "group_id"}
SITE_COLUMNS = [
    "site_id",
    "gene_id",
    "label",
    "centred",
    "region_col",
    "centre_base",
    "gene_length",
    "nearest_positive",
    "slice_seq",
    "margin",
]


def read_unit(
    cfg: DictConfig, folder: Path, conditions: Sequence[str], cell_line: str, rbp: str
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Per-site margins of every condition and the references, on the sites all of them scored.

    Parameters
    ----------
    cfg
        Config of the ``coral_hydra_rna_context`` task.
    folder
        Prediction folder of one source file.
    conditions
        Conditions of the experiment.
    cell_line, rbp
        The file's cell line and RBP.

    Returns
    -------
    sites, coverage
        Site columns, ``group_id``, ``bfloat16_fallback`` (any condition encoded the site's input
        in bfloat16) and one score column per source; a row of counts and checks.

    Raises
    ------
    ValueError
        If the conditions scored other sites or slices, a slice differs from the prepared
        window, or a reference has other labels.
    """
    first, *others = conditions
    sites = pq.read_table(folder / first, columns=[*SITE_COLUMNS, "bfloat16_fallback"])
    sites = sites.to_pandas().rename(columns={"margin": first})
    same = True
    for condition in others:
        columns = ["site_id", "slice_seq", "margin", "bfloat16_fallback"]
        table = pq.read_table(folder / condition, columns=columns).to_pandas()
        same &= table["site_id"].equals(sites["site_id"]) and table["slice_seq"].equals(
            sites["slice_seq"]
        )
        sites[condition] = table["margin"].to_numpy()
        sites["bfloat16_fallback"] |= table["bfloat16_fallback"].to_numpy()
    path = prepared_dir(cfg, cfg.context.slice_length) / rbp / f"{cfg.data.split}.parquet"
    prepared = pd.read_parquet(path, columns=["site_id", "seq", "cell_line", "replicate"])
    prepared = prepared[prepared["cell_line"] == cell_line].set_index("site_id")["seq"]
    equal = int((prepared.reindex(sites["site_id"]).to_numpy() == sites["slice_seq"]).sum())
    coverage = {
        "sites": len(sites),
        "positives": int(sites["label"].sum()),
        "centred": int(sites["centred"].sum()),
        "same_sites_and_slices_in_every_condition": bool(same),
        "bfloat16_fallback_sites": int(sites["bfloat16_fallback"].sum()),
        "slices_equal_prepared": equal,
    }
    if not same or equal != len(sites):
        raise ValueError(f"{cell_line} {rbp}: the conditions or slices disagree: {coverage}")
    sites["group_id"] = sites["gene_id"] + "|" + sites["region_col"] + "|" + sites["centre_base"]
    for name, reference in cfg.compare.references.items():
        pattern = reference.files.format(cell_line=cell_line, rbp=rbp)
        paths = sorted(Path(reference.dir).glob(pattern))
        frames = []
        for p in paths:
            names = pq.read_schema(p).names
            columns = ["site_id", "label", reference.score] + (
                ["cell_line"] if "cell_line" in names else []
            )
            frame = pd.read_parquet(p, columns=columns)
            if "cell_line" in frame:
                frame = frame.loc[frame["cell_line"] == cell_line].drop(columns="cell_line")
            frames.append(frame)
        scores = pd.concat(frames) if frames else pd.DataFrame()
        coverage[f"{name}_sites"] = len(scores)
        if scores.empty:
            log.warning("%s %s: no scores in the reference %s", cell_line, rbp, name)
            continue
        scores = scores.rename(columns={"label": f"{name}_label", reference.score: name})
        sites = sites.merge(scores, on="site_id", how="inner", validate="one_to_one")
        if (sites[f"{name}_label"] != sites["label"]).any():
            raise ValueError(f"{name}: labels of {rbp} ({cell_line}) differ from the scored sites")
        sites = sites.drop(columns=f"{name}_label")
    coverage["common_sites"] = len(sites)
    return sites.drop(columns="slice_seq"), coverage


def subsets(sites: pd.DataFrame, isolation_nt: int) -> dict[str, pd.DataFrame]:
    """``all``, ``centred`` and ``isolated`` sites (module docstring)."""
    far = sites["nearest_positive"].isna() | (sites["nearest_positive"] >= isolation_nt)
    return {
        "all": sites,
        "centred": sites[sites["centred"]],
        "isolated": sites[(sites["label"] == 0) | far],
    }


def strata_rows(
    sites: pd.DataFrame,
    sources: Sequence[str],
    pairs: Sequence[tuple[str, str]],
    bins: Sequence[int],
    min_positives: int,
) -> list[dict[str, Any]]:
    """AUROC and within-group AUROC per region and gene-length bin of one file (no resampling).

    Returns
    -------
    list of dict
        One row per stratum and source (``kind`` = ``source``) or pair (``difference``).
    """
    edges = [0, *bins, np.inf]
    labels = [f"{a:g}-{b:g}" for a, b in itertools.pairwise(edges)]
    length_bin = pd.cut(sites["gene_length"], edges, right=False, labels=labels).astype(str)
    rows = []
    for stratum, values in (("region", sites["region_col"]), ("gene_length", length_bin)):
        for value, chosen in sites.groupby(values.to_numpy(), sort=True):
            positives = int(chosen["label"].sum())
            if min(positives, len(chosen) - positives) < min_positives:
                continue
            groups, names = pd.factorize(chosen["group_id"])
            labels_ = chosen["label"].to_numpy()
            metric = {}
            for source in sources:
                scores = chosen[source].to_numpy(np.float64)
                right, both = within_gene_terms(scores, labels_, groups, len(names))
                metric[source] = {
                    "auroc": roc_auc_score(labels_, scores),
                    "within_group_auroc": right.sum() / both.sum() if both.sum() else np.nan,
                }
            base = {
                "stratum": stratum,
                "value": value,
                "sites": len(chosen),
                "positives": positives,
            }
            rows += [base | {"kind": "source", "name": s} | m for s, m in metric.items()]
            rows += [
                base
                | {"kind": "difference", "name": f"{a} - {b}"}
                | {k: metric[a][k] - metric[b][k] for k in metric[a]}
                for a, b in pairs
            ]
    return rows


def summarize_strata(strata: pd.DataFrame, confidence: float) -> pd.DataFrame:
    """Across RBPs (an RBP in both cell lines counts once, averaged): mean, t interval, counts."""
    rows = []
    keys = ["stratum", "value", "kind", "name"]
    for key, group in strata.groupby(keys, sort=False):
        for metric in ("auroc", "within_group_auroc"):
            per_rbp = group.groupby("rbp")[metric].mean().dropna()
            half = t_half_width(per_rbp, confidence)
            rows.append(
                dict(zip(keys, key, strict=True))
                | {
                    "metric": metric,
                    "units": len(group),
                    "rbps": len(per_rbp),
                    "mean": per_rbp.mean(),
                    "ci_low": per_rbp.mean() - half,
                    "ci_high": per_rbp.mean() + half,
                    "rbps_above_0": int((per_rbp > 0).sum()) if key[2] == "difference" else None,
                }
            )
    return pd.DataFrame(rows)


def _style() -> Any:
    import matplotlib as mpl

    mpl.use("Agg")
    import matplotlib.pyplot as plt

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
    return plt


def plot_extra(
    frames: Mapping[str, pd.DataFrame],
    out: Path,
    conditions: Mapping[str, int | None],
    pairs: Sequence[tuple[str, str]],
    confidence: float,
) -> list[Path]:
    """Mean metric per condition, the distribution of per-RBP differences, and the strata."""
    plt = _style()
    from matplotlib.ticker import MaxNLocator

    paths: list[Path] = []

    def save(figure: Any, stem: str) -> None:
        paths.append(out / f"{stem}.png")
        figure.savefig(paths[-1], dpi=200, bbox_inches="tight")
        plt.close(figure)

    names = list(conditions)
    summary = frames["summary"]
    shown = [s for s in ("all", "centred", "isolated") if s in set(summary["subset"])]
    metrics = {"auroc": "AUROC", "within_group_auroc": "Within-group AUROC"}
    figure, axes = plt.subplots(
        len(metrics), len(shown), figsize=(3.3 * len(shown), 5.4), sharey="row", squeeze=False
    )
    x = np.arange(len(names))
    for row, (metric, label) in enumerate(metrics.items()):
        for col, subset in enumerate(shown):
            axis = axes[row, col]
            for offset, cell_line in zip((-0.08, 0.08), ("HepG2", "K562"), strict=True):
                part = summary.query(
                    "kind == 'source' and metric == @metric and subset == @subset "
                    "and cell_line == @cell_line"
                ).set_index("name")
                if part.empty:
                    continue
                part = part.reindex(names)
                axis.errorbar(
                    x + offset,
                    part["mean"],
                    yerr=[part["mean"] - part["ci_low"], part["ci_high"] - part["mean"]],
                    fmt="-o",
                    markersize=4,
                    linewidth=1.5,
                    capsize=0,
                    color=COLORS[cell_line],
                    label=f"{cell_line} ({int(part['rbps'].max())} RBPs)",
                )
            axis.axhline(0.5, color=MUTED, linewidth=0.8, linestyle="--")
            axis.set_xticks(x, [n.replace("_", "\n") for n in names], fontsize=7)
            axis.grid(axis="x", visible=False)
            if row == 0:
                axis.set_title(f"{subset} sites", color=INK, fontsize=9)
            if col == 0:
                axis.set_ylabel(f"Mean {label} over RBPs")
    axes[0, 0].legend(loc="best", fontsize=7)
    figure.suptitle(
        f"Per condition, mean over RBPs with {100 * confidence:g}% t intervals; dashed: chance",
        x=0.01,
        ha="left",
        color=INK,
        fontsize=9,
    )
    figure.tight_layout()
    save(figure, "conditions")

    differences = frames["differences"]
    labels = [f"{a} - {b}" for a, b in pairs]
    figure, axes = plt.subplots(
        1,
        len(shown),
        figsize=(3.6 * len(shown), 0.9 + 0.45 * len(labels)),
        sharey=True,
        squeeze=False,
    )
    for axis, subset in zip(axes[0], shown, strict=True):
        part = differences.query("metric == 'auroc' and subset == @subset")
        for y, pair in enumerate(labels):
            for offset, cell_line in zip((-0.12, 0.12), ("HepG2", "K562"), strict=True):
                values = part.query("pair == @pair and cell_line == @cell_line")["difference"]
                if values.empty:
                    continue
                jitter = np.linspace(-0.06, 0.06, len(values))
                axis.scatter(
                    values,
                    y + offset + jitter,
                    s=7,
                    color=COLORS[cell_line],
                    alpha=0.6,
                    linewidth=0,
                    label=cell_line if y == 0 else None,
                )
            per_rbp = part.query("pair == @pair").groupby("rbp")["difference"].mean()
            half = t_half_width(per_rbp, confidence)
            axis.errorbar(
                per_rbp.mean(), y, xerr=half, fmt="D", color=INK, markersize=4, capsize=0, zorder=4
            )
        axis.axvline(0, color=INK, linewidth=0.8)
        axis.set_yticks(np.arange(len(labels)), labels, fontsize=7)
        axis.set_title(f"{subset} sites", color=INK, fontsize=9)
        axis.set_xlabel("AUROC difference per file")
        axis.grid(axis="y", visible=False)
    axes[0, 0].invert_yaxis()
    handles, names = axes[0, 0].get_legend_handles_labels()  # outside the panels: no overlap
    figure.legend(handles, names, loc="upper right", ncol=2, fontsize=7)
    figure.suptitle(
        f"Per-file differences (dots) and mean over RBPs with {100 * confidence:g}% t interval "
        "(diamond)",
        x=0.01,
        ha="left",
        color=INK,
        fontsize=9,
    )
    figure.tight_layout()
    save(figure, "difference_distribution")

    strata = frames["strata_summary"].query("kind == 'difference'")
    for stratum in ("gene_length", "region"):
        part = strata.query("stratum == @stratum")
        if part.empty:
            continue
        values = list(dict.fromkeys(part["value"]))
        if stratum == "gene_length":
            values.sort(key=lambda v: float(v.split("-")[0]))
        figure, axes = plt.subplots(1, 2, figsize=(9, 0.8 + 0.5 * len(values)), sharey=True)
        for axis, metric in zip(axes, ("auroc", "within_group_auroc"), strict=True):
            for k, pair in enumerate(labels[:3]):
                rows = part.query("name == @pair and metric == @metric").set_index("value")
                rows = rows.reindex(values)
                y = np.arange(len(values)) + (k - 1) * 0.2
                axis.errorbar(
                    rows["mean"],
                    y,
                    xerr=[rows["mean"] - rows["ci_low"], rows["ci_high"] - rows["mean"]],
                    fmt="o",
                    markersize=4,
                    capsize=0,
                    color=("#257de0", "#f47230", "#2ca02c")[k],
                    label=pair,
                )
            axis.axvline(0, color=INK, linewidth=0.8)
            axis.set_yticks(
                np.arange(len(values)),
                [f"{v} (n={int(part.query('value == @v')['rbps'].max())})" for v in values],
                fontsize=7,
            )
            axis.set_xlabel(f"Mean {metrics[metric]} difference over RBPs")
            axis.xaxis.set_major_locator(MaxNLocator(nbins=5))
            axis.grid(axis="y", visible=False)
        axes[0].invert_yaxis()
        handles, names = axes[0].get_legend_handles_labels()  # below the panels: no overlap
        figure.legend(handles, names, loc="lower center", ncol=3, fontsize=7)
        figure.suptitle(
            f"By {stratum.replace('_', ' ')} (n = RBPs with enough sites); "
            f"{100 * confidence:g}% t intervals",
            x=0.01,
            ha="left",
            color=INK,
            fontsize=9,
        )
        figure.tight_layout(rect=(0, 0.35 / figure.get_figheight(), 1, 1))
        save(figure, f"strata_{stratum}")
    return paths


def compare_context(cfg: DictConfig) -> Path:
    """Compare the conditions of ``context.experiment`` and the references per RBP and across RBPs.

    Writes to ``<paths.coral_hydra_rna_context_results_dir>/<experiment>/``: ``coverage``,
    ``metrics``, ``differences``, ``correlations``, ``margin_changes``, ``strata``,
    ``strata_summary``, ``summary`` (by cell line), ``summary_by_fold`` (protein in the
    checkpoint's fold or not), ``summary_by_positives`` (flagged files or not), CSV; the figures
    of :func:`~src.coral_pipeline.rna_fm_context_compare.plot_figures` for the first pair of
    ``compare.pairs.<experiment>`` and of :func:`plot_extra`; ``metadata.json``.

    Parameters
    ----------
    cfg
        Config of the ``coral_hydra_rna_context`` task.

    Returns
    -------
    Path
        The results folder.
    """
    experiment = experiment_settings(cfg)
    name, conditions = experiment["name"], list(experiment["conditions"])
    coverage_in = pd.read_csv(inputs_dir(cfg) / "coverage.csv")
    if coverage_in.duplicated(["cell_line", "rbp"]).any():
        raise ValueError("compare one replicate per cell line and RBP: replicates share test genes")
    pairs = [tuple(pair) for pair in cfg.compare.pairs[name]]
    references = cfg.compare.references
    margins = {*conditions, *(n for n in references if references[n].score.endswith("margin"))}
    membership = fold_membership(cfg)
    bins = list(cfg.compare.gene_length_bins[name])
    names = ("coverage", "metrics", "differences", "correlations", "margin_changes", "strata")
    tables: dict[str, list[dict]] = {n: [] for n in names}
    boot, missing, settings = {}, [], []
    for row in coverage_in.itertuples():
        unit = (row.cell_line, row.rbp, row.replicate)
        folder = output_dir(cfg, *unit)
        if row.eligible_sites == 0:
            continue
        if not (folder / "complete.json").exists():
            missing.append("/".join(map(str, unit)))
            continue
        settings.append(json.loads((folder / "metadata.json").read_text())["settings"])
        sites, coverage = read_unit(cfg, folder, conditions, row.cell_line, row.rbp)
        keys = dict(zip(UNIT, unit, strict=True)) | {
            "protein_in_fold": membership.get(row.rbp, "no"),
            "few_positives": bool(row.eligible_positives < cfg.context.min_positives),
        }
        tables["coverage"].append(keys | coverage)
        sources = [s for s in [*conditions, *references] if s in sites]
        present = [(a, b) for a, b in pairs if a in sites and b in sites]
        for subset, chosen in subsets(sites, int(cfg.compare.isolation_nt)).items():
            if chosen["label"].nunique() < 2:
                continue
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
                WITHIN,
            )
            for table, rows in found.items():
                tables[table].extend(keys | {"subset": subset} | values for values in rows)
            boot.update({(*unit, subset, *key): delta for key, delta in deltas.items()})
        rows = strata_rows(sites, sources, present, bins, int(cfg.compare.min_stratum_positives))
        tables["strata"].extend(keys | r for r in rows)
        log.info("%s %s: %d common sites", row.cell_line, row.rbp, coverage["common_sites"])
    if not tables["coverage"]:
        raise ValueError(f"no scored file of experiment {name}")
    distinct = {k: {json.dumps(s.get(k), sort_keys=True) for s in settings} for k in settings[0]}
    varying = [
        k
        for k in ("checkpoint_sha256", "condition_lengths", "slice_length")
        if len(distinct[k]) > 1
    ]
    if varying:
        raise ValueError(f"the scored folders differ in {varying}: compare runs of one setting")

    frames = {n: pd.DataFrame(rows) for n, rows in tables.items()}
    for by, stem in (
        ("cell_line", "summary"),
        ("protein_in_fold", "summary_by_fold"),
        ("few_positives", "summary_by_positives"),
    ):
        frames[stem] = summarize(
            frames["metrics"], frames["differences"], boot, cfg.compare.confidence, by
        )
    frames["strata_summary"] = summarize_strata(frames["strata"], cfg.compare.confidence)
    out = Path(cfg.paths.coral_hydra_rna_context_results_dir) / name
    out.mkdir(parents=True, exist_ok=True)
    for table, frame in frames.items():
        frame.to_csv(out / f"{table}.csv", index=False)
    figures = plot_figures(frames, out, pairs[0], cfg.compare.confidence)
    figures += plot_extra(frames, out, experiment["conditions"], pairs, cfg.compare.confidence)
    metadata = {
        "experiment": experiment,
        "predictions": str(Path(cfg.paths.coral_hydra_rna_context_dir) / name),
        "prediction_settings": {
            k: json.loads(next(iter(v))) for k, v in distinct.items() if len(v) == 1
        },
        "references": {n: dict(r) for n, r in references.items()},
        "pairs": [list(p) for p in pairs],
        "within": WITHIN,
        "isolation_nt": cfg.compare.isolation_nt,
        "gene_length_bins": bins,
        "min_stratum_positives": cfg.compare.min_stratum_positives,
        "bootstrap": cfg.compare.bootstrap,
        "confidence": cfg.compare.confidence,
        "seed": cfg.compare.seed,
        "files": int((coverage_in["eligible_sites"] > 0).sum()),
        "compared": len(frames["coverage"]),
        "missing": missing,
        "figures": [p.name for p in figures],
    }
    (out / "metadata.json").write_text(json.dumps(metadata, indent=2, default=str) + "\n")
    log.info("compared %d files (missing %s) in %s", len(frames["coverage"]), missing, out)
    return out
