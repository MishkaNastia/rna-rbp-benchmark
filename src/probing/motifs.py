"""Exploratory follow-up: which 4-mers separate an RBP's crosslink sites from its negatives.

Settings: ``conf/probing/motifs.yaml``. Model-free counts on the site tables, so the result
does not depend on the probes (whose weights are hard to read: overlapping k-mers, rows that
sum to 1, and L2 spreading weight over correlated columns).

For each RBP, on its train windows only:

1. Every window's overlapping k-mers are coded as in :func:`src.probing.baselines.kmer_frequencies`
   (letters as base-4 digits) and counted per gene, class and zone. Zones: ``all`` k-mers;
   ``site``, the k-mers covering a position within ``near_site`` nt of the crosslinked
   nucleotide; ``flank``, the others.
2. **Enrichment** of a k-mer in a zone: log2 of its frequency among the positives' k-mers over
   that among the negatives' k-mers (each count + ``pseudocount``).
3. **Uncertainty:** whole train genes are resampled with replacement (the same draws for every
   zone); percentile CI; a Wald z on the bootstrap SE gives a p-value, adjusted with
   Benjamini-Hochberg over the k-mers of one RBP and zone.
4. **RBP-specific enrichment:** the enrichment minus its median over the other RBPs. A k-mer
   enriched at the sites of most RBPs (e.g. from UV crosslinking's preference for uridines)
   scores near 0 here.
5. **Positional profiles:** the rate of every k-mer at each offset from the crosslinked
   nucleotide, per class.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from itertools import product
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from src.probing.baselines import ALPHABET, encode_letters

MOTIF_CONFIG_FILE = Path(__file__).resolve().parents[2] / "conf" / "probing" / "motifs.yaml"
ZONES = ("all", "site", "flank")
RNA_ALPHABET = "ACGU"  # the windows are written with T; names use U (the RNA's letters)
POSITIVE_COLOR, NEGATIVE_COLOR = "#257de0", "#666666"
TEXT, TEXT_2, GRID = "#191919", "#666666", "#e6e6e6"


def load_motif_config(cfg: Mapping[str, Any], path: str | Path = MOTIF_CONFIG_FILE) -> dict:
    """Read the settings and fill in ``motifs_dir`` from the shared config's paths."""
    import yaml

    with open(path, encoding="utf-8") as handle:
        settings = yaml.safe_load(handle)
    settings["motifs_dir"] = settings["motifs_dir"].format(**cfg["paths"])
    return settings


# ---------------------------------------------------------------- counting


def kmer_names(k: int) -> list[str]:
    """Names of the ``4**k`` k-mers in column order (AA…A first, UU…U last), RNA letters."""
    return ["".join(letters) for letters in product(RNA_ALPHABET, repeat=k)]


def kmer_index(seqs: Sequence[str], k: int) -> np.ndarray:
    """Column of every overlapping k-mer, ``[n, L - k + 1]`` int64.

    Entry ``[w, s]`` is the k-mer starting at position ``s`` of window ``w``, its letters read
    as base-4 digits (A 0, C 1, G 2, T 3), the coding of
    :func:`src.probing.baselines.kmer_frequencies`.
    """
    codes = encode_letters(seqs).astype(np.int64)
    starts = codes.shape[1] - k + 1
    if starts < 1:
        raise ValueError(f"windows shorter than k={k}")
    index = np.zeros((codes.shape[0], starts), dtype=np.int64)
    for offset in range(k):
        index = index * len(ALPHABET) + codes[:, offset : offset + starts]
    return index


def offsets_from_site(clip_index: np.ndarray, starts: int) -> np.ndarray:
    """Offset of every k-mer start from the crosslinked nucleotide, ``[n, starts]``."""
    return np.arange(starts)[None, :] - np.asarray(clip_index, dtype=np.int64)[:, None]


def site_mask(clip_index: np.ndarray, starts: int, k: int, near: int) -> np.ndarray:
    """True for the k-mers that cover a position within ``near`` nt of the site, ``[n, starts]``.

    A k-mer starting at offset ``d`` covers offsets ``d … d + k - 1``; it is in the site zone
    when that range meets ``[-near, near]``.
    """
    offset = offsets_from_site(clip_index, starts)
    return (offset <= near) & (offset + k - 1 >= -near)


def gene_counts(
    index: np.ndarray,
    labels: np.ndarray,
    genes: np.ndarray,
    n_genes: int,
    n_kmers: int,
    mask: np.ndarray | None = None,
) -> np.ndarray:
    """k-mer counts per class and gene, ``[2, n_genes, n_kmers]`` (class 0: negatives).

    Parameters
    ----------
    index : numpy.ndarray
        ``[n, starts]`` k-mer columns (:func:`kmer_index`).
    labels : numpy.ndarray
        ``[n]`` 0/1 labels.
    genes : numpy.ndarray
        ``[n]`` gene numbers, ``0 … n_genes - 1``.
    n_genes, n_kmers : int
        Sizes of the output.
    mask : numpy.ndarray, optional
        ``[n, starts]``: count only the k-mers where it is True.
    """
    row = np.asarray(labels, dtype=np.int64) * n_genes + np.asarray(genes, dtype=np.int64)
    key = row[:, None] * n_kmers + index
    key = key[mask] if mask is not None else key.ravel()
    counts = np.bincount(key, minlength=2 * n_genes * n_kmers)
    return counts.reshape(2, n_genes, n_kmers).astype(np.float64)


def zone_counts(
    index: np.ndarray,
    labels: np.ndarray,
    genes: np.ndarray,
    clip_index: np.ndarray,
    n_genes: int,
    k: int,
    near: int,
) -> dict[str, np.ndarray]:
    """:func:`gene_counts` for each zone: ``all``, ``site`` and ``flank``."""
    n_kmers = len(ALPHABET) ** k
    near_site = site_mask(clip_index, index.shape[1], k, near)
    out = {
        "all": gene_counts(index, labels, genes, n_genes, n_kmers),
        "site": gene_counts(index, labels, genes, n_genes, n_kmers, near_site),
    }
    out["flank"] = out["all"] - out["site"]
    return out


# ---------------------------------------------------------------- statistics


def log2_enrichment(positive: np.ndarray, negative: np.ndarray, pseudocount: float) -> np.ndarray:
    """log2 of each k-mer's frequency among the positives over that among the negatives.

    ``positive`` and ``negative`` are counts with the k-mers on the last axis; each count gets
    ``pseudocount`` before the frequencies are taken.
    """
    pos = np.asarray(positive, dtype=np.float64) + pseudocount
    neg = np.asarray(negative, dtype=np.float64) + pseudocount
    pos_freq = pos / pos.sum(axis=-1, keepdims=True)
    neg_freq = neg / neg.sum(axis=-1, keepdims=True)
    return np.log2(pos_freq) - np.log2(neg_freq)


def bootstrap_weights(n_genes: int, resamples: int, seed: Sequence[int] | int) -> np.ndarray:
    """How often each gene is drawn in each resample, ``[resamples, n_genes]``."""
    rng = np.random.default_rng(seed)
    draws = rng.multinomial(n_genes, np.full(n_genes, 1.0 / n_genes), size=resamples)
    return draws.astype(np.float64)


def bootstrap_enrichment(counts: np.ndarray, weights: np.ndarray, pseudocount: float) -> np.ndarray:
    """:func:`log2_enrichment` of every resample, ``[resamples, n_kmers]``."""
    return log2_enrichment(weights @ counts[1], weights @ counts[0], pseudocount)


def bh(p_values: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values (step-up, monotone, at most 1)."""
    p = np.asarray(p_values, dtype=np.float64)
    order = np.argsort(p)
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    adjusted = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty_like(p)
    out[order] = np.minimum(adjusted, 1.0)
    return out


def zone_statistics(
    counts: np.ndarray, weights: np.ndarray, pseudocount: float, level: float
) -> dict[str, np.ndarray]:
    """Enrichment, gene-bootstrap SE and CI, Wald p and BH q of every k-mer in one zone."""
    estimate = log2_enrichment(counts[1].sum(axis=0), counts[0].sum(axis=0), pseudocount)
    boot = bootstrap_enrichment(counts, weights, pseudocount)
    se = boot.std(axis=0, ddof=1)
    tail = (1.0 - level) / 2.0
    with np.errstate(divide="ignore", invalid="ignore"):
        z = np.where(se > 0, estimate / se, 0.0)
    p = 2.0 * stats.norm.sf(np.abs(z))
    return {
        "log2": estimate,
        "ci_low": np.quantile(boot, tail, axis=0),
        "ci_high": np.quantile(boot, 1.0 - tail, axis=0),
        "se": se,
        "p": p,
        "q": bh(p),
    }


# ---------------------------------------------------------------- positional profiles


def positional_counts(
    index: np.ndarray,
    labels: np.ndarray,
    clip_index: np.ndarray,
    offsets: Sequence[int],
    n_kmers: int,
) -> tuple[np.ndarray, np.ndarray]:
    """k-mer counts by offset from the site, and the windows that have a k-mer there.

    Returns
    -------
    counts : numpy.ndarray
        ``[2, n_offsets, n_kmers]``: class (0: negatives), offset ``lo … hi``, k-mer.
    windows : numpy.ndarray
        ``[2, n_offsets]``: windows of the class with a k-mer starting at that offset.
    """
    lo, hi = int(offsets[0]), int(offsets[1])
    n_offsets = hi - lo + 1
    offset = offsets_from_site(clip_index, index.shape[1])
    keep = (offset >= lo) & (offset <= hi)
    cell = np.asarray(labels, dtype=np.int64)[:, None] * n_offsets + (offset - lo)
    counts = np.bincount((cell * n_kmers + index)[keep], minlength=2 * n_offsets * n_kmers)
    windows = np.bincount(cell[keep], minlength=2 * n_offsets)
    return counts.reshape(2, n_offsets, n_kmers), windows.reshape(2, n_offsets)


# ---------------------------------------------------------------- one RBP


def analyse_rbp(
    rbp: str,
    windows: pd.DataFrame,
    settings: Mapping[str, Any],
    seed: Sequence[int] | int,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    """Enrichment table, positional profiles and counts of one RBP's windows.

    Parameters
    ----------
    rbp : str
        Its name, written into the tables.
    windows : pandas.DataFrame
        The RBP's windows of one split: ``seq``, ``label``, ``gene_id``, ``clip_index``.
    settings : mapping
        ``motifs.yaml``.
    seed : sequence of int or int
        Seed of the gene bootstrap.

    Returns
    -------
    enrichment : pandas.DataFrame
        One row per k-mer: counts and frequencies (zone ``all``) and, per zone, ``log2_<zone>``,
        ``ci_low_<zone>``, ``ci_high_<zone>``, ``se_<zone>``, ``p_<zone>``, ``q_<zone>``.
    positional : pandas.DataFrame
        ``rbp, kmer, offset, pos_rate, neg_rate`` for every k-mer and offset.
    info : dict
        Windows and genes per class, the windows per offset.
    """
    k, pseudocount = int(settings["k"]), float(settings["pseudocount"])
    names = kmer_names(k)
    labels = windows["label"].to_numpy().astype(np.int64)
    if not set(np.unique(labels)) <= {0, 1}:
        raise ValueError(f"{rbp}: labels must be 0/1")
    genes, gene_ids = pd.factorize(windows["gene_id"])
    clip_index = windows["clip_index"].to_numpy()
    index = kmer_index(windows["seq"].tolist(), k)
    counts = zone_counts(
        index, labels, genes, clip_index, len(gene_ids), k, int(settings["near_site"])
    )
    weights = bootstrap_weights(len(gene_ids), int(settings["bootstrap"]["resamples"]), seed)

    table = pd.DataFrame({"rbp": rbp, "kmer": names})
    pos_all, neg_all = counts["all"][1].sum(axis=0), counts["all"][0].sum(axis=0)
    table["pos_count"], table["neg_count"] = pos_all, neg_all
    table["pos_freq"], table["neg_freq"] = pos_all / pos_all.sum(), neg_all / neg_all.sum()
    for zone in ZONES:
        values = zone_statistics(
            counts[zone], weights, pseudocount, float(settings["bootstrap"]["level"])
        )
        for name, column in values.items():
            table[f"{name}_{zone}"] = column

    lo, hi = settings["offsets"]
    by_offset, offset_windows = positional_counts(index, labels, clip_index, (lo, hi), len(names))
    with np.errstate(divide="ignore", invalid="ignore"):
        rates = by_offset / offset_windows[:, :, None]
    offsets = np.arange(int(lo), int(hi) + 1)
    positional = pd.DataFrame(
        {
            "rbp": rbp,
            "kmer": np.tile(names, len(offsets)),
            "offset": np.repeat(offsets, len(names)),
            "pos_rate": rates[1].ravel().astype(np.float32),
            "neg_rate": rates[0].ravel().astype(np.float32),
        }
    )
    info = {
        "rbp": rbp,
        "windows_pos": int((labels == 1).sum()),
        "windows_neg": int((labels == 0).sum()),
        "genes": len(gene_ids),
        "centred_windows": int((clip_index == (len(windows["seq"].iloc[0]) - 1) // 2).sum()),
        "offset_windows": pd.DataFrame(
            {
                "rbp": rbp,
                "offset": offsets,
                "pos_windows": offset_windows[1],
                "neg_windows": offset_windows[0],
            }
        ),
    }
    return table, positional, info


# ---------------------------------------------------------------- across RBPs


def add_specific(enrichment: pd.DataFrame) -> pd.DataFrame:
    """Add ``specific_<zone>``: the enrichment minus its median over the other RBPs."""
    out = enrichment.copy()
    for zone in ZONES:
        wide = out.pivot(index="rbp", columns="kmer", values=f"log2_{zone}")
        matrix = wide.to_numpy()
        others = np.stack(
            [np.median(np.delete(matrix, r, axis=0), axis=0) for r in range(len(matrix))]
        )
        specific = pd.DataFrame(matrix - others, index=wide.index, columns=wide.columns)
        long = specific.stack().rename(f"specific_{zone}").reset_index()
        out = out.merge(long, on=["rbp", "kmer"], how="left")
    return out


def shared_kmers(enrichment: pd.DataFrame, fdr: float) -> pd.DataFrame:
    """Per k-mer across RBPs: median enrichment and RBPs enriched / depleted, per zone."""
    rows = []
    for kmer, group in enrichment.groupby("kmer", sort=False):
        row: dict[str, Any] = {"kmer": kmer, "rbps": len(group)}
        for zone in ZONES:
            significant = group[f"q_{zone}"] < fdr
            row[f"median_{zone}"] = float(group[f"log2_{zone}"].median())
            row[f"enriched_{zone}"] = int((significant & (group[f"log2_{zone}"] > 0)).sum())
            row[f"depleted_{zone}"] = int((significant & (group[f"log2_{zone}"] < 0)).sum())
        rows.append(row)
    return pd.DataFrame(rows).sort_values("median_all", ascending=False, ignore_index=True)


def top_kmers(enrichment: pd.DataFrame, fdr: float, n: int) -> pd.DataFrame:
    """Each RBP's ``n`` k-mers with the highest RBP-specific enrichment.

    Only k-mers significantly enriched in the RBP itself (``q_all < fdr``, ``log2_all > 0``)
    are ranked, by ``specific_all``.
    """
    enriched = enrichment[(enrichment["q_all"] < fdr) & (enrichment["log2_all"] > 0)]
    ranked = enriched.sort_values(["rbp", "specific_all"], ascending=[True, False])
    top = ranked.groupby("rbp", sort=True).head(n).copy()
    top["rank"] = top.groupby("rbp").cumcount() + 1
    return top.reset_index(drop=True)


def rbp_summary(
    enrichment: pd.DataFrame, infos: Sequence[Mapping[str, Any]], fdr: float
) -> pd.DataFrame:
    """One row per RBP: windows, genes and how strongly its k-mers separate the classes."""
    rows = []
    for info in infos:
        mine = enrichment[enrichment["rbp"] == info["rbp"]]
        row = {
            key: info[key]
            for key in ("rbp", "windows_pos", "windows_neg", "genes", "centred_windows")
        }
        for zone in ("all", "flank"):
            significant = mine[f"q_{zone}"] < fdr
            row[f"enriched_{zone}"] = int((significant & (mine[f"log2_{zone}"] > 0)).sum())
            row[f"depleted_{zone}"] = int((significant & (mine[f"log2_{zone}"] < 0)).sum())
            row[f"max_log2_{zone}"] = float(mine[f"log2_{zone}"].max())
            row[f"max_specific_{zone}"] = float(mine[f"specific_{zone}"].max())
            # spread of the 4^k enrichments: how far the RBP's k-mer use departs from its negatives'
            row[f"sd_log2_{zone}"] = float(mine[f"log2_{zone}"].std(ddof=1))
        rows.append(row)
    return pd.DataFrame(rows).sort_values("rbp", ignore_index=True)


# ---------------------------------------------------------------- figures


def _running_mean(values: np.ndarray, width: int) -> np.ndarray:
    if width <= 1:
        return values
    kernel = np.ones(width) / width
    return np.convolve(np.pad(values, width // 2, mode="edge"), kernel, mode="valid")[: len(values)]


def _style(ax) -> None:
    ax.tick_params(colors=TEXT_2, length=0, labelsize=7.5)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(TEXT_2)
    ax.grid(color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)


def _profile(ax, rows: pd.DataFrame, smooth: int, near: int, title: str) -> None:
    offsets = rows["offset"].to_numpy()
    ax.axvspan(-near, near, color=GRID, alpha=0.7, linewidth=0)
    ax.axvline(0, color=TEXT_2, linewidth=0.6)
    for column, colour, name in (
        ("neg_rate", NEGATIVE_COLOR, "negatives"),
        ("pos_rate", POSITIVE_COLOR, "positives"),
    ):
        ax.plot(
            offsets,
            100 * _running_mean(rows[column].to_numpy(dtype=np.float64), smooth),
            color=colour,
            linewidth=1.3,
            label=name,
        )
    ax.set_title(title, loc="left", color=TEXT, fontsize=8.5)
    _style(ax)


def plot_shared(enrichment: pd.DataFrame, shared: pd.DataFrame, path: Path, n: int = 20) -> None:
    """Top shared k-mers: per-RBP enrichment (dots) and the median in the site vs flank zones."""
    import matplotlib.pyplot as plt

    top = shared.head(n).iloc[::-1].reset_index(drop=True)
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(9.2, 0.33 * n + 1.4), sharey=True, gridspec_kw={"width_ratios": [3, 2]}
    )
    rng = np.random.default_rng(0)
    for y, kmer in enumerate(top["kmer"]):
        values = enrichment.loc[enrichment["kmer"] == kmer, "log2_all"].to_numpy()
        left.scatter(
            values,
            y + rng.uniform(-0.15, 0.15, len(values)),
            s=10,
            color=POSITIVE_COLOR,
            alpha=0.45,
            linewidths=0,
            zorder=2,
        )
        left.scatter([np.median(values)], [y], s=40, color=TEXT, zorder=3)
        site, flank = top.loc[y, "median_site"], top.loc[y, "median_flank"]
        right.plot([flank, site], [y, y], color=GRID, linewidth=2, zorder=1)
        right.scatter(
            [site], [y], s=36, color=TEXT, zorder=3, label="site (±near)" if y == 0 else None
        )
        right.scatter(
            [flank],
            [y],
            s=36,
            facecolors="white",
            edgecolors=TEXT,
            linewidths=1.3,
            zorder=3,
            label="flank" if y == 0 else None,
        )
    for ax in (left, right):
        ax.axvline(0, color=TEXT_2, linewidth=0.8)
        _style(ax)
        ax.grid(axis="y", visible=False)
    left.set_yticks(
        range(len(top)), list(top["kmer"]), fontsize=8.5, color=TEXT, family="monospace"
    )
    left.set_xlabel(
        "log2 enrichment, all k-mers of the window\n(dots: RBPs; black: median)",
        color=TEXT,
        fontsize=8.5,
    )
    right.set_xlabel("median log2 enrichment over RBPs\nby zone", color=TEXT, fontsize=8.5)
    right.legend(frameon=False, fontsize=8, loc="lower right")
    left.set_title(
        f"The {n} k-mers most enriched at sites across RBPs (median)",
        loc="left",
        color=TEXT,
        fontsize=10.5,
    )
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def plot_rbp_profiles(
    positional: pd.DataFrame,
    top: pd.DataFrame,
    rbp: str,
    path: Path,
    smooth: int,
    near: int,
) -> None:
    """One RBP's top k-mers: rate at each offset from the site, positives vs negatives."""
    import matplotlib.pyplot as plt

    mine = top[top["rbp"] == rbp]
    kmers = list(mine["kmer"])
    if not kmers:
        return
    cols = min(len(kmers), 3)
    rows_n = int(np.ceil(len(kmers) / cols))
    fig, axes = plt.subplots(rows_n, cols, figsize=(3.3 * cols, 2.4 * rows_n + 0.5), squeeze=False)
    data = positional[positional["rbp"] == rbp]
    for ax, (_, row) in zip(axes.ravel(), mine.iterrows()):
        title = (
            f"{row['kmer']}  log2 {row['log2_all']:+.2f}, specific {row['specific_all']:+.2f}\n"
            f"site {row['log2_site']:+.2f}, flank {row['log2_flank']:+.2f}"
        )
        _profile(ax, data[data["kmer"] == row["kmer"]], smooth, near, title)
    for ax in axes.ravel()[len(kmers) :]:
        ax.set_visible(False)
    axes[0, 0].legend(frameon=False, fontsize=7.5)
    fig.supxlabel(
        "offset of the k-mer's start from the crosslinked nucleotide (nt)", color=TEXT, fontsize=8.5
    )
    fig.supylabel(
        f"k-mers starting there per 100 windows ({smooth}-nt running mean)",
        color=TEXT,
        fontsize=8.5,
    )
    fig.suptitle(
        f"{rbp}: top RBP-specific k-mers (train windows)",
        x=0.01,
        ha="left",
        color=TEXT,
        fontsize=10,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_profile_grid(
    positional: pd.DataFrame, top: pd.DataFrame, path: Path, smooth: int, near: int
) -> None:
    """Every RBP's top RBP-specific k-mer by offset: one small panel per RBP."""
    import matplotlib.pyplot as plt

    first = top[top["rank"] == 1].sort_values("rbp").reset_index(drop=True)
    cols = 7
    rows_n = int(np.ceil(len(first) / cols))
    fig, axes = plt.subplots(rows_n, cols, figsize=(2.3 * cols, 1.75 * rows_n + 0.8), squeeze=False)
    keyed = positional.set_index(["rbp", "kmer"]).sort_index()
    for ax, (_, row) in zip(axes.ravel(), first.iterrows()):
        data = keyed.loc[(row["rbp"], row["kmer"])].reset_index()
        _profile(ax, data, smooth, near, f"{row['rbp']}  {row['kmer']}")
        ax.tick_params(labelsize=6)
    for ax in axes.ravel()[len(first) :]:
        ax.set_visible(False)
    axes[0, 0].legend(frameon=False, fontsize=6.5)
    fig.supxlabel(
        "offset from the crosslinked nucleotide (nt); grey band: site zone", color=TEXT, fontsize=9
    )
    fig.supylabel(f"per 100 windows ({smooth}-nt running mean)", color=TEXT, fontsize=9)
    fig.suptitle(
        "Each RBP's top RBP-specific 4-mer: positives (blue) vs negatives (grey), train windows",
        x=0.01,
        ha="left",
        color=TEXT,
        fontsize=11,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(path, dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------- report


def write_report(
    out_dir: Path,
    rbps: pd.DataFrame,
    shared: pd.DataFrame,
    top: pd.DataFrame,
    settings: Mapping[str, Any],
) -> None:
    """``report.md``: method, shared k-mers, each RBP's top k-mers."""
    near, fdr = int(settings["near_site"]), float(settings["fdr"])
    lines = [
        "# 4-mer enrichment at eCLIP crosslink sites vs matched negatives (exploratory)",
        "",
        (
            f"{len(rbps)} HepG2 RBPs, {settings['split']} windows only. Enrichment: log2 of a 4-mer's "
            "frequency among the positives' 4-mers over that among the negatives' 4-mers (pseudocount "
            f"{settings['pseudocount']}). Zones: `site`, 4-mers covering a position within ±{near} nt of "
            "the crosslinked nucleotide; `flank`, all others; `all`, both. CIs and SEs: "
            f"{settings['bootstrap']['resamples']} resamples of whole train genes; p: Wald z on the "
            f"bootstrap SE; q: Benjamini-Hochberg over the 256 4-mers of one RBP and zone; significant: "
            f"q < {fdr}. `specific`: the enrichment minus its median over the other RBPs. 4-mers are "
            "written with U."
        ),
        "",
        (
            "Negatives are matched on gene, region and centre letter, so these differences come from the "
            "sequence around the site. They are associations in train windows, not binding specificities: "
            "UV crosslinking prefers uridines at the crosslinked nucleotide and its neighbours, so a 4-mer "
            "enriched in most RBPs and mainly in the site zone is more likely a crosslinking bias."
        ),
        "",
        "## 4-mers enriched across RBPs",
        "",
        "![](figures/shared_kmers.png)",
        "",
        "| 4-mer | median log2, all | median, site | median, flank | RBPs enriched (all) | RBPs depleted (all) | RBPs enriched (flank) |",
        "|---|---|---|---|---|---|---|",
    ]
    for _, r in shared.head(15).iterrows():
        lines.append(
            f"| `{r['kmer']}` | {r['median_all']:+.3f} | {r['median_site']:+.3f} | "
            f"{r['median_flank']:+.3f} | {r['enriched_all']} | {r['depleted_all']} | "
            f"{r['enriched_flank']} |"
        )
    lines += [
        "",
        "Most depleted across RBPs:",
        "",
        "| 4-mer | median log2, all | median, site | median, flank | RBPs depleted (all) |",
        "|---|---|---|---|---|",
    ]
    for _, r in shared.tail(10).iloc[::-1].iterrows():
        lines.append(
            f"| `{r['kmer']}` | {r['median_all']:+.3f} | {r['median_site']:+.3f} | "
            f"{r['median_flank']:+.3f} | {r['depleted_all']} |"
        )
    lines += [
        "",
        "## Each RBP's top RBP-specific 4-mers",
        "",
        (
            "Ranked by `specific_all` among the 4-mers significantly enriched in the RBP itself. "
            "Per-RBP profiles: `figures/positional/<RBP>.png`."
        ),
        "",
        "![](figures/positional_top.png)",
        "",
        "| RBP | train windows | genes | 4-mers enriched / depleted (all) | enriched (flank) | SD of log2 (all) | top 4-mers: specific (log2 all; site; flank) |",
        "|---|---|---|---|---|---|---|",
    ]
    for _, r in rbps.iterrows():
        mine = top[top["rbp"] == r["rbp"]]
        cells = "; ".join(
            f"`{t['kmer']}` {t['specific_all']:+.2f} ({t['log2_all']:+.2f}; {t['log2_site']:+.2f}; "
            f"{t['log2_flank']:+.2f})"
            for _, t in mine.iterrows()
        )
        lines.append(
            f"| {r['rbp']} | {r['windows_pos'] + r['windows_neg']:,} | {r['genes']:,} | "
            f"{r['enriched_all']} / {r['depleted_all']} | {r['enriched_flank']} | "
            f"{r['sd_log2_all']:.3f} | {cells or 'none'} |"
        )
    lines += [
        "",
        (
            "Tables: `enrichment.csv` (every RBP and 4-mer), `rbps.csv`, `shared_kmers.csv`, "
            "`top_kmers.csv`, `positional.parquet` (rate per offset and class), `offset_windows.csv` "
            "(its denominators). Settings and inputs: `manifest.json`."
        ),
        "",
    ]
    (out_dir / "report.md").write_text("\n".join(lines), encoding="utf-8")
