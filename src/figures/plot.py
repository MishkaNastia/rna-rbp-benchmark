"""Plot stage: the tracked CSVs in ``figures/`` -> the PNGs.

Reads nothing else: no storage root, no checkpoint, no GPU. Every figure uses the one palette
and the one set of model names of :mod:`src.analysis.style`.
"""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src.analysis.style import BASELINE_COLOR, MODEL_COLORS, TEXT_2, use_style

if TYPE_CHECKING:
    from matplotlib.figure import Figure
    from omegaconf import DictConfig

#: Model label (as the CSVs spell it) -> its colour. Everything else is the baseline grey.
COLORS: dict[str, str] = {
    "RNA-FM": MODEL_COLORS["rna_fm"],
    "RiNALMo-mega": MODEL_COLORS["rinalmo_mega"],
    "HydraRNA": MODEL_COLORS["hydra_rna"],
    "DNABERT-2": MODEL_COLORS["dnabert2"],
    "CORAL (released)": BASELINE_COLOR,
    "one-hot": BASELINE_COLOR,
}

#: Probing feature set -> the name every figure and table uses.
PROBE_LABELS: dict[str, str] = {
    "rna_fm_target": "RNA-FM",
    "rinalmo_mega_target": "RiNALMo-mega",
    "hydra_rna_target": "HydraRNA",
    "dnabert2_target": "DNABERT-2",
    "onehot": "one-hot",
}


def _read(cfg: DictConfig, name: str) -> pd.DataFrame:
    """Read one of the tracked CSVs of ``figures/``."""
    return pd.read_csv(Path(cfg.figures.dir) / name)


def _save(cfg: DictConfig, figure: Figure, name: str) -> None:
    """Write ``<name>.png`` into ``figures.dir`` at ``figures.dpi`` and say so."""
    path = Path(cfg.figures.dir) / f"{name}.png"
    figure.savefig(path, dpi=int(cfg.figures.dpi))
    plt.close(figure)
    print(f"{path.name:<44} {path.stat().st_size // 1024:>5} KB")


def _color(label: str) -> str:
    """Colour of a model label."""
    return COLORS.get(label, BASELINE_COLOR)


def plot_coral_validation(cfg: DictConfig) -> None:
    """Figure 1: validation accuracy, F1 and MCC of the four heads, and of released CORAL."""
    use_style()
    table = _read(cfg, "fig1_coral_validation.csv")
    folds = _read(cfg, "fig1_coral_validation_folds.csv")

    panel_a = table[(table.panel == "A") & table.is_selected]
    metrics = ("accuracy", "f1", "mcc")
    names = {"accuracy": "Accuracy", "f1": "F1", "mcc": "MCC"}
    models = [
        m for m in ("RNA-FM", "RiNALMo-mega", "HydraRNA", "DNABERT-2") if m in set(panel_a.model)
    ]

    figure, (left, right) = plt.subplots(
        1, 2, figsize=(9.2, 3.6), gridspec_kw={"width_ratios": [3.0, 1.0]}
    )
    width = 0.8 / len(models)
    for i, model in enumerate(models):
        values = [
            float(panel_a[(panel_a.model == model) & (panel_a.metric == m)].value.iloc[0])
            for m in metrics
        ]
        x = np.arange(len(metrics)) + i * width - 0.4 + width / 2
        bars = left.bar(x, values, width=width, color=_color(model), label=model)
        left.bar_label(bars, fmt="%.3f", fontsize=6.5, padding=2, color=TEXT_2)
    left.set_xticks(np.arange(len(metrics)), [names[m] for m in metrics])
    left.set_ylim(0, 1.0)
    left.set_ylabel("validation score")
    left.set_title(
        "A · CORAL head on four frozen encoders\nfold 256, epoch of best validation MCC", loc="left"
    )
    left.legend(ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.1))
    left.grid(axis="x", visible=False)

    panel_b = table[table.panel == "B"].set_index("metric").value
    values = [float(panel_b[m]) for m in ("accuracy", "f1", "mcc")]
    bars = right.bar(np.arange(3), values, width=0.6, color=BASELINE_COLOR)
    right.bar_label(bars, fmt="%.3f", fontsize=6.5, padding=2, color=TEXT_2)
    right.set_xticks(np.arange(3), [names[m] for m in metrics])
    right.set_ylim(0, 1.0)
    overlap = folds[folds.fold.astype(str) == "2161"].iloc[0]
    right.set_title(
        "B · released CORAL, fold 2161\n"
        f"{overlap.positives_seen_fraction:.1%} of these positive pairs\nwere training pairs",
        loc="left",
    )
    right.grid(axis="x", visible=False)
    figure.suptitle("")
    figure.tight_layout()
    _save(cfg, figure, "fig1_coral_validation")


def plot_linear_probing(cfg: DictConfig) -> None:
    """Figure 2: per-RBP test AUROC as violins, and each embedding against one-hot."""
    use_style()
    per_rbp = _read(cfg, "fig2_linear_probing.csv")
    summary = _read(cfg, "fig2_linear_probing_summary.csv")

    order = [f for f in PROBE_LABELS if f in set(per_rbp.feature_set)]
    data = [per_rbp[per_rbp.feature_set == f].auroc.to_numpy() for f in order]

    figure, ax = plt.subplots(figsize=(7.2, 4.0))
    parts = ax.violinplot(data, showextrema=False, widths=0.8)
    for body, feature in zip(parts["bodies"], order, strict=True):
        body.set_facecolor(_color(PROBE_LABELS[feature]))
        body.set_alpha(0.35)
        body.set_edgecolor(_color(PROBE_LABELS[feature]))
    for i, (feature, values) in enumerate(zip(order, data, strict=True), start=1):
        ax.scatter(
            np.full(values.size, i) + np.random.default_rng(0).uniform(-0.07, 0.07, values.size),
            values,
            s=5,
            color=_color(PROBE_LABELS[feature]),
            alpha=0.55,
            linewidths=0,
        )
        mean = float(summary[summary.feature_set == feature]["mean"].iloc[0])
        ax.hlines(mean, i - 0.3, i + 0.3, color=_color(PROBE_LABELS[feature]), linewidth=1.8)
        ax.text(i + 0.33, mean, f"{mean:.3f}", va="center", fontsize=7, color=TEXT_2)

    ax.set_xticks(range(1, len(order) + 1), [PROBE_LABELS[f] for f in order])
    ax.set_ylabel("test AUROC")
    n_rbps = int(summary.n.iloc[0])
    ax.set_title(
        f"Linear probes of frozen embeddings, {n_rbps} HepG2 RBPs\n"
        "one L2 logistic regression per RBP; the bar is the mean over RBPs",
        loc="left",
    )
    ax.grid(axis="x", visible=False)
    figure.tight_layout()
    _save(cfg, figure, "fig2_linear_probing")
    _plot_probes_against_onehot(cfg, per_rbp)


def _plot_probes_against_onehot(cfg: DictConfig, per_rbp: pd.DataFrame) -> None:
    """Figure 2, companion: one panel per frozen encoder, one dot per RBP, one-hot on x.

    Parameters
    ----------
    cfg : omegaconf.DictConfig
        ``conf/figures.yaml``.
    per_rbp : pandas.DataFrame
        ``fig2_linear_probing.csv``: ``rbp``, ``feature_set``, ``auroc``.
    """
    contrasts = _read(cfg, "fig2_linear_probing_contrasts.csv")
    contrasts = contrasts[contrasts.b == "onehot"].set_index("a")
    auroc = per_rbp.pivot(index="rbp", columns="feature_set", values="auroc")
    encoders = [f for f in PROBE_LABELS if f in contrasts.index]
    low, high = float(auroc.min().min()) - 0.01, float(auroc.max().max()) + 0.01

    figure, axes = plt.subplots(
        1, len(encoders), figsize=(2.6 * len(encoders), 3.4), sharex=True, sharey=True
    )
    for ax, feature in zip(np.atleast_1d(axes), encoders, strict=True):
        row = contrasts.loc[feature]
        label = PROBE_LABELS[feature]
        ax.plot([low, high], [low, high], color=TEXT_2, linewidth=0.9, linestyle="--", zorder=1)
        ax.scatter(
            auroc["onehot"],
            auroc[feature],
            s=14,
            color=_color(label),
            alpha=0.7,
            linewidths=0,
            zorder=2,
        )
        ax.set_title(
            f"{label}\nmean difference {row['mean']:+.3f}\n"
            f"better than one-hot in {int(row.rbps_a_better)} of {int(row.n)} RBPs",
            loc="left",
            fontsize=8,
        )
        ax.set_xlim(low, high)
        ax.set_ylim(low, high)
        ax.set_aspect("equal")
        ax.set_xlabel("one-hot test AUROC")
    np.atleast_1d(axes)[0].set_ylabel("embedding test AUROC")
    figure.tight_layout()
    _save(cfg, figure, "fig2_linear_probing_vs_onehot")


def plot_zero_shot_length(cfg: DictConfig) -> None:
    """Figure 3: AUROC against window length, and every encoder at 1,001 nt."""
    use_style()
    table = _read(cfg, "fig3_zero_shot_length.csv")
    auroc = table[(table.metric == "auroc") & (table.group == "all")]

    figure, (left, right) = plt.subplots(
        1, 2, figsize=(9.6, 3.8), gridspec_kw={"width_ratios": [1.15, 1.0]}
    )
    for arm, label in (("pretrained_dnabert2", "CORAL (released)"), ("frozen_rna_fm", "RNA-FM")):
        series = auroc[auroc.arm == arm].sort_values("length")
        if series.empty:
            continue
        color = _color("CORAL (released)" if arm == "pretrained_dnabert2" else "RNA-FM")
        left.errorbar(
            series.length,
            series["mean"],
            yerr=[series["mean"] - series.rbps_low, series.rbps_high - series["mean"]],
            marker="o",
            markersize=4,
            capsize=2,
            linewidth=1.4,
            color=color,
            label=label if arm == "pretrained_dnabert2" else "CORAL head, frozen RNA-FM",
        )
    left.axhline(0.5, color=TEXT_2, linewidth=0.9, linestyle="--")
    left.text(105, 0.5015, "chance", fontsize=7, color=TEXT_2)
    left.set_xscale("log")
    left.set_xticks(
        list(cfg.figures.zero_shot.lengths), [str(x) for x in cfg.figures.zero_shot.lengths]
    )
    left.set_xlabel("window length (nt)")
    left.set_ylabel("macro-RBP AUROC")
    left.set_title(
        "A · zero-shot on eCLIP, by window length\n98 RBPs, 95 % CI over RBPs", loc="left"
    )
    left.legend(loc="lower right")

    at_1001 = auroc[(auroc.length == 1001) & (auroc.source.str.startswith("P2"))].copy()
    at_1001["display"] = [
        "CORAL (released)" if a == "pretrained_dnabert2" else f"frozen {e}"
        for a, e in zip(at_1001.arm, at_1001.encoder, strict=True)
    ]
    at_1001 = at_1001.sort_values("mean", ascending=False)
    y = np.arange(len(at_1001))
    right.barh(
        y,
        at_1001["mean"],
        xerr=[at_1001["mean"] - at_1001.rbps_low, at_1001.rbps_high - at_1001["mean"]],
        color=[
            _color(d) if d.startswith("CORAL") else _color(e)
            for d, e in zip(at_1001.display, at_1001.encoder, strict=True)
        ],
        height=0.62,
        error_kw={"elinewidth": 1.0, "capsize": 2, "ecolor": TEXT_2},
    )
    for i, (value, high) in enumerate(zip(at_1001["mean"], at_1001.rbps_high, strict=True)):
        right.text(high + 0.0015, i, f"{value:.4f}", va="center", fontsize=7, color=TEXT_2)
    right.axvline(0.5, color=TEXT_2, linewidth=0.9, linestyle="--")
    right.set_yticks(y, at_1001.display)
    right.set_xlim(0.44, 0.525)
    right.set_xlabel("macro-RBP AUROC")
    right.set_title(
        "B · every evaluated encoder at 1,001 nt\nsame sites, 95 % CI over RBPs", loc="left"
    )
    right.grid(axis="y", visible=False)
    right.invert_yaxis()
    figure.tight_layout()
    _save(cfg, figure, "fig3_zero_shot_length")


def plot_sequence_context(cfg: DictConfig) -> None:
    """Figure 4: paired AUROC differences between a wider encoder input and the 201-nt control."""
    use_style()
    differences = _read(cfg, "fig4_sequence_context_differences.csv")
    rows = differences[
        (differences.cell_line == "all")
        & (differences.subset == "all")
        & (differences.metric == "auroc")
        & differences.name.str.contains(" - window")
    ].copy()
    rows["arm"] = [CONTEXT_LABELS.get(n, n) for n in rows.name]
    rows["encoder"] = ["RNA-FM" if e.startswith("RNA-FM") else "HydraRNA" for e in rows.experiment]
    order = {name: i for i, name in enumerate(cfg.figures.context.experiments)}
    rows = rows.sort_values(
        ["experiment", "mean"], key=lambda c: c.map(order) if c.name == "experiment" else c
    )

    figure, ax = plt.subplots(figsize=(8.8, 0.42 * len(rows) + 1.6))
    for i, (_, r) in enumerate(rows.iterrows()):
        color = _color(r.encoder)
        ax.plot([r.ci_low, r.ci_high], [i, i], color=color, linewidth=1.6, solid_capstyle="butt")
        for x in (r.ci_low, r.ci_high):
            ax.plot([x, x], [i - 0.12, i + 0.12], color=color, linewidth=1.2)
        ax.plot(r["mean"], i, "o", markersize=6, color=color, zorder=3)
        ax.text(
            0.062,
            i,
            f"{r['mean']:+.4f}  [{r.ci_low:+.4f}, {r.ci_high:+.4f}]   p = {r.wilcoxon_p:.2g}",
            va="center",
            fontsize=7,
            color=TEXT_2,
        )
    ax.axvline(0.0, color=TEXT_2, linewidth=0.9, linestyle="--")
    ax.set_yticks(
        range(len(rows)), [f"{r.experiment}\n{r.arm}" for _, r in rows.iterrows()], fontsize=7.5
    )
    ax.set_xlabel("AUROC difference against the 201 nt window, paired over RBPs")
    ax.set_xlim(-0.03, 0.115)
    ax.set_xticks(np.arange(-0.02, 0.05, 0.01))
    ax.set_title(
        "Wider encoder input, same 201-nt readout\n"
        "95 % CI over RBPs; each experiment has its own site subset",
        loc="left",
    )
    ax.grid(axis="y", visible=False)
    ax.invert_yaxis()
    figure.tight_layout()
    _save(cfg, figure, "fig4_sequence_context")


#: Difference name in the context summaries -> what figure 4 calls it.
CONTEXT_LABELS: dict[str, str] = {
    "context - window": "201 nt read from 1,001 nt",
    "whole_window - window": "1,001 nt window",
    "context_1001 - window_201": "201 nt read from 1,001 nt",
    "context_4095 - window_201": "201 nt read from 4,095 nt",
    "context_10239 - window_201": "201 nt read from 10,239 nt",
    "full_context - window_201": "201 nt read from the whole pre-mRNA",
}
