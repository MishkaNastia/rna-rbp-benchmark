"""Draw every figure from the tracked tables: one figure per experiment and metric.

    python analysis/figures.py

Writes ``figures/<experiment>_<metric>.{pdf,png}``. All figures share one style (white
background, one typeface, no titles or panel labels, light horizontal gridlines) and one colour
per representation. MuSIC configurations, which all use RiNALMo-giga, are tints of the RiNALMo
colour. Captions belong in the report and README, not in the image.
"""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from tables import FROZEN, INPUT, LENGTHS, MODELS, MUSIC, PROBES, mean_ci

OUT = INPUT  # figures are written next to the tables they are drawn from
# Figures used by the (untracked, local) manuscript. reproduce.py copies them to report/figures/
# when that folder exists, so the manuscript never holds an independently maintained copy.
REPORT_FIGURES = {
    "fig1_coral_context",
    "fig2_representations",
    "fig3_music",
    "01_validation_mcc",
    "02_probing_auroc",
    "02_probing_scatter_rna_fm",
    "02_probing_scatter_rinalmo_mega",
    "02_probing_scatter_hydra_rna",
    "02_probing_scatter_dnabert2",
    "03_transfer_auroc",
    "04_context_auroc",
    "05_music_auroc",
    "05_music_permutation_auroc",
    "05_music_vs_probe",
}

COLORS = {
    "RNA-FM": "#58A6A6",
    "RiNALMo-mega": "#439879",
    "HydraRNA": "#E3B352",
    "DNABERT-2": "#AD345F",
    "One-hot": "#A5A7AD",
    "Released CORAL": "#526D91",
}
MUSIC_COLORS = dict(zip(MUSIC, ("#A8D1C1", "#439879", "#285C49"), strict=True))
LABELS = {
    "auroc": "AUROC",
    "auprc": "AUPRC",
    "mcc": "MCC",
    "accuracy": "Accuracy",
    "f1": "F1 (positive class)",
    "balanced_accuracy": "Balanced accuracy",
    "macro_f1": "Macro-F1",
    "f1_macro": "Macro-F1",
    "within_gene_auroc": "Within-gene AUROC",
}
INK = "#222222"
GRID = "#E6E6E6"
plt.rcParams.update(
    {
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "font.family": "DejaVu Sans",
        "font.size": 8,
        "axes.labelsize": 8,
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "legend.fontsize": 7.5,
        "legend.frameon": False,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": INK,
        "axes.linewidth": 0.6,
        "axes.labelcolor": INK,
        "text.color": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "axes.grid": True,
        "axes.grid.axis": "y",
        "grid.color": GRID,
        "grid.linewidth": 0.5,
        "axes.axisbelow": True,
        "pdf.fonttype": 42,
        "lines.linewidth": 1.2,
    }
)
WIDTH = 3.25  # one column, inches


def save(fig, name):
    OUT.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"{name}.{ext}", dpi=300, bbox_inches="tight", pad_inches=0.02,
                    metadata={"CreationDate": None} if ext == "pdf" else None)
    plt.close(fig)


def chance(ax, y=0.5):
    ax.axhline(y, color="#9A9A9A", lw=0.7, ls=(0, (3, 3)), zorder=1)


def violins(ax, groups, colors, ylabel, ref=None):
    """One violin per group over RBPs, with the mean and its 95% t interval across RBPs."""
    data = [np.asarray(v, dtype=float) for v in groups.values()]
    data = [v[~np.isnan(v)] for v in data]
    parts = ax.violinplot(data, positions=range(len(data)), widths=0.75, showextrema=False)
    for body, label in zip(parts["bodies"], groups, strict=True):
        body.set_facecolor(colors[label])
        body.set_edgecolor(colors[label])
        body.set_alpha(0.55)
        body.set_linewidth(0.6)
    for i, values in enumerate(data):
        m, h = mean_ci(values)
        ax.vlines(i, m - h, m + h, color=INK, lw=1.2, zorder=3)
        ax.scatter(i, m, s=14, color="white", edgecolor=INK, lw=0.8, zorder=4)
    ax.set_xticks(range(len(groups)), list(groups), rotation=30, ha="right", rotation_mode="anchor")
    ax.set_xlim(-0.6, len(groups) - 0.4)
    ax.set_ylabel(ylabel)
    ax.tick_params(axis="x", length=0)
    if ref is not None:
        chance(ax, ref)


def validation_ax(ax, metric, legend=True):
    """Per-epoch validation curve of the four frozen-encoder CORAL heads (fold 256)."""
    epochs = pd.read_csv(INPUT / "01_validation_epochs.csv").query("phase == 'validation'")
    for model in MODELS.values():
        run = epochs[epochs.model == model].sort_values("epoch")
        ax.plot(run.epoch, run[metric], color=COLORS[model], label=model, marker="o", ms=2.5)
        best = run[run.selected]
        ax.scatter(best.epoch, best[metric], s=36, facecolor="white",
                   edgecolor=COLORS[model], lw=1.2, zorder=4)
    ax.set_xticks(range(1, 11))
    ax.set_xlabel("Epoch")
    ax.set_ylabel(LABELS[metric])
    if legend:
        ax.legend(ncol=4, loc="lower center", bbox_to_anchor=(0.5, 1.0), handlelength=1.2,
                  columnspacing=0.8)


def selected_ax(ax):
    """Validation MCC and F1 of each frozen-encoder head at its selected epoch (fold 256)."""
    sel = pd.read_csv(INPUT / "01_validation_selected.csv")
    sel = sel[sel.fold == 256].set_index("model").loc[list(MODELS.values())]
    x = np.arange(len(sel))
    ax.grid(axis="y", visible=True)
    for i, (metric, hatch, alpha) in enumerate((("mcc", None, 0.95), ("f1", "///", 0.45))):
        ax.bar(x + (i - 0.5) * 0.38, sel[metric], width=0.36,
               color=[COLORS[m] for m in sel.index], alpha=alpha, hatch=hatch,
               edgecolor="white", linewidth=0.4, label={"mcc": "MCC", "f1": "F1"}[metric])
    ax.set_xticks(x, list(sel.index), rotation=30, ha="right", rotation_mode="anchor")
    ax.tick_params(axis="x", length=0)
    ax.set_ylabel("MCC / F1")
    ax.set_ylim(0, 0.95)
    handles = [plt.Rectangle((0, 0), 1, 1, facecolor="#8A8A8A", alpha=0.95),
               plt.Rectangle((0, 0), 1, 1, facecolor="#8A8A8A", alpha=0.45, hatch="///")]
    ax.legend(handles, ["MCC", "F1"], ncol=2, loc="upper center", fontsize=6.5,
              handlelength=1.1, columnspacing=0.8, handleheight=0.9)


def validation_figures():
    for metric in ("mcc", "accuracy", "f1"):
        fig, ax = plt.subplots(figsize=(WIDTH, 2.1))
        validation_ax(ax, metric)
        save(fig, f"01_validation_{metric}")


def probing_figures():
    wide = pd.read_csv(INPUT / "02_probing_per_rbp.csv").pivot(index="rbp", columns="feature_set")
    for metric in ("auroc", "balanced_accuracy", "macro_f1", "mcc"):
        fig, ax = plt.subplots(figsize=(WIDTH, 2.3))
        violins(ax, {PROBES[k]: wide[metric][k] for k in PROBES}, COLORS, LABELS[metric],
                ref=0.5 if metric != "mcc" else 0)
        save(fig, f"02_probing_{metric}")
    auroc = wide["auroc"]
    fig, ax = plt.subplots(figsize=(WIDTH, 2.3))
    deltas = {PROBES[k]: auroc[k] - auroc.onehot for k in PROBES if k != "onehot"}
    violins(ax, deltas, COLORS, "ΔAUROC vs. one-hot", ref=0)
    save(fig, "02_probing_delta_auroc")


def transfer_ax(ax, metric, legend=True):
    """Zero-shot site-level performance by scored window length, with the frozen heads."""
    per = pd.read_csv(INPUT / "03_transfer_matched_per_rbp.csv")
    positions = np.arange(len(LENGTHS))
    stats = [mean_ci(per.loc[per.run == f"pretrained_dnabert2_l{n}", metric]) for n in LENGTHS]
    m, h = map(np.array, zip(*stats, strict=True))
    ax.fill_between(positions, m - h, m + h, color=COLORS["Released CORAL"], alpha=0.15, lw=0)
    ax.plot(positions, m, color=COLORS["Released CORAL"], marker="o", ms=3,
            label="Released CORAL")
    for i, (run, label) in enumerate(FROZEN.items()):
        mm, hh = mean_ci(per.loc[per.run == run, metric])
        ax.errorbar(positions[-1] + 0.18 * (i + 1), mm, yerr=hh, fmt="s", ms=3.5, capsize=2,
                    elinewidth=1, color=COLORS[label], label=f"{label} (frozen)")
    chance(ax)
    ax.set_xticks(positions, [f"{n:,}" for n in LENGTHS])
    ax.set_xlim(-0.3, positions[-1] + 0.85)
    ax.set_xlabel("Scored window (nt)")
    ax.set_ylabel(LABELS[metric])
    if legend:
        ax.legend(ncol=2, loc="lower center", bbox_to_anchor=(0.5, 1.0), handlelength=1.2,
                  columnspacing=0.8)


def transfer_figures():
    for metric in ("auroc", "auprc", "balanced_accuracy", "macro_f1"):
        fig, ax = plt.subplots(figsize=(WIDTH, 2.2))
        transfer_ax(ax, metric)
        save(fig, f"03_transfer_{metric}")


CONTEXT_ROWS = [
    ("RNA-FM", "context - window", "RNA-FM", "RNA-FM, 1,001 nt"),
    ("HydraRNA (full gene)", "context_1001 - window_201", "HydraRNA", "HydraRNA short genes, 1,001 nt"),
    ("HydraRNA (full gene)", "full_context - window_201", "HydraRNA", "HydraRNA short genes, full gene"),
    ("HydraRNA (to 10 kb)", "context_1001 - window_201", "HydraRNA", "HydraRNA long genes, 1,001 nt"),
    ("HydraRNA (to 10 kb)", "context_4095 - window_201", "HydraRNA", "HydraRNA long genes, 4,095 nt"),
    ("HydraRNA (to 10 kb)", "context_10239 - window_201", "HydraRNA", "HydraRNA long genes, 10,239 nt"),
]


def context_ax(ax, metric, labels=None):
    """Paired change from extending encoder context at a fixed 201-nt readout."""
    paired = pd.read_csv(INPUT / "04_context_paired.csv")
    d = paired[paired.metric == metric].set_index(["experiment", "name"])
    ax.grid(axis="y", visible=False)
    ax.grid(axis="x", visible=True)
    ax.axvline(0, color="#9A9A9A", lw=0.7, ls=(0, (3, 3)))
    for y, (exp, name, enc, _) in enumerate(CONTEXT_ROWS):
        r = d.loc[(exp, name)]
        ax.errorbar(r["mean"], y, xerr=[[r["mean"] - r.ci_low], [r.ci_high - r["mean"]]],
                    fmt="o", ms=4, capsize=2, elinewidth=1, color=COLORS[enc])
    ax.set_yticks(range(len(CONTEXT_ROWS)), labels or [r[-1] for r in CONTEXT_ROWS])
    ax.set_ylim(len(CONTEXT_ROWS) - 0.5, -0.5)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel(f"Δ{LABELS[metric]} vs. direct 201-nt encoding")


def context_figures():
    for metric in ("auroc", "within_gene_auroc"):
        fig, ax = plt.subplots(figsize=(WIDTH, 2.2))
        context_ax(ax, metric)
        save(fig, f"04_context_{metric}")


def music_figures():
    per = pd.read_csv(INPUT / "05_music_per_rbp.csv")
    models = MUSIC
    for metric in ("auroc", "auprc", "balanced_accuracy", "f1_macro"):
        real = per[per.variant == "real"].pivot(index="rbp", columns="model", values=metric)
        fig, ax = plt.subplots(figsize=(WIDTH, 2.3))
        violins(ax, {m: real[m] for m in models}, MUSIC_COLORS, LABELS[metric], ref=0.5)
        save(fig, f"05_music_{metric}")
    wide = per.pivot_table(index=["model", "rbp"], columns="variant", values="auroc")
    fig, ax = plt.subplots(figsize=(WIDTH, 2.3))
    deltas = {m: (wide.loc[m].real - wide.loc[m].permuted) for m in models}
    violins(ax, deltas, MUSIC_COLORS, "ΔAUROC (correct − permuted protein)", ref=0)
    save(fig, "05_music_permutation_auroc")


def paired_scatter(ax, x, y, color, lim):
    """Per-RBP scatter of two paired AUROCs on equal axes, with the y = x reference."""
    ax.grid(False)
    ax.plot(lim, lim, color="#9A9A9A", lw=0.8, ls=(0, (4, 3)), zorder=1)
    ax.scatter(x, y, s=11, color=color, edgecolor="white", lw=0.3, alpha=0.9, zorder=3)
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_aspect("equal")
    ticks = np.arange(np.ceil(lim[0] * 10) / 10, lim[1] + 1e-9, 0.1)
    ax.set_xticks(ticks)
    ax.set_yticks(ticks)


def probing_scatter():
    """Per-RBP probe AUROC of each language model against positional one-hot (one figure each)."""
    wide = pd.read_csv(INPUT / "02_probing_per_rbp.csv").pivot(index="rbp", columns="feature_set",
                                                                 values="auroc")
    stats = pd.read_csv(INPUT / "06_statistics_paired.csv").set_index("comparison")
    lim = (0.62, 0.92)
    if wide.min().min() < lim[0] or wide.max().max() > lim[1]:
        raise ValueError("Probe AUROCs fall outside the shared axis range")
    for key in ("rna_fm", "rinalmo_mega", "hydra_rna", "dnabert2"):
        label = PROBES[f"{key}_target"]
        r = stats.loc[f"{label} - one-hot"]
        fig, ax = plt.subplots(figsize=(1.62, 1.62))
        paired_scatter(ax, wide.onehot, wide[f"{key}_target"], COLORS[label], lim)
        num = lambda v: f"{v:+.3f}".replace("-", "\u2212")
        ax.text(0.04, 0.97, label, transform=ax.transAxes, va="top", ha="left", fontsize=7,
                fontweight="bold", color=COLORS[label])
        ax.text(0.97, 0.03, f"{int(r.n_positive)}/{int(r.n)} RBPs above\nmean Δ {num(r['mean'])}\n"
                f"95% CI [{num(r.ci_low)}, {num(r.ci_high)}]",
                transform=ax.transAxes, va="bottom", ha="right", fontsize=6, linespacing=1.2,
                zorder=5, bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.85, "pad": 1.0})
        ax.set_xlabel("AUROC, one-hot")
        ax.set_ylabel("AUROC, embedding")
        save(fig, f"02_probing_scatter_{key}")


def music_vs_probe():
    """Per-RBP held-out AUROC of joint MuSIC (centre-20k) against the RNA-FM linear probe."""
    probe = pd.read_csv(INPUT / "02_probing_per_rbp.csv").query("feature_set == 'rna_fm_target'")
    music = pd.read_csv(INPUT / "05_music_per_rbp.csv").query(
        "variant == 'real' and model == 'centre 20k'")
    both = probe.set_index("rbp").auroc.to_frame("probe").join(music.set_index("rbp").auroc)
    fig, ax = plt.subplots(figsize=(2.2, 2.2))
    paired_scatter(ax, both.probe, both.auroc, MUSIC_COLORS["centre 20k"], (0.62, 0.92))
    ax.set_xlabel("AUROC, RNA-FM linear probe")
    ax.set_ylabel("AUROC, MuSIC centre-20k")
    save(fig, "05_music_vs_probe")



# ---------------------------------------------------------------------------------------------
# Composite figures of the manuscript. They draw from the same tracked CSVs as the single-metric
# figures above, through the shared *_ax helpers, so no result is maintained in two places.

def panel_label(ax, letter, x=-0.22, y=1.04):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom",
            ha="left")


def stars(p):
    """Marker for an adjusted p-value. n.s. means inconclusive, not equivalent."""
    return "***" if p < 1e-3 else "**" if p < 1e-2 else "*" if p < 0.05 else "n.s."


def bracket(ax, i, j, y, text, tick=0.012):
    ax.plot([i, i, j, j], [y, y + tick, y + tick, y], color=INK, lw=0.6, clip_on=False)
    ax.text((i + j) / 2, y + tick * 1.05, text, ha="center", va="bottom", fontsize=6.5)


def forest_ax(ax, rows, stats, xlabel, annotate=True):
    """Mean paired difference with its 95% t-interval, one row per comparison."""
    ax.grid(axis="y", visible=False)
    ax.grid(axis="x", visible=True)
    ax.axvline(0, color="#9A9A9A", lw=0.7, ls=(0, (3, 3)))
    for y, (key, label, colour) in enumerate(rows):
        r = stats.loc[key]
        ax.errorbar(r["mean"], y, xerr=[[r["mean"] - r.ci_low], [r.ci_high - r["mean"]]],
                    fmt="o", ms=4, capsize=2, elinewidth=1, color=colour)
        if annotate:
            ax.text(1.02, y, stars(r.holm_wilcoxon_p), transform=ax.get_yaxis_transform(),
                    va="center", ha="left", fontsize=6.5)
    ax.set_yticks(range(len(rows)), [r[1] for r in rows])
    ax.set_ylim(len(rows) - 0.5, -0.5)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel(xlabel)


def main_figure_1():
    """Figure 1: the two sequence-context strategies (A, B).

    Pair-level validation is a table in the manuscript, not a panel: selected_ax() draws the same
    numbers for anyone who wants them as a figure.
    """
    fig = plt.figure(figsize=(5.1, 2.3))
    gs = fig.add_gridspec(1, 2, width_ratios=(1.05, 0.95), wspace=0.8)
    ax_b, ax_c = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])

    transfer_ax(ax_b, "auroc", legend=False)
    handles, labels = ax_b.get_legend_handles_labels()
    ax_b.legend(handles, [l.replace(" (frozen)", "") for l in labels], ncol=2, loc="lower center",
                bbox_to_anchor=(0.5, 1.0), handlelength=1.1, columnspacing=0.8, labelspacing=0.2,
                fontsize=6.5)
    ax_b.set_ylabel("Site-level AUROC")
    for tick in ax_b.get_xticklabels():
        tick.set_rotation(45)
        tick.set_ha("right")
    panel_label(ax_b, "A", x=-0.26, y=1.22)

    context_ax(ax_c, "auroc", labels=["RNA-FM\n1,001 nt", "HydraRNA short\n1,001 nt",
                                      "HydraRNA short\nfull gene", "HydraRNA long\n1,001 nt",
                                      "HydraRNA long\n4,095 nt", "HydraRNA long\n10,239 nt"])
    ax_c.tick_params(axis="y", labelsize=6.5)
    ax_c.set_xlabel("ΔAUROC vs. 201-nt encoding")
    panel_label(ax_c, "B", x=-0.5, y=1.22)
    save(fig, "fig1_coral_context")


def main_figure_2():
    """Figure 2: probe AUROC by representation (A) and the paired gain over one-hot (B)."""
    wide = pd.read_csv(INPUT / "02_probing_per_rbp.csv").pivot(index="rbp", columns="feature_set",
                                                               values="auroc")
    stats = pd.read_csv(INPUT / "06_statistics_paired.csv").set_index("comparison")
    order = ["onehot", "dnabert2_target", "rna_fm_target", "rinalmo_mega_target",
             "hydra_rna_target"]

    fig = plt.figure(figsize=(WIDTH, 3.0))
    gs = fig.add_gridspec(2, 1, height_ratios=(1.2, 1.0), hspace=0.8)
    ax_a, ax_b = fig.add_subplot(gs[0]), fig.add_subplot(gs[1])

    groups = {PROBES[k]: wide[k] for k in order}
    violins(ax_a, groups, COLORS, "Held-out AUROC", ref=0.5)
    rng = np.random.default_rng(1)
    for i, values in enumerate(groups.values()):
        ax_a.scatter(i + rng.normal(0, 0.05, len(values)), values, s=3, color=INK, alpha=0.3,
                     lw=0, zorder=2)
    ax_a.set_ylim(0.48, 0.95)
    panel_label(ax_a, "A", x=-0.17, y=1.0)

    rows = [(f"{PROBES[k]} - one-hot", PROBES[k], COLORS[PROBES[k]])
            for k in order if k != "onehot"]
    forest_ax(ax_b, rows, stats, "ΔAUROC vs. one-hot")
    panel_label(ax_b, "B", x=-0.17, y=1.04)
    save(fig, "fig2_representations")


def main_figure_3():
    """Figure 3: MuSIC against the probes (A) and its protein-permutation effect (B)."""
    probe = pd.read_csv(INPUT / "02_probing_per_rbp.csv").pivot(index="rbp",
                                                                columns="feature_set",
                                                                values="auroc")
    per = pd.read_csv(INPUT / "05_music_per_rbp.csv")
    music = per.query("variant == 'real'").pivot(index="rbp", columns="model", values="auroc")
    paired = per.pivot_table(index=["model", "rbp"], columns="variant", values="auroc")
    stats = pd.read_csv(INPUT / "06_statistics_paired.csv").set_index("comparison")

    fig = plt.figure(figsize=(WIDTH, 3.1))
    gs = fig.add_gridspec(2, 1, height_ratios=(1.3, 1.0), hspace=0.85)
    ax_a, ax_b = fig.add_subplot(gs[0]), fig.add_subplot(gs[1])

    names = ["One-hot\nprobe", "RNA-FM\nprobe", "MuSIC\ngpool-5k", "MuSIC\ncentre-5k",
             "MuSIC\ncentre-20k"]
    groups = dict(zip(names, (probe.onehot, probe.rna_fm_target, music["gpool 5k"],
                              music["centre 5k"], music["centre 20k"]), strict=True))
    colors = dict(zip(names, (COLORS["One-hot"], COLORS["RNA-FM"], MUSIC_COLORS["gpool 5k"],
                              MUSIC_COLORS["centre 5k"], MUSIC_COLORS["centre 20k"]), strict=True))
    violins(ax_a, groups, colors, "Held-out AUROC", ref=0.5)
    ax_a.set_xticks(range(5), names, rotation=0, ha="center")
    ax_a.tick_params(axis="x", labelsize=6.3)
    rng = np.random.default_rng(1)
    for i, values in enumerate(groups.values()):
        ax_a.scatter(i + rng.normal(0, 0.05, len(values)), values, s=3, color=INK, alpha=0.3,
                     lw=0, zorder=2)
    ax_a.set_ylim(0.48, 1.04)
    for i, j, key, y in ((2, 3, "MuSIC centre 5k - gpool 5k", 0.90),
                         (3, 4, "MuSIC centre 20k - centre 5k", 0.90),
                         (1, 4, "MuSIC centre 20k - RNA-FM probe", 0.955)):
        bracket(ax_a, i, j, y, stars(stats.loc[key].holm_wilcoxon_p))
    panel_label(ax_a, "A", x=-0.17, y=1.0)

    deltas = {m.replace(" ", "-"): (paired.loc[m].real - paired.loc[m].permuted) for m in MUSIC}
    violins(ax_b, deltas, {m.replace(" ", "-"): MUSIC_COLORS[m] for m in MUSIC},
            "ΔAUROC (correct −\npermuted)", ref=0)
    ax_b.set_xticks(range(3), list(deltas), rotation=0, ha="center")
    for i, m in enumerate(MUSIC):
        ax_b.text(i, ax_b.get_ylim()[1], stars(stats.loc[f"MuSIC {m}: correct - permuted protein"]
                                               .holm_wilcoxon_p), ha="center", va="bottom",
                  fontsize=6.5)
    panel_label(ax_b, "B", x=-0.26, y=1.04)
    save(fig, "fig3_music")


ALL = (validation_figures, probing_figures, probing_scatter, transfer_figures, context_figures,
       music_figures, music_vs_probe, main_figure_1, main_figure_2, main_figure_3)

if __name__ == "__main__":
    for plot in ALL:
        plot()
