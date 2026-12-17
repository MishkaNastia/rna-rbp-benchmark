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


def validation_figures():
    epochs = pd.read_csv(INPUT / "01_validation_epochs.csv").query("phase == 'validation'")
    for metric in ("mcc", "accuracy", "f1"):
        fig, ax = plt.subplots(figsize=(WIDTH, 2.1))
        for model in MODELS.values():
            run = epochs[epochs.model == model].sort_values("epoch")
            ax.plot(run.epoch, run[metric], color=COLORS[model], label=model, marker="o", ms=2.5)
            best = run[run.selected]
            ax.scatter(best.epoch, best[metric], s=36, facecolor="white",
                       edgecolor=COLORS[model], lw=1.2, zorder=4)
        ax.set_xticks(range(1, 11))
        ax.set_xlabel("Epoch")
        ax.set_ylabel(LABELS[metric])
        ax.legend(ncol=4, loc="lower center", bbox_to_anchor=(0.5, 1.0), handlelength=1.2, columnspacing=0.8)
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


def transfer_figures():
    per = pd.read_csv(INPUT / "03_transfer_matched_per_rbp.csv")
    positions = np.arange(len(LENGTHS))
    for metric in ("auroc", "auprc", "balanced_accuracy", "macro_f1"):
        fig, ax = plt.subplots(figsize=(WIDTH, 2.2))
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
        ax.legend(ncol=2, loc="lower center", bbox_to_anchor=(0.5, 1.0), handlelength=1.2, columnspacing=0.8)
        save(fig, f"03_transfer_{metric}")


def context_figures():
    paired = pd.read_csv(INPUT / "04_context_paired.csv")
    rows = [
        ("RNA-FM", "context - window", "RNA-FM", "RNA-FM, 1,001 nt"),
        ("HydraRNA (full gene)", "context_1001 - window_201", "HydraRNA", "HydraRNA short genes, 1,001 nt"),
        ("HydraRNA (full gene)", "full_context - window_201", "HydraRNA", "HydraRNA short genes, full gene"),
        ("HydraRNA (to 10 kb)", "context_1001 - window_201", "HydraRNA", "HydraRNA long genes, 1,001 nt"),
        ("HydraRNA (to 10 kb)", "context_4095 - window_201", "HydraRNA", "HydraRNA long genes, 4,095 nt"),
        ("HydraRNA (to 10 kb)", "context_10239 - window_201", "HydraRNA", "HydraRNA long genes, 10,239 nt"),
    ]
    for metric in ("auroc", "within_gene_auroc"):
        d = paired[paired.metric == metric].set_index(["experiment", "name"])
        fig, ax = plt.subplots(figsize=(WIDTH, 2.2))
        ax.grid(axis="y", visible=False)
        ax.grid(axis="x", visible=True)
        ax.axvline(0, color="#9A9A9A", lw=0.7, ls=(0, (3, 3)))
        for y, (exp, name, enc, _) in enumerate(rows):
            r = d.loc[(exp, name)]
            ax.errorbar(r["mean"], y, xerr=[[r["mean"] - r.ci_low], [r.ci_high - r["mean"]]],
                        fmt="o", ms=4, capsize=2, elinewidth=1, color=COLORS[enc])
        ax.set_yticks(range(len(rows)), [r[-1] for r in rows])
        ax.set_ylim(len(rows) - 0.5, -0.5)
        ax.tick_params(axis="y", length=0)
        ax.set_xlabel(f"Δ{LABELS[metric]} vs. direct 201-nt encoding")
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


ALL = (validation_figures, probing_figures, probing_scatter, transfer_figures, context_figures,
       music_figures, music_vs_probe)

if __name__ == "__main__":
    for plot in ALL:
        plot()
