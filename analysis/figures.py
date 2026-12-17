"""Draw the preprint panels from the numerical tables and the probe input schematic."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from tables import INPUT, MIN_PER_CLASS, MODELS, MUSIC, PROBES, REGIONS, mean_ci

OUT = INPUT  # figures are written next to the tables they are drawn from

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
    fig.savefig(OUT / f"{name}.png", dpi=300, bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)


def chance(ax, y=0.5):
    ax.axhline(y, color="#9A9A9A", lw=0.7, ls=(0, (3, 3)), zorder=1)


def violins(ax, groups, colors, ylabel, ref=None, positions=None, points=False):
    """One violin per group over RBPs, with the mean and its 95% t interval across RBPs.

    ``positions`` places the violins for a grouped layout; the caller then labels the axis.
    """
    data = [np.asarray(v, dtype=float) for v in groups.values()]
    data = [v[~np.isnan(v)] for v in data]
    grouped = positions is not None
    positions = list(positions) if grouped else list(range(len(data)))
    parts = ax.violinplot(
        data, positions=positions, widths=0.75 if not grouped else 0.28, showextrema=False
    )
    for body, label in zip(parts["bodies"], groups, strict=True):
        body.set_facecolor(colors[label])
        body.set_edgecolor(colors[label])
        body.set_alpha(0.55)
        body.set_linewidth(0.6)
    for i, values in zip(positions, data, strict=True):
        if points:
            offsets = np.random.default_rng(i).uniform(-0.13, 0.13, len(values))
            ax.scatter(i + offsets, values, s=3, color=INK, alpha=0.35, linewidths=0, zorder=2)
        m, h = mean_ci(values)
        ax.vlines(i, m - h, m + h, color=INK, lw=1.2, zorder=3)
        ax.scatter(i, m, s=14, color="white", edgecolor=INK, lw=0.8, zorder=4)
    if not grouped:
        ax.set_xticks(
            range(len(groups)), list(groups), rotation=30, ha="right", rotation_mode="anchor"
        )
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
        ax.scatter(
            best.epoch,
            best[metric],
            s=36,
            facecolor="white",
            edgecolor=COLORS[model],
            lw=1.2,
            zorder=4,
        )
    ax.set_xticks(range(1, 11))
    ax.set_xlabel("Epoch")
    ax.set_ylabel(LABELS[metric])
    if legend:
        ax.legend(
            ncol=4,
            loc="lower center",
            bbox_to_anchor=(0.5, 1.0),
            handlelength=1.2,
            columnspacing=0.8,
        )


def validation_figures():
    fig, ax = plt.subplots(figsize=(WIDTH, 2.1))
    validation_ax(ax, "mcc")
    save(fig, "01_validation_mcc")


def stars(p):
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "n.s."


def adjusted():
    return pd.read_csv(INPUT / "06_statistics_paired.csv").set_index("comparison").holm_wilcoxon_p


def probing_figures():
    wide = pd.read_csv(INPUT / "02_probing_per_rbp.csv").pivot(
        index="rbp", columns="feature_set", values="auroc"
    )
    order = [
        "onehot",
        "dnabert2_target",
        "rna_fm_target",
        "rinalmo_mega_target",
        "hydra_rna_target",
    ]
    fig, ax = plt.subplots(figsize=(WIDTH, 1.65))
    violins(ax, {PROBES[k]: wide[k] for k in order}, COLORS, "Held-out AUROC", ref=0.5, points=True)
    save(fig, "02_probing_auroc")
    fig, ax = plt.subplots(figsize=(WIDTH, 1.35))
    ax.axvline(0, color=INK, lw=0.7)
    ax.grid(axis="y", visible=False)
    ax.grid(axis="x", visible=True)
    p = adjusted()
    for i, key in enumerate(order[1:]):
        name = PROBES[key]
        avg, half = mean_ci(wide[key] - wide.onehot)
        ax.errorbar(avg, i, xerr=half, color=COLORS[name], fmt="o", ms=4, capsize=2)
        ax.text(
            1.02, i, stars(p[name + " - one-hot"]), transform=ax.get_yaxis_transform(), va="center"
        )
    ax.set_yticks(range(4), [PROBES[k] for k in order[1:]])
    ax.set_ylim(3.5, -0.5)
    ax.set_xlabel("ΔAUROC vs. one-hot")
    save(fig, "02_probing_delta_auroc")


CONTEXT_ROWS = [
    ("RNA-FM", "context - window", "RNA-FM", "RNA-FM, 1,001 nt"),
    (
        "HydraRNA (full gene)",
        "context_1001 - window_201",
        "HydraRNA",
        "HydraRNA short genes, 1,001 nt",
    ),
    (
        "HydraRNA (full gene)",
        "full_context - window_201",
        "HydraRNA",
        "HydraRNA short genes, full gene",
    ),
    (
        "HydraRNA (to 10 kb)",
        "context_1001 - window_201",
        "HydraRNA",
        "HydraRNA long genes, 1,001 nt",
    ),
    (
        "HydraRNA (to 10 kb)",
        "context_4095 - window_201",
        "HydraRNA",
        "HydraRNA long genes, 4,095 nt",
    ),
    (
        "HydraRNA (to 10 kb)",
        "context_10239 - window_201",
        "HydraRNA",
        "HydraRNA long genes, 10,239 nt",
    ),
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
        ax.errorbar(
            r["mean"],
            y,
            xerr=[[r["mean"] - r.ci_low], [r.ci_high - r["mean"]]],
            fmt="o",
            ms=4,
            capsize=2,
            elinewidth=1,
            color=COLORS[enc],
        )
    ax.set_yticks(range(len(CONTEXT_ROWS)), labels or [r[-1] for r in CONTEXT_ROWS])
    ax.set_ylim(len(CONTEXT_ROWS) - 0.5, -0.5)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel(f"Δ{LABELS[metric]} vs. direct 201-nt encoding")


def context_figures():
    fig, ax = plt.subplots(figsize=(WIDTH, 2.2))
    context_ax(
        ax,
        "auroc",
        [
            "RNA-FM, 1,001 nt\n(all genes)",
            "HydraRNA, 1,001 nt\n(short genes)",
            "HydraRNA, full gene\n(short genes)",
            "HydraRNA, 1,001 nt\n(long genes)",
            "HydraRNA, 4,095 nt\n(long genes)",
            "HydraRNA, 10,239 nt\n(long genes)",
        ],
    )
    save(fig, "04_context_auroc")


def music_figures():
    per = pd.read_csv(INPUT / "05_music_per_rbp.csv")
    real = per[per.variant == "real"].pivot(index="rbp", columns="model", values="auroc")
    probes = pd.read_csv(INPUT / "02_probing_per_rbp.csv").pivot(
        index="rbp", columns="feature_set", values="auroc"
    )
    if not probes.index.equals(real.index):
        raise ValueError("MuSIC and probe proteins differ")
    groups = {m: real[m] for m in MUSIC}
    fig, ax = plt.subplots(figsize=(WIDTH, 2.3))
    violins(ax, groups, MUSIC_COLORS, "AUROC", ref=0.5)
    save(fig, "05_music_auroc")
    p = adjusted()
    fig, ax = plt.subplots(figsize=(WIDTH, 2.1))
    combined = {"One-hot": probes.onehot, "RNA-FM": probes.rna_fm_target, **groups}
    violins(ax, combined, COLORS | MUSIC_COLORS, "Held-out AUROC", ref=0.5, points=True)
    for i, (start, label) in enumerate(
        [(3, "centre 5k"), (1, "RNA-FM probe"), (0, "one-hot probe")]
    ):
        y = 0.91 + 0.045 * i
        ax.plot([start, start, 4, 4], [y - 0.01, y, y, y - 0.01], lw=0.6, color=INK)
        ax.text(
            (start + 4) / 2, y, stars(p["MuSIC centre 20k - " + label]), ha="center", va="bottom"
        )
    ax.set_ylim(0.47, 1.055)
    save(fig, "05_music_with_probes")
    wide = per.pivot_table(index=["model", "rbp"], columns="variant", values="auroc")
    deltas = {m: wide.loc[m].real - wide.loc[m].permuted for m in MUSIC}
    for annotate, name in [
        (False, "05_music_permutation_auroc"),
        (True, "05_music_permutation_test"),
    ]:
        fig, ax = plt.subplots(figsize=(WIDTH, 1.4 if annotate else 2.3))
        violins(ax, deltas, MUSIC_COLORS, "ΔAUROC", ref=0)
        if annotate:
            for i, m in enumerate(MUSIC):
                ax.text(i, 0.59, stars(p[f"MuSIC {m}: correct - permuted protein"]), ha="center")
            ax.set_ylim(-0.1, 0.69)
        save(fig, name)


def music_regions_figure():
    """Per-RBP AUROC within each transcript region, the three MuSIC models side by side."""
    per = pd.read_csv(INPUT / "05_music_regions.csv").query(f"n_positives >= {MIN_PER_CLASS}")
    fig, ax = plt.subplots(figsize=(WIDTH, 2.3))
    offsets = dict(zip(MUSIC, (-0.3, 0, 0.3), strict=True))
    groups, colors, positions = {}, {}, []
    for r, region in enumerate(REGIONS):
        for model in MUSIC:
            groups[(region, model)] = per.query("model == @model and region == @region").auroc
            colors[(region, model)] = MUSIC_COLORS[model]
            positions.append(r + offsets[model])
    violins(ax, groups, colors, LABELS["auroc"], ref=0.5, positions=positions)
    n = per[per.model == MUSIC[0]].groupby("region").size()
    ax.set_xticks(range(len(REGIONS)), [f"{REGIONS[r]}\n(n = {n[r]})" for r in REGIONS])
    ax.set_xlim(-0.6, len(REGIONS) - 0.4)
    handles = [
        plt.Rectangle((0, 0), 1, 1, fc=MUSIC_COLORS[m], alpha=0.55, ec="none") for m in MUSIC
    ]
    ax.legend(
        handles,
        MUSIC,
        ncol=3,
        loc="lower center",
        bbox_to_anchor=(0.5, 1.0),
        handlelength=1,
        columnspacing=1,
    )
    save(fig, "05_music_regions_auroc")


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
    wide = pd.read_csv(INPUT / "02_probing_per_rbp.csv").pivot(
        index="rbp", columns="feature_set", values="auroc"
    )
    stats = pd.read_csv(INPUT / "06_statistics_paired.csv").set_index("comparison")
    lim = (0.62, 0.92)
    if wide.min().min() < lim[0] or wide.max().max() > lim[1]:
        raise ValueError("Probe AUROCs fall outside the shared axis range")
    for key in ("rna_fm", "rinalmo_mega", "hydra_rna", "dnabert2"):
        label = PROBES[f"{key}_target"]
        r = stats.loc[f"{label} - one-hot"]
        fig, ax = plt.subplots(figsize=(1.62, 1.62))
        paired_scatter(ax, wide.onehot, wide[f"{key}_target"], COLORS[label], lim)

        def num(v):
            return f"{v:+.3f}".replace("-", "\u2212")

        ax.text(
            0.04,
            0.97,
            label,
            transform=ax.transAxes,
            va="top",
            ha="left",
            fontsize=7,
            fontweight="bold",
            color=COLORS[label],
        )
        ax.text(
            0.97,
            0.03,
            f"{int(r.n_positive)}/{int(r.n)} RBPs above\nmean Δ {num(r['mean'])}\n"
            f"95% CI [{num(r.ci_low)}, {num(r.ci_high)}]",
            transform=ax.transAxes,
            va="bottom",
            ha="right",
            fontsize=6,
            linespacing=1.2,
            zorder=5,
            bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.85, "pad": 1.0},
        )
        ax.set_xlabel("AUROC, one-hot")
        ax.set_ylabel("AUROC, embedding")
        save(fig, f"02_probing_scatter_{key}")


def music_vs_probe():
    """Per-RBP held-out AUROC of joint MuSIC (centre-20k) against the RNA-FM linear probe."""
    probe = pd.read_csv(INPUT / "02_probing_per_rbp.csv").query("feature_set == 'rna_fm_target'")
    music = pd.read_csv(INPUT / "05_music_per_rbp.csv").query(
        "variant == 'real' and model == 'centre 20k'"
    )
    both = probe.set_index("rbp").auroc.to_frame("probe").join(music.set_index("rbp").auroc)
    fig, ax = plt.subplots(figsize=(2.2, 2.2))
    paired_scatter(ax, both.probe, both.auroc, MUSIC_COLORS["centre 20k"], (0.62, 0.92))
    for rbp in [*both.eval("probe-auroc", engine="python").nlargest(3).index, both.auroc.idxmax()]:
        x, y = both.loc[rbp, ["probe", "auroc"]]
        right = x < 0.865
        ax.annotate(
            rbp,
            (x, y),
            xytext=(3 if right else -3, 4),
            textcoords="offset points",
            ha="left" if right else "right",
            fontsize=6,
        )
    ax.set_xlabel("AUROC, RNA-FM linear probe")
    ax.set_ylabel("AUROC, MuSIC centre-20k")
    save(fig, "05_music_vs_probe")


def schematic():
    """S1 is an illustration of the encoding rule, using a short example."""
    fig, axes = plt.subplots(1, 2, figsize=(6.8, 2.05), layout="constrained")
    seq = "GUACCGAUGCA"
    for ax, title in zip(
        axes, ["A    Target-nucleotide embedding", "B    Positional one-hot"], strict=True
    ):
        ax.set(xlim=(-2, 11), ylim=(-0.5, 7.5))
        ax.axis("off")
        ax.set_title(title, weight="bold")
        for i, base in enumerate(seq):
            ax.add_patch(
                plt.Rectangle(
                    (i, 5.8), 1, 0.95, fc="#90C6C5" if i == 5 else "#F5F5F5", ec="#999", lw=0.5
                )
            )
            ax.text(i + 0.5, 6.27, base, ha="center", va="center")
        ax.text(-0.25, 6.27, "201 nt", ha="right", va="center")
    ax = axes[0]
    ax.add_patch(plt.Rectangle((0, 3), 11, 1.25, fc="white", ec=INK, lw=0.7))
    ax.text(5.5, 3.62, "Frozen encoder", ha="center", va="center")
    for y in [5.8, 3]:
        ax.annotate(
            "", (5.5, y - 1.5), (5.5, y), arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.7)
        )
    ax.text(5.5, 0.72, "Target token  ·  d features", ha="center")
    ax = axes[1]
    for j, base in enumerate("ACGU"):
        ax.text(-0.3, 4.8 - j, base, ha="right", va="center")
        for i, letter in enumerate(seq):
            ax.add_patch(
                plt.Rectangle(
                    (i, 4.35 - j), 1, 0.9, fc=INK if base == letter else "white", ec="#999", lw=0.5
                )
            )
    ax.text(5.5, 0.5, "201 × 4  →  804 features", ha="center")
    save(fig, "02_probing_schematic")


ALL = (
    validation_figures,
    probing_figures,
    probing_scatter,
    schematic,
    context_figures,
    music_figures,
    music_regions_figure,
    music_vs_probe,
)

if __name__ == "__main__":
    for plot in ALL:
        plot()
