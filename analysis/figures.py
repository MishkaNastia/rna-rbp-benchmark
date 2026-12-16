"""Draw the four figures using only the archived tables."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FormatStrFormatter

from tables import LENGTHS, MODELS, OUT, context, probing, transfer, validation

INK = "#1C3148"
TEAL = "#007F79"
ORANGE = "#C15B2A"
BLUE = "#4265A4"
GOLD = "#B88020"
PALETTE = [BLUE, TEAL, ORANGE, GOLD]
plt.rcParams.update(
    {
        "font.size": 7.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.edgecolor": "#A2AFBA",
        "axes.labelcolor": INK,
        "text.color": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
        "pdf.fonttype": 42,
        "axes.titleweight": "bold",
        "axes.titlesize": 8.5,
        "axes.axisbelow": True,
    }
)


def finish(fig, name):
    directory = OUT / "figures"
    directory.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(directory / f"{name}.{ext}", dpi=400, bbox_inches="tight", pad_inches=0.045)
    plt.close(fig)


def panel(ax, title):
    ax.set_title(title, loc="left", pad=7)
    ax.grid(axis="y", color="#DEE5EB", lw=0.5)


def fig1():
    scores = validation()
    fig, axes = plt.subplots(
        1, 2, figsize=(7, 2.1), width_ratios=(3.3, 1.5), sharey=True, layout="constrained"
    )
    for ax, part, title in zip(
        axes,
        [scores.iloc[:4], scores.iloc[4:]],
        ["A   Frozen encoders  ·  fold 256", "B   Released  ·  fold 2161"],
    ):
        panel(ax, title)
        x = np.arange(len(part))
        for i, (metric, color) in enumerate(zip(["accuracy", "f1", "mcc"], [INK, TEAL, ORANGE])):
            ax.bar(
                x + (i - 1) * 0.23,
                part[metric],
                width=0.215,
                color=color,
                label=metric.capitalize() if not i else metric.upper(),
            )
        ax.set_xticks(x, part.model if len(part) > 1 else ["CORAL"])
        ax.set_ylim(0, 1.17)
        ax.set_yticks(np.arange(0, 1.01, 0.25))
    axes[0].set_ylabel("Validation score")
    axes[0].legend(ncol=3, loc="upper center", frameon=False, handlelength=1)
    axes[1].text(
        0.5,
        0.96,
        "82.3% positive-pair overlap",
        ha="center",
        va="top",
        transform=axes[1].transAxes,
        fontsize=7,
        color=ORANGE,
    )
    finish(fig, "01_validation")


def fig2():
    wide = probing()
    keys = ["onehot"] + [k + "_target" for k in MODELS]
    fig, ax = plt.subplots(figsize=(3.45, 2.2), layout="constrained")
    parts = ax.violinplot(wide[keys].to_numpy(), widths=0.88, showextrema=False)
    for body, col in zip(parts["bodies"], ["#758391", *PALETTE]):
        body.set_facecolor(col)
        body.set_edgecolor(col)
        body.set_alpha(0.86)
    ax.set_xticks(
        range(1, 6), ["One-hot", "DNABERT-2", "RNA-FM", "RiNALMo\nmega", "HydraRNA"], fontsize=6.6
    )
    ax.set_ylabel("Test AUROC")
    panel(ax, "HepG2   /   63 RNA-binding proteins")
    finish(fig, "02_probing")


def fig3():
    scores = transfer()
    fig, axes = plt.subplots(
        1, 3, figsize=(7, 2.05), layout="constrained", width_ratios=[1, 1, 1.3]
    )
    for ax, metric, title in zip(
        axes, ["auroc", "auprc"], ["A   Released AUROC", "B   Released AUPRC"]
    ):
        panel(ax, title)
        y = scores.loc[[f"pretrained_dnabert2_l{n}" for n in LENGTHS], metric]
        ax.plot(LENGTHS, y, "o-", ms=3.8, lw=1.3, color=INK)
        ax.set_xticks(LENGTHS, ["101", "201", "401", "801", "1,001"], rotation=45, fontsize=6.5)
        ax.set_xlabel("Window length (nt)")
        ax.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
        ax.set_ylim((0.465, 0.505) if metric == "auroc" else (0.465, 0.525))
    axes[0].axhline(0.5, ls="--", lw=0.8, color="#84929F")
    ax = axes[2]
    panel(ax, "C   AUROC at 1,001 nt")
    ids = ["pretrained_dnabert2", "frozen_dnabert2", "frozen_rna_fm", "frozen_rinalmo"]
    ax.axvline(0.5, color="#84929F", lw=0.8, ls="--")
    ax.scatter(
        scores.loc[[k + "_l1001" for k in ids], "auroc"],
        range(4),
        c=[INK, *PALETTE[:3]],
        s=24,
        zorder=3,
    )
    ax.set_yticks(range(4), ["Released", "DNABERT-2", "RNA-FM", "RiNALMo-mega"], fontsize=6.8)
    ax.set_ylim(3.5, -0.5)
    ax.set_xlim(0.465, 0.505)
    ax.set_xlabel("Test AUROC")
    finish(fig, "03_transfer")


def fig4():
    d = context().set_index(["experiment", "name"])
    fig, ax = plt.subplots(figsize=(3.5, 2.45), layout="constrained")
    rows = [
        ("RNA-FM", "context", "window", "RNA-FM    1,001"),
        ("HydraRNA (to 10 kb)", "context_1001", "window_201", "HydraRNA long   1,001"),
        ("HydraRNA (to 10 kb)", "context_4095", "window_201", "4,095"),
        ("HydraRNA (to 10 kb)", "context_10239", "window_201", "10,239"),
        ("HydraRNA (full gene)", "context_1001", "window_201", "HydraRNA short   1,001"),
        ("HydraRNA (full gene)", "full_context", "window_201", "Full pre-mRNA"),
    ]
    ax.axvline(0, lw=0.8, color=INK, ls="--")
    for pos, (exp, a, b, _) in enumerate(rows):
        row = d.loc[(exp, f"{a} - {b}")]
        x = row["mean"]
        ax.errorbar(
            x,
            pos,
            xerr=[[x - row.ci_low], [row.ci_high - x]],
            fmt="o",
            color=TEAL if pos == 0 else GOLD,
            capsize=2,
            lw=1.15,
            ms=4,
        )
    for y in (0.5, 3.5):
        ax.axhline(y, color="#DEE5EB", lw=0.7)
    ax.set_yticks(range(len(rows)), [r[-1] for r in rows])
    ax.set_ylim(5.5, -0.5)
    ax.set_xlim(-0.014, 0.042)
    ax.set_title("Encoded context (nt)   /   201-nt readout", loc="left")
    ax.set_xlabel("ΔAUROC vs direct encoding (95% CI)")
    finish(fig, "04_context")


if __name__ == "__main__":
    for plot in (fig1, fig2, fig3, fig4):
        plot()
