"""Figure 1 of report_draft2.tex: (a) validation MCC per epoch, (b) per-RBP eCLIP AUROC ECDFs.

Run:  python analysis/make_figures.py   (from final_report/, needs numpy + matplotlib)
Colours: first three slots of the validated categorical palette (checked with
validate_palette.js --pairs all); every series also has its own marker shape.
"""
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
DATA, FIGS = ROOT / "data", ROOT / "figs"
FIGS.mkdir(exist_ok=True)

STYLE = {  # key: (label, colour, marker)
    "dnabert2": ("DNABERT-2", "#257de0", "o"),
    "rnafm": ("RNA-FM", "#f47230", "s"),
    "rinalmo": ("RiNALMo Mega", "#00b894", "^"),
}
INK, MUTED, GRID = "#191919", "#666666", "#e6e6e6"

plt.rcParams.update({
    "font.size": 7.5, "axes.labelsize": 7.5, "axes.titlesize": 8, "legend.fontsize": 7,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "text.color": INK, "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "axes.edgecolor": MUTED, "font.family": "sans-serif",
})


def read(path):
    with open(path) as handle:
        return list(csv.DictReader(handle))


def style_axes(ax):
    ax.grid(True, color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(6.5, 2.45), gridspec_kw={"wspace": 0.32})

# (a) validation MCC per epoch, training MCC dashed
for key, (label, colour, marker) in STYLE.items():
    rows = read(DATA / f"train_{key}.csv")
    val = np.array([float(r["mcc"]) for r in rows if r["phase"] == "validation"])
    trn = np.array([float(r["mcc"]) for r in rows if r["phase"] == "train"])
    epochs = np.arange(1, len(val) + 1)
    ax_a.plot(epochs, trn, color=colour, lw=0.9, ls=(0, (3, 2)), alpha=0.55)
    ax_a.plot(epochs, val, color=colour, lw=1.4, marker=marker, ms=3.5, label=label)
    best = int(val.argmax())
    ax_a.plot(best + 1, val[best], marker="o", ms=9, mfc="none", mec=colour, mew=1.1)
style_axes(ax_a)
ax_a.set_xlabel("Epoch")
ax_a.set_ylabel("MCC")
ax_a.set_xticks(range(1, 11))
ax_a.set_ylim(0.3, 0.92)
ax_a.set_title("(a) Fold 256 MCC: validation (solid), train (dashed)", loc="left")
ax_a.legend(frameon=False, loc="upper left", handlelength=1.6)
ax_a.text(0.99, 0.03, "rings: epoch selected by max validation MCC", transform=ax_a.transAxes,
          ha="right", va="bottom", color=MUTED, fontsize=6.5)

# (b) ECDF of per-RBP eCLIP AUROC
for key, (label, colour, marker) in STYLE.items():
    rows = [r for r in read(DATA / f"eclip_{key}.csv") if r["scope"] == "per_rbp"]
    auroc = np.sort([float(r["auroc"]) for r in rows])
    y = np.arange(1, len(auroc) + 1) / len(auroc)
    ax_b.step(auroc, y, where="post", color=colour, lw=1.4, label=f"{label} (median {np.median(auroc):.3f})")
ax_b.axvline(0.5, color=MUTED, lw=0.9, ls=":")
style_axes(ax_b)
ax_b.set_xlabel("Per-RBP eCLIP AUROC (98 RBPs, 1,001-nt windows)")
ax_b.set_ylabel("Fraction of RBPs")
ax_b.set_xlim(0.28, 0.82)
ax_b.set_ylim(0, 1.0)
ax_b.set_title("(b) eCLIP transfer (dotted: chance)", loc="left")
ax_b.legend(frameon=False, loc="center right", bbox_to_anchor=(1.0, 0.42), handlelength=1.6)

fig.savefig(FIGS / "fig_main.pdf", bbox_inches="tight")
fig.savefig(FIGS / "fig_main.png", dpi=200, bbox_inches="tight")
print("wrote", FIGS / "fig_main.pdf")
