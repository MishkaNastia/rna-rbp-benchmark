"""Train/val curves of the MuSIC joint model (joint63 -> joint63_finetune) from history.json."""

import json
import os
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(
    os.environ.get(
        "MUSIC_RESULTS",
        "/storage/research/dbmr_luisierlab/temp/vhohenesche/results/music_joint",
    )
)
OUT = ROOT / "plots"
TRAIN_C, VAL_C = "#2a6fdb", "#e0672b"


def load(run: str) -> tuple[list[dict], dict]:
    """Read one run's per-epoch history and its run metadata.

    Parameters
    ----------
    run
        Directory name of the run under :data:`ROOT`.

    Returns
    -------
    tuple
        ``(history, run_metadata)`` as parsed from the run's two JSON files.
    """
    h = json.loads((ROOT / run / "history.json").read_text())
    r = json.loads((ROOT / run / "run.json").read_text())
    return h, r


pre, pre_run = load("joint63")
ft, ft_run = load("joint63_finetune")
off = pre_run["best_epoch"]  # finetune starts from joint63 best checkpoint

fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
for ax, key, label in [(axes[0], "auc", "AUROC"), (axes[1], "loss", "BCE loss")]:
    for hist, shift, ls, stage in [(pre, 0, "-", "joint63"), (ft, off, "--", "fine-tune")]:
        ep = [h["epoch"] + shift for h in hist]
        ax.plot(
            ep,
            [h[f"train_{key}"] for h in hist],
            ls,
            color=TRAIN_C,
            lw=1.8,
            label=f"train ({stage})",
        )
        ax.plot(
            ep, [h[f"val_{key}"] for h in hist], ls, color=VAL_C, lw=1.8, label=f"val ({stage})"
        )
    ax.axvline(off, color="grey", lw=0.8, ls=":")
    ax.set_xlabel("epoch")
    ax.set_ylabel(label)
    ax.grid(alpha=0.25)
    ax.spines[["top", "right"]].set_visible(False)

for run, shift, mk in [(pre_run, 0, "o"), (ft_run, off, "*")]:
    axes[0].plot(run["best_epoch"] + shift, run["best_val_auc"], mk, color=VAL_C, ms=10, mec="k")
    axes[0].annotate(
        f"{run['best_val_auc']:.3f}",
        (run["best_epoch"] + shift, run["best_val_auc"]),
        xytext=(6, 6),
        textcoords="offset points",
        fontsize=9,
    )
axes[0].axhline(0.5, color="k", lw=0.6, alpha=0.4)
axes[0].legend(fontsize=8, frameon=False, loc="lower left")
axes[1].set_yscale("log")
fig.suptitle(
    f"MuSIC joint model, {pre_run['n_rbps']} RBPs (RiNALMo + ProtT5): train vs val\n"
    f"fine-tune branches from joint63 best epoch {off} (dotted line)",
    fontsize=11,
)
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(OUT / f"music_joint63_train_val.{ext}", dpi=150)
print(OUT / "music_joint63_train_val.png")
