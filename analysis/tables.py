"""Prepare the four examiner tables from the published summaries, without model runs."""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT / "archive"
OUT = ROOT / "generated"
MODELS = {
    "dnabert2": "DNABERT-2",
    "rna_fm": "RNA-FM",
    "rinalmo_mega": "RiNALMo-mega",
    "hydra_rna": "HydraRNA",
}
LENGTHS = (101, 201, 401, 801, 1001)


def save(table, folder, name):
    directory = OUT / folder
    directory.mkdir(parents=True, exist_ok=True)
    table.to_csv(directory / f"{name}.csv", index=False)


def holm(p):
    """Step-down adjustment in input order."""
    idx = np.argsort(np.asarray(p))
    result = np.empty(len(p))
    result[idx] = np.minimum(
        1, np.maximum.accumulate(np.asarray(p)[idx] * np.arange(len(p), 0, -1))
    )
    return result


def validation():
    folder = ARCHIVE / "validation"
    epochs = []
    for key, name in MODELS.items():
        run = pd.read_csv(folder / f"metrics_{key}.csv")
        val = run[run.phase == "validation"]
        if len(run) != 20 or val.epoch.nunique() != 10 or run.duplicated(["phase", "epoch"]).any():
            raise ValueError(f"Incomplete history for {name}")
        best = val.loc[val.mcc.idxmax(), "epoch"]
        epochs.append(
            run.assign(model=name, fold=256, selected_epoch=best, selected=run.epoch.eq(best))
        )
    history = pd.concat(epochs, ignore_index=True)
    save(history, "01_validation", "epochs")
    chosen = history[history.selected & history.phase.eq("validation")]
    original = (
        pd.read_csv(folder / "released.csv")
        .pivot(index="model", columns="metric", values="value")
        .reset_index()
    )
    scores = pd.concat([chosen, original.assign(phase="validation", fold=2161)], ignore_index=True)
    save(scores, "01_validation", "validation")
    return scores


def probing():
    folder = ARCHIVE / "probing"
    frame = pd.read_csv(folder / "per_rbp.csv")
    wide = frame.pivot(index="rbp", columns="feature_set", values="auroc")
    if (
        wide.shape != (63, 5)
        or wide.isna().any().any()
        or not frame.groupby("rbp").test_windows.nunique().eq(1).all()
    ):
        raise ValueError("Expected all five probes on the same 63 RBPs")
    summary = wide.agg(["mean", "std", "median", "min", "max", "count"]).T
    half = t.ppf(0.975, 62) * summary["std"] / np.sqrt(63)
    summary["ci_low"] = summary["mean"] - half
    summary["ci_high"] = summary["mean"] + half
    paired = pd.read_csv(folder / "paired.csv")
    if (
        set(paired.a) != set(wide) - {"onehot"}
        or len(paired) != 4
        or not paired.b.eq("onehot").all()
    ):
        raise ValueError("Expected four contrasts against one-hot")
    delta = wide[paired.a].sub(wide.onehot, axis=0)
    np.testing.assert_allclose(paired["mean"], delta.mean(), atol=1e-12)
    np.testing.assert_allclose(paired.holm_wilcoxon_p, holm(paired.wilcoxon_p))
    save(frame, "02_probing", "per_rbp")
    save(summary.reset_index(), "02_probing", "summary")
    save(paired, "02_probing", "paired")
    return wide


def matched(frame):
    """Give each observed cell line equal weight within an RBP and each RBP equal weight."""
    keys = ["rbp", "cell_line"]
    cohort = frame[keys].drop_duplicates()
    if (
        len(cohort) != 140
        or cohort.rbp.nunique() != 98
        or frame.run.nunique() != 8
        or frame.duplicated(["run", *keys]).any()
        or not frame.groupby("run").size().eq(140).all()
        or frame[["auroc", "auprc"]].isna().any().any()
    ):
        raise ValueError("Incomplete matched panel")
    metrics = frame.columns[3 : frame.columns.get_loc("arm")].tolist()
    per = frame.groupby(["run", "rbp"])[metrics].mean()
    return per.reset_index(), per.groupby("run").mean().reset_index()


def transfer():
    folder = ARCHIVE / "transfer"
    frame = pd.read_csv(folder / "matched.csv")
    per, scores = matched(frame)
    save(per, "03_transfer", "matched_per_rbp")
    save(scores.assign(n_sites=1170006, n_rbps=98), "03_transfer", "matched")
    full = pd.concat(
        [pd.read_csv(p).assign(run=p.stem) for p in sorted(folder.glob("eclip_*.csv"))]
    )
    macro = full[full.scope == "macro_rbp"]
    if (
        len(macro) != 8
        or not full[full.scope == "per_rbp"].groupby("run").rbp.nunique().eq(98).all()
    ):
        raise ValueError("Missing supplementary scores")
    save(macro.dropna(axis=1, how="all"), "03_transfer", "full_population")
    attention = pd.read_csv(folder / "attention_201.csv")
    save(attention[attention.scope == "macro_rbp"], "03_transfer", "attention")
    return scores.set_index("run")


def context():
    folder = ARCHIVE / "context"
    absolute = pd.read_csv(folder / "absolute.csv")
    paired = pd.read_csv(folder / "paired.csv")
    # Check each published difference against both archived arms of its own cohort.
    means = absolute.set_index(["experiment", "metric", "name"])["mean"]
    for row in paired.itertuples():
        a, b = row.name.split(" - ")
        key = (row.experiment, row.metric)
        np.testing.assert_allclose(row.mean, means[key + (a,)] - means[key + (b,)], atol=1e-10)
    paired["holm_p"] = paired.groupby(["experiment", "metric"]).wilcoxon_p.transform(holm)
    save(absolute, "04_context", "absolute")
    save(paired, "04_context", "paired")
    return paired[paired.metric.eq("auroc")]


if __name__ == "__main__":
    for build in (validation, probing, transfer, context):
        build()
        print(f"Verified {build.__name__}")
