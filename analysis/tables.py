"""Prepare the summary tables of all five experiments from the tracked scores, without model runs."""

from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, t, wilcoxon

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "figures"
OUT = INPUT
MODELS = {
    "dnabert2": "DNABERT-2",
    "rna_fm": "RNA-FM",
    "rinalmo_mega": "RiNALMo-mega",
    "hydra_rna": "HydraRNA",
}
LENGTHS = (101, 201, 401, 801, 1001)
# Run keys and display order shared by tables.py and figures.py (and the private report scripts).
FROZEN = {
    "frozen_dnabert2_l1001": "DNABERT-2",
    "frozen_rna_fm_l1001": "RNA-FM",
    "frozen_rinalmo_l1001": "RiNALMo-mega",
}
PROBES = {
    "rna_fm_target": "RNA-FM",
    "rinalmo_mega_target": "RiNALMo-mega",
    "hydra_rna_target": "HydraRNA",
    "onehot": "One-hot",
    "dnabert2_target": "DNABERT-2",
}
MUSIC = ("gpool 5k", "centre 5k", "centre 20k")
MUSIC_VARIANTS = ("real", "permuted")
# The MuSIC metric panel, in reporting order, and the fixed threshold it is computed at.
MUSIC_PANEL = ("auroc", "auprc", "accuracy", "macro_f1", "mcc")
MUSIC_THRESHOLD = 0.5


def save(table, folder, name):
    OUT.mkdir(parents=True, exist_ok=True)
    table.to_csv(OUT / f"{folder}_{name}.csv", index=False)


def holm(p):
    """Step-down adjustment in input order."""
    idx = np.argsort(np.asarray(p))
    result = np.empty(len(p))
    result[idx] = np.minimum(
        1, np.maximum.accumulate(np.asarray(p)[idx] * np.arange(len(p), 0, -1))
    )
    return result


def validation():
    records = pd.read_csv(INPUT / "01_validation_history.csv")
    epochs = []
    for key, name in MODELS.items():
        run = records.loc[records.encoder == key].drop(columns="encoder")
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
        pd.read_csv(INPUT / "01_validation_released.csv")
        .pivot(index="model", columns="metric", values="value")
        .reset_index()
    )
    scores = pd.concat([chosen, original.assign(phase="validation", fold=2161)], ignore_index=True)
    save(scores, "01_validation", "selected")
    return scores


def probing():
    frame = pd.read_csv(INPUT / "02_probing_per_rbp.csv")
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
    save(summary.reset_index(), "02_probing", "summary")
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
    folder = INPUT
    frame = pd.read_csv(folder / "03_transfer_units.csv")
    per, scores = matched(frame)
    save(per, "03_transfer", "matched_per_rbp")
    paired_auroc(per)
    # Matched transfer has no site identifiers in the public summaries.
    # analysis/rescore.py independently checks the size of the intersection.
    half = per.groupby("run").auroc.sem().reindex(scores.run).to_numpy() * t.ppf(0.975, 97)
    save(
        scores.assign(
            n_sites=1170006,
            n_rbps=98,
            auroc_ci_low=scores.auroc - half,
            auroc_ci_high=scores.auroc + half,
        ),
        "03_transfer",
        "matched",
    )
    full = pd.read_csv(INPUT / "03_transfer_supplement.csv")
    macro = full[full.scope == "macro_rbp"]
    if (
        len(macro) != 8
        or not full[full.scope == "per_rbp"].groupby("run").rbp.nunique().eq(98).all()
    ):
        raise ValueError("Missing supplementary scores")
    save(macro.dropna(axis=1, how="all"), "03_transfer", "full_population")
    return scores.set_index("run")


def mean_ci(values):
    """Mean and half-width of the 95% t interval across RBPs (missing values dropped)."""
    values = np.asarray(values, dtype=float)
    values = values[~np.isnan(values)]
    return values.mean(), t.ppf(0.975, len(values) - 1) * values.std(ddof=1) / np.sqrt(len(values))


def paired(delta):
    """Mean, 95% t interval across RBPs and two-sided Wilcoxon p of per-RBP differences."""
    delta = np.asarray(delta, dtype=float)
    mean, half = mean_ci(delta)
    return {
        "n_rbps": len(delta),
        "mean": mean,
        "ci_low": mean - half,
        "ci_high": mean + half,
        "wilcoxon_p": wilcoxon(delta).pvalue,
    }


def paired_auroc(per):
    """Paired AUROC differences between the three frozen encoders at 1,001 nt (98 RBPs)."""
    per = per.pivot(index="rbp", columns="run", values="auroc")
    pairs = list(combinations(FROZEN, 2))
    table = pd.DataFrame([{"a": a, "b": b} | paired(per[a] - per[b]) for a, b in pairs])
    table["holm_p"] = holm(table.wilcoxon_p)
    save(table, "03_transfer", "paired")
    return table


def context():
    absolute = pd.read_csv(INPUT / "04_context_absolute.csv")
    contrasts = pd.read_csv(INPUT / "04_context_contrasts.csv")
    # Check each published difference against both archived arms of its own cohort.
    means = absolute.set_index(["experiment", "metric", "name"])["mean"]
    for row in contrasts.itertuples():
        a, b = row.name.split(" - ")
        key = (row.experiment, row.metric)
        np.testing.assert_allclose(row.mean, means[key + (a,)] - means[key + (b,)], atol=1e-10)
    contrasts["holm_p"] = contrasts.groupby(["experiment", "metric"]).wilcoxon_p.transform(holm)
    save(contrasts, "04_context", "paired")
    return contrasts[contrasts.metric.eq("auroc")]


def music():
    """Joint MuSIC: protein-permutation contrasts and the correlation with the RNA-FM probe."""
    per = pd.read_csv(INPUT / "05_music_per_rbp.csv")
    head = pd.read_csv(INPUT / "05_music_headline.csv").set_index(["model", "variant"])
    if set(per.model) != set(MUSIC) or not per.groupby(["model", "variant"]).size().eq(63).all():
        raise ValueError("Expected 63 RBPs per MuSIC model and variant")
    means = per.groupby(["model", "variant"])[["auroc", "auprc", "balanced_accuracy", "f1_macro"]]
    np.testing.assert_allclose(means.mean().loc[head.index], head[means.mean().columns], atol=1e-6)
    probe = pd.read_csv(INPUT / "02_probing_per_rbp.csv").query("feature_set == 'rna_fm_target'")
    probe = probe.set_index("rbp").auroc
    rows = []
    for model in MUSIC:
        wide = per[per.model == model].pivot(index="rbp", columns="variant", values="auroc")
        rows.append(
            {"model": model}
            | {f"{v}_auroc": wide[v].mean() for v in ("real", "permuted")}
            | {f"{v}_min_auroc": wide[v].min() for v in ("real", "permuted")}
            | {"real_max_auroc": wide.real.max()}
            | paired(wide.real - wide.permuted)
            | {
                f"spearman_rna_fm_probe_{v}": spearmanr(wide[v], probe[wide.index]).statistic
                for v in ("real", "permuted")
            }
        )
    table = pd.DataFrame(rows)
    save(table, "05_music", "permutation")
    return table


#: Transcript regions in display order, and the fewest positives (negatives are region-matched,
#: so as many negatives) an RBP needs in a region for its AUROC there to be counted.
REGIONS = {"five_prime_UTR": "5′UTR", "CDS": "CDS", "three_prime_UTR": "3′UTR", "intron": "Intron"}
MIN_PER_CLASS = 20


def music_regions():
    """Joint MuSIC by transcript region: per-RBP AUROC within each region, and region − intron.

    Each RBP enters a region only with at least :data:`MIN_PER_CLASS` positives there. Contrasts
    pair a region with intron on the same RBPs; Holm runs over the three contrasts of a model.
    """
    per = pd.read_csv(INPUT / "05_music_regions.csv")
    if set(per.model) != set(MUSIC) or not per.groupby(["model", "region"]).size().eq(63).all():
        raise ValueError("Expected 63 RBPs per MuSIC model and region")
    if not (per.n_windows == 2 * per.n_positives).all():
        raise ValueError("Negatives are no longer region-matched to positives")
    per = per[per.n_positives >= MIN_PER_CLASS]
    rows = []
    for model in MUSIC:
        wide = per[per.model == model].pivot(index="rbp", columns="region", values="auroc")
        block = []
        for region in REGIONS:
            mean, half = mean_ci(wide[region])
            contrast = {}
            if region != "intron":
                both = wide[[region, "intron"]].dropna()
                contrast = {
                    f"vs_intron_{k}": v for k, v in paired(both[region] - both.intron).items()
                }
            block.append(
                {
                    "model": model,
                    "region": region,
                    "n_rbps": int(wide[region].notna().sum()),
                    "auroc": mean,
                    "ci_low": mean - half,
                    "ci_high": mean + half,
                    "median_auroc": wide[region].median(),
                }
                | contrast
            )
        table = pd.DataFrame(block)
        tested = table.vs_intron_wilcoxon_p.notna()
        table.loc[tested, "vs_intron_holm_p"] = holm(table.loc[tested, "vs_intron_wilcoxon_p"])
        rows.append(table)
    table = pd.concat(rows, ignore_index=True)
    save(table, "05_music", "regions_summary")
    return table


def music_panel():
    """Joint MuSIC metric panel at the fixed threshold: mean, SD and RBP count per model and variant.

    Reads ``05_music_metrics_per_rbp.csv`` (written by ``music_metrics.py`` from the saved scores)
    and checks it against the headline AUROC before summarising.
    """
    per = pd.read_csv(INPUT / "05_music_metrics_per_rbp.csv")
    sizes = per.groupby(["model", "variant"]).size()
    if (
        set(sizes.index) != {(m, v) for m in MUSIC for v in MUSIC_VARIANTS}
        or not sizes.eq(63).all()
    ):
        raise ValueError("Expected 63 RBPs per MuSIC model and variant")
    if not (per.n_windows == 2 * per.n_positives).all():
        raise ValueError("Expected a 1:1 held-out panel for every RBP")
    if not (per.threshold == MUSIC_THRESHOLD).all():
        raise ValueError(f"Expected every MuSIC metric at threshold {MUSIC_THRESHOLD}")
    headline = pd.read_csv(INPUT / "05_music_headline.csv").set_index(["model", "variant"])
    mean_auroc = per.groupby(["model", "variant"]).auroc.mean()
    np.testing.assert_allclose(mean_auroc, headline.auroc[mean_auroc.index], atol=1e-6)
    grouped = per.groupby(["model", "variant"], sort=False)[list(MUSIC_PANEL)]
    table = grouped.mean().add_suffix("_mean").join(grouped.std(ddof=1).add_suffix("_sd"))
    table["n_rbps"] = grouped.size()
    table["threshold"] = MUSIC_THRESHOLD
    table = table.loc[[(m, v) for m in MUSIC for v in MUSIC_VARIANTS]].reset_index()
    save(table, "05_music", "metrics_summary")
    return table


if __name__ == "__main__":
    for build in (validation, probing, transfer, context, music, music_regions, music_panel):
        build()
        print(f"Verified {build.__name__}")
