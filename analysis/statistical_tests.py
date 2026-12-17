"""Statistical evidence for every quantitative comparison, from the saved per-RBP CSVs.

    python analysis/statistical_tests.py        (also run by analysis/reproduce.py)

Design. The unit of every test is the RBP. Sites of one RBP share genes, crosslink clusters and
an experiment, so they are not independent and a site-level test would be anti-conservative by
orders of magnitude. Each experiment is therefore reduced to one value per RBP (cell lines
averaged within an RBP), and models evaluated on the same RBPs are compared
with paired tests on the per-RBP differences:

* mean, median and SD of the per-RBP differences, and the paired effect size d_z = mean / SD;
* a 95% t-interval and a 95% percentile bootstrap interval over RBPs (10,000 resamples, fixed
  seed), the latter because per-RBP differences are skewed for some contrasts;
* the two-sided Wilcoxon signed-rank test (primary) and the exact two-sided sign test on the
  number of RBPs that improve (robust to outlying RBPs, answers "is the improvement
  consistent");
* Holm's step-down correction within each pre-defined family of comparisons.

RBPs are not fully independent either (they share genes and some are paralogues), so p-values
are approximate and are reported with effect sizes and intervals, never alone.

Writes, next to the tables they are derived from:

* figures/06_statistics_paired.csv        one row per paired or one-sample comparison
* figures/06_statistics_associations.csv  Spearman associations across RBPs
* figures/06_statistics_heterogeneity.csv between-RBP spread versus within-RBP uncertainty
* figures/02_probing_delta_per_rbp.csv    per-RBP probe AUROC and gains over one-hot
"""

import itertools

import numpy as np
import pandas as pd
from scipy.stats import binomtest, spearmanr, t, wilcoxon
from tables import FROZEN, INPUT, LENGTHS, MUSIC, holm

OUT = INPUT  # written next to the tables they are derived from
SEED = 20261217
N_BOOT = 10_000
PROBE_LMS = {
    "rna_fm_target": "RNA-FM",
    "rinalmo_mega_target": "RiNALMo-mega",
    "hydra_rna_target": "HydraRNA",
    "dnabert2_target": "DNABERT-2",
}
RUN_LABELS = {f"pretrained_dnabert2_l{n}": f"Released CORAL, {n:,} nt" for n in LENGTHS} | {
    run: f"Frozen {label} head, 1,001 nt" for run, label in FROZEN.items()
}


def paired(delta, rng):
    """Summary, intervals and tests of per-RBP differences (or of values minus a reference)."""
    d = np.asarray(delta, dtype=float)
    n, mean, sd = len(d), d.mean(), d.std(ddof=1)
    half = t.ppf(0.975, n - 1) * sd / np.sqrt(n)
    boot = d[rng.integers(0, n, size=(N_BOOT, n))].mean(axis=1)
    wins, losses = int((d > 0).sum()), int((d < 0).sum())
    return {
        "n": n,
        "mean": mean,
        "median": float(np.median(d)),
        "sd": sd,
        "ci_low": mean - half,
        "ci_high": mean + half,
        "boot_low": float(np.percentile(boot, 2.5)),
        "boot_high": float(np.percentile(boot, 97.5)),
        "d_z": mean / sd if sd > 0 else np.nan,
        "n_positive": wins,
        "n_negative": losses,
        "share_positive": wins / n,
        "wilcoxon_p": wilcoxon(d).pvalue,
        "sign_p": binomtest(wins, wins + losses).pvalue if wins + losses else np.nan,
    }


def family(rows, name, finding):
    """Holm-adjust the Wilcoxon and sign-test p-values within one family of comparisons."""
    frame = pd.DataFrame(rows)
    frame.insert(0, "family", name)
    frame.insert(0, "finding", finding)
    frame["holm_wilcoxon_p"] = holm(frame.wilcoxon_p.to_numpy())
    frame["holm_sign_p"] = holm(frame.sign_p.to_numpy())
    return frame


def row(comparison, population, a, b, delta, rng, unit="RBP"):
    return {
        "comparison": comparison,
        "population": population,
        "unit": unit,
        "mean_a": np.mean(a),
        "mean_b": np.mean(b),
    } | paired(delta, rng)


def transfer_tests(rng):
    per = pd.read_csv(INPUT / "03_transfer_matched_per_rbp.csv").pivot(
        index="rbp", columns="run", values="auroc"
    )
    pop = "1,170,006 common test sites, 98 RBPs (HepG2 + K562)"
    out = []
    # 1. Is CORAL different from random discrimination? One-sample, AUROC - 0.5.
    out.append(
        family(
            [
                row(f"{RUN_LABELS[r]} vs. 0.5", pop, per[r], np.full(98, 0.5), per[r] - 0.5, rng)
                for r in RUN_LABELS
            ],
            "CORAL vs. chance (8 runs)",
            "1 chance",
        )
    )
    # 2. Does replacing DNABERT-2 by an RNA language model improve CORAL? (frozen heads)
    pairs = [
        ("frozen_rna_fm_l1001", "frozen_dnabert2_l1001"),
        ("frozen_rinalmo_l1001", "frozen_dnabert2_l1001"),
        ("frozen_rna_fm_l1001", "frozen_rinalmo_l1001"),
    ]
    out.append(
        family(
            [
                row(
                    f"{FROZEN[a]} - {FROZEN[b]} (frozen heads)",
                    pop,
                    per[a],
                    per[b],
                    per[a] - per[b],
                    rng,
                )
                for a, b in pairs
            ],
            "Encoder substitution in CORAL (3 pairs)",
            "2 encoder",
        )
    )
    # 3. Does a longer scored window improve the released model?
    first, last = "pretrained_dnabert2_l101", "pretrained_dnabert2_l1001"
    out.append(
        family(
            [row("1,001 nt - 101 nt", pop, per[last], per[first], per[last] - per[first], rng)],
            "Window length, primary contrast",
            "3 window",
        )
    )
    steps = [
        (f"pretrained_dnabert2_l{b}", f"pretrained_dnabert2_l{a}", f"{b:,} nt - {a:,} nt")
        for a, b in itertools.pairwise(LENGTHS)
    ]
    out.append(
        family(
            [row(name, pop, per[b], per[a], per[b] - per[a], rng) for b, a, name in steps],
            "Window length, adjacent steps (4)",
            "3 window",
        )
    )
    # Per-RBP least-squares slope of AUROC on log2(window length), tested across RBPs.
    x = np.log2(LENGTHS)
    ys = per[[f"pretrained_dnabert2_l{n}" for n in LENGTHS]].to_numpy()
    slope = ((x - x.mean()) * (ys - ys.mean(axis=1, keepdims=True))).sum(axis=1) / (
        (x - x.mean()) ** 2
    ).sum()
    out.append(
        family(
            [
                row(
                    "AUROC change per doubling of window length (per-RBP slope)",
                    pop,
                    slope,
                    np.zeros(98),
                    slope,
                    rng,
                )
            ],
            "Window length, trend",
            "3 window",
        )
    )
    return pd.concat(out, ignore_index=True)


def context_tests(rng):
    units = pd.read_csv(INPUT / "04_context_units.csv")
    contrasts = pd.read_csv(INPUT / "04_context_contrasts.csv").query("metric == 'auroc'")
    sizes = units.groupby(["experiment", "source"]).sites.sum()
    out = []
    for experiment, group in contrasts.groupby("experiment", sort=False):
        auc = (
            units[units.experiment == experiment].groupby(["rbp", "source"]).auroc.mean().unstack()
        )
        rows = []
        for name in group.name:
            a, b = name.split(" - ")
            sites = sizes[experiment, a]
            rows.append(
                row(
                    name.replace("_", " "),
                    f"{experiment}: {sites:,} sites, 98 RBPs",
                    auc[a],
                    auc[b],
                    auc[a] - auc[b],
                    rng,
                )
            )
        finding = "4 embed-before-window" if experiment == "RNA-FM" else "5 HydraRNA context"
        out.append(family(rows, f"Context, {experiment}", finding))
    return pd.concat(out, ignore_index=True)


def probe_tables():
    per = pd.read_csv(INPUT / "02_probing_per_rbp.csv")
    wide = per.pivot(index="rbp", columns="feature_set", values="auroc")
    table = wide.rename(columns=lambda c: f"auroc_{c}")
    for key in PROBE_LMS:
        table[f"delta_{key}"] = wide[key] - wide.onehot
    table["test_windows"] = per.groupby("rbp").test_windows.first()
    table.reset_index().to_csv(OUT / "02_probing_delta_per_rbp.csv", index=False)
    return per, wide


def probe_tests(wide, rng):
    pop = "515,370 HepG2 test sites, 63 RBPs"
    out = [
        family(
            [
                row(f"{label} - one-hot", pop, wide[k], wide.onehot, wide[k] - wide.onehot, rng)
                for k, label in PROBE_LMS.items()
            ],
            "Probe: language model vs. one-hot (4)",
            "6 probe vs one-hot",
        )
    ]
    keys = list(PROBE_LMS)
    pairs = [(a, b) for i, a in enumerate(keys) for b in keys[i + 1 :]]
    out.append(
        family(
            [
                row(
                    f"{PROBE_LMS[a]} - {PROBE_LMS[b]}",
                    pop,
                    wide[a],
                    wide[b],
                    wide[a] - wide[b],
                    rng,
                )
                for a, b in pairs
            ],
            "Probe: between language models (6)",
            "6 probe vs one-hot",
        )
    )
    return pd.concat(out, ignore_index=True)


def music_tests(wide, rng):
    per = pd.read_csv(INPUT / "05_music_per_rbp.csv").query("variant == 'real'")
    music = per.pivot(index="rbp", columns="model", values="auroc").loc[wide.index]
    pop = "same 63 HepG2 RBPs; MuSIC 515,398 vs. probe 515,370 test windows"
    probes = {
        "rna_fm_target": "RNA-FM probe",
        "rinalmo_mega_target": "RiNALMo-mega probe",
        "onehot": "one-hot probe",
    }
    rows = [
        row(f"MuSIC {m} - {label}", pop, music[m], wide[k], music[m] - wide[k], rng)
        for m in MUSIC
        for k, label in probes.items()
    ]
    out = [family(rows, "MuSIC vs. linear probes (9)", "8 MuSIC vs probes")]
    pop = "515,398 HepG2 held-out windows, 63 RBPs"
    inner = [("centre 5k", "gpool 5k"), ("centre 20k", "centre 5k")]
    out.append(
        family(
            [
                row(f"MuSIC {a} - {b}", pop, music[a], music[b], music[a] - music[b], rng)
                for a, b in inner
            ],
            "MuSIC configurations (2)",
            "8 MuSIC vs probes",
        )
    )
    both = pd.read_csv(INPUT / "05_music_per_rbp.csv").pivot_table(
        index=["model", "rbp"], columns="variant", values="auroc"
    )
    out.append(
        family(
            [
                row(
                    f"MuSIC {m}: correct - permuted protein",
                    pop,
                    both.loc[m].real,
                    both.loc[m].permuted,
                    both.loc[m].real - both.loc[m].permuted,
                    rng,
                )
                for m in MUSIC
            ],
            "MuSIC protein permutation (3)",
            "8 MuSIC vs probes",
        )
    )
    return pd.concat(out, ignore_index=True), music


def spearman(name, x, y, population):
    rho, p = spearmanr(x, y)
    return {"association": name, "population": population, "n": len(x), "spearman_rho": rho, "p": p}


def associations(wide, music):
    pop = "63 HepG2 RBPs"
    rows = []
    for k, label in PROBE_LMS.items():
        delta = wide[k] - wide.onehot
        rows.append(
            spearman(f"{label} gain over one-hot vs. one-hot AUROC", delta, wide.onehot, pop)
        )
    cols = ["onehot", *PROBE_LMS]
    rho = wide[cols].corr(method="spearman").to_numpy()[np.triu_indices(len(cols), 1)]
    rows.append(
        {
            "association": "Per-RBP AUROC between the five probe representations (min)",
            "population": pop,
            "n": 63,
            "spearman_rho": rho.min(),
            "p": np.nan,
        }
    )
    rows.append(
        {
            "association": "Per-RBP AUROC between the five probe representations (max)",
            "population": pop,
            "n": 63,
            "spearman_rho": rho.max(),
            "p": np.nan,
        }
    )
    for m in MUSIC:
        rows.append(
            spearman(f"MuSIC {m} AUROC vs. RNA-FM probe AUROC", music[m], wide.rna_fm_target, pop)
        )
        rows.append(
            spearman(f"MuSIC {m} AUROC vs. one-hot probe AUROC", music[m], wide.onehot, pop)
        )
    table = pd.DataFrame(rows)
    table["holm_p"] = np.nan
    tested = table.p.notna()
    table.loc[tested, "holm_p"] = holm(table.loc[tested, "p"].to_numpy())
    return table


def heterogeneity(per, wide):
    """Between-RBP spread of probe AUROC against the per-RBP gene-bootstrap uncertainty."""
    rows = []
    for k in ["onehot", *PROBE_LMS]:
        sub = per[per.feature_set == k]
        se = (sub.ci_high - sub.ci_low) / (2 * 1.959964)
        var = sub.auroc.var(ddof=1)
        within = float((se**2).mean())
        rows.append(
            {
                "quantity": f"{PROBE_LMS.get(k, 'One-hot')} probe AUROC",
                "n": len(sub),
                "mean": sub.auroc.mean(),
                "sd_between_rbps": np.sqrt(var),
                "min": sub.auroc.min(),
                "max": sub.auroc.max(),
                "mean_within_rbp_se": np.sqrt(within),
                "share_of_variance_between_rbps": max(0.0, (var - within) / var),
            }
        )
    # Two-way decomposition (RBP x representation, one value per cell) of the probe AUROCs.
    values = wide[["onehot", *PROBE_LMS]].to_numpy()
    grand = values.mean()
    ss_rbp = values.shape[1] * ((values.mean(axis=1) - grand) ** 2).sum()
    ss_rep = values.shape[0] * ((values.mean(axis=0) - grand) ** 2).sum()
    ss_tot = ((values - grand) ** 2).sum()
    for name, ss in (
        ("RBP", ss_rbp),
        ("representation", ss_rep),
        ("residual", ss_tot - ss_rbp - ss_rep),
    ):
        rows.append(
            {
                "quantity": f"Share of probe AUROC variance: {name}",
                "n": values.size,
                "share_of_variance_between_rbps": ss / ss_tot,
            }
        )
    # Is the gain over one-hot concentrated in a few RBPs?
    for k, label in PROBE_LMS.items():
        d = (wide[k] - wide.onehot).sort_values(ascending=False)
        top = max(1, round(0.1 * len(d)))
        rows.append(
            {
                "quantity": f"{label} gain: mean without the {top} largest gains",
                "n": len(d) - top,
                "mean": d.iloc[top:].mean(),
                "share_of_variance_between_rbps": np.nan,
                "top_share_of_total_gain": d.iloc[:top].sum() / d.sum() if d.sum() > 0 else np.nan,
            }
        )
    return pd.DataFrame(rows)


def populations():
    """Table S1. Count each held-out panel once, even when multiple models scored it."""
    rows = []

    def record(name, n, sites):
        rows.append(dict(population=name, rbps=int(n), sites=int(sites)))

    matched = pd.read_csv(INPUT / "03_transfer_matched.csv")
    if len(matched) != 8 or len(matched[["n_sites", "n_rbps"]].drop_duplicates()) != 1:
        raise ValueError("Expected a single CORAL panel")
    record("CORAL intersection", matched.n_rbps.iloc[0], matched.n_sites.iloc[0])
    probes = pd.read_csv(INPUT / "02_probing_per_rbp.csv")
    music = pd.read_csv(INPUT / "05_music_per_rbp.csv")
    for title, frame, col in [("Probes", probes, "test_windows"), ("MuSIC", music, "n_windows")]:
        counts = frame.groupby("rbp")[col]
        if not counts.nunique().eq(1).all():
            raise ValueError(f"Inconsistent windows for {title}")
        record(title, len(counts), counts.first().sum())
    if set(probes.rbp) != set(music.rbp):
        raise ValueError("Different HepG2 RBP panels")
    units = pd.read_csv(INPUT / "04_context_units.csv")
    for title, group in units.groupby("experiment", sort=False):
        sizes = group.groupby("source").sites.sum()
        if sizes.nunique() != 1:
            raise ValueError(f"Different site counts for {title}")
        record(title, group.rbp.nunique(), sizes.iloc[0])
    return pd.DataFrame(rows)


def main():
    populations().to_csv(OUT / "06_statistics_populations.csv", index=False)
    rng = np.random.default_rng(SEED)
    per, wide = probe_tables()
    music_table, music = music_tests(wide, rng)
    tests = pd.concat(
        [transfer_tests(rng), context_tests(rng), probe_tests(wide, rng), music_table],
        ignore_index=True,
    )
    tests.to_csv(OUT / "06_statistics_paired.csv", index=False)
    associations(wide, music).to_csv(OUT / "06_statistics_associations.csv", index=False)
    heterogeneity(per, wide).to_csv(OUT / "06_statistics_heterogeneity.csv", index=False)
    return tests


if __name__ == "__main__":
    tests = main()
    with pd.option_context("display.width", 250, "display.max_rows", 100):
        print(
            tests[
                [
                    "comparison",
                    "n",
                    "mean",
                    "median",
                    "ci_low",
                    "ci_high",
                    "d_z",
                    "n_positive",
                    "holm_wilcoxon_p",
                    "holm_sign_p",
                ]
            ]
            .round(5)
            .to_string()
        )
