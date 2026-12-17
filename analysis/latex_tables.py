"""Write the summary tables as LaTeX tabulars from the saved CSVs.

Run after ``tables.py`` and ``statistical_tests.py`` (``reproduce.py`` runs all three). One
file per table is written to ``figures/tables/<name>.tex``, named after its content.
"""

from pathlib import Path

import pandas as pd
import tables
from tables import FROZEN, INPUT, LENGTHS, MODELS, MUSIC

OUT = INPUT / "tables"
# transfer run -> (label, validation model)
ENCODERS = {"pretrained_dnabert2_l1001": ("Released CORAL", None)} | {
    run: (label, label) for run, label in FROZEN.items()
}
PROBES = tables.PROBES | {"onehot": "Positional one-hot"}


def f(x, digits=3, sign=False):
    """Format for print: no leading zero, a true minus sign, '--' for missing."""
    if x is None or pd.isna(x):
        return "--"
    text = f"{x:+.{digits}f}" if sign else f"{x:.{digits}f}"
    return text.replace("0.", ".", 1).replace("-", "$-$")


def write(name, header, rows):
    OUT.mkdir(parents=True, exist_ok=True)
    spec = "l" + "r" * (len(header) - 1)
    lines = [rf"\begin{{tabular}}{{{spec}}}", r"\toprule", " & ".join(header) + r" \\", r"\midrule"]
    lines += [" & ".join(map(str, row)) + r" \\" for row in rows]
    lines += [r"\bottomrule", r"\end{tabular}", ""]
    (OUT / f"{name}.tex").write_text("\n".join(lines))
    print(f"figures/tables/{name}.tex")


def main():
    selected = pd.read_csv(INPUT / "01_validation_selected.csv").set_index("model")
    matched = pd.read_csv(INPUT / "03_transfer_matched.csv").set_index("run")
    write(
        "coral_summary",
        ["Encoder", "Val. MCC", "AUROC", "AUPRC"],
        [
            [label, f(selected.mcc.get(model)), f(matched.auroc[run]), f(matched.auprc[run])]
            for run, (label, model) in ENCODERS.items()
        ]
        + [["HydraRNA", f(selected.mcc["HydraRNA"]), "--", "--"]],
    )

    summary = pd.read_csv(INPUT / "02_probing_summary.csv").set_index("feature_set")
    delta = pd.read_csv(INPUT / "02_probing_paired.csv").set_index("a")["mean"]
    probe_rows = [
        [label, f(summary["mean"][key], 4), f(delta.get(key), 4, sign=True)]
        for key, label in PROBES.items()
    ]
    write("probe_summary", ["Representation", "AUROC", r"$\Delta$ vs.\ one-hot"], probe_rows)

    head = pd.read_csv(INPUT / "05_music_headline.csv").set_index(["model", "variant"])
    perm = pd.read_csv(INPUT / "05_music_permutation.csv").set_index("model")
    real = head.xs("real", level="variant")
    write(
        "music_summary",
        ["", *[m.replace(" ", "-") for m in MUSIC]],
        [
            *[
                [label, *[f(real[col][m], 4) for m in MUSIC]]
                for label, col in (("AUROC", "auroc"), ("AUPRC", "auprc"),
                                   ("Balanced acc.", "balanced_accuracy"), ("Macro-F1", "f1_macro"))
            ],
            [
                "Min / max AUROC",
                *[f"{f(perm.real_min_auroc[m])}/{f(perm.real_max_auroc[m])}" for m in MUSIC],
            ],
            [r"$\Delta_\mathrm{prot}$", *[f(perm["mean"][m], 4, sign=True) for m in MUSIC]],
        ],
    )

    probes = pd.read_csv(INPUT / "02_probing_per_rbp.csv")
    units = pd.read_csv(INPUT / "04_context_units.csv")
    sites = units.groupby(["experiment", "source"]).sites.sum()
    write(
        "panels",
        ["Experiment", "RBPs", "Sites"],
        [
            ["Released CORAL and frozen CORAL variants, common sites", 98, f"{matched.n_sites.iloc[0]:,}"],
            ["Target-nucleotide probes, 201 nt", probes.rbp.nunique(),
             f"{probes.groupby('feature_set').test_windows.sum().iloc[0]:,}"],
            ["Joint MuSIC, 201 nt", int(real.n_rbps.iloc[0]), f"{real.n_windows.iloc[0]:,}"],
            ["RNA-FM context, 201 / 1,001 nt", 98, f"{sites['RNA-FM', 'window']:,}"],
            ["HydraRNA full-gene subset", units[units.experiment == "HydraRNA (full gene)"].rbp.nunique(),
             f"{sites['HydraRNA (full gene)', 'window_201']:,}"],
            ["HydraRNA extended-context subset", units[units.experiment == "HydraRNA (to 10 kb)"].rbp.nunique(),
             f"{sites['HydraRNA (to 10 kb)', 'window_201']:,}"],
        ],
    )

    epochs = pd.read_csv(INPUT / "01_validation_epochs.csv").query("phase == 'validation'")
    mcc = epochs.pivot(index="epoch", columns="model", values="mcc")
    chosen = epochs[epochs.selected].set_index("model").epoch
    models = list(MODELS.values())
    write(
        "validation_epochs",
        ["Epoch", *models],
        [
            [int(e), *[(r"\textbf{%s}" if chosen[m] == e else "%s") % f(mcc.at[e, m]) for m in models]]
            for e in mcc.index
        ]
        + [["Median", *[f(mcc[m].median()) for m in models]]],
    )

    write(
        "transfer_metrics",
        ["Encoder", "Bal. accuracy", "Macro-F1", "AUROC", "AUPRC"],
        [
            [label, *[f(matched[k][run]) for k in ("balanced_accuracy", "macro_f1", "auroc", "auprc")]]
            for run, (label, _) in ENCODERS.items()
        ],
    )

    pairs = pd.read_csv(INPUT / "03_transfer_paired.csv")
    label = {run: name for run, (name, _) in ENCODERS.items()}
    write(
        "transfer_paired",
        ["Comparison (first minus second)", r"$\Delta$AUROC", "95\\% CI", "Holm $p$"],
        [
            [f"{label[r.a]} -- {label[r.b]}", f(r.mean, sign=True),
             f"[{f(r.ci_low)}, {f(r.ci_high)}]", f"{r.holm_p:.2g}"]
            for r in pairs.itertuples()
        ],
    )

    write(
        "window_length",
        ["Window (nt)", "Bal. accuracy", "AUROC", "AUPRC"],
        [
            [f"{n:,}", *[f(matched[k][f"pretrained_dnabert2_l{n}"]) for k in ("balanced_accuracy", "auroc", "auprc")]]
            for n in LENGTHS
        ],
    )

    absolute = pd.read_csv(INPUT / "04_context_absolute.csv").query("metric == 'auroc'")
    absolute = absolute.set_index(["experiment", "name"])["mean"]
    contrasts = pd.read_csv(INPUT / "04_context_paired.csv").query("metric == 'auroc'")
    rows = []
    for r in contrasts.itertuples():
        a, b = r.name.split(" - ")
        rows.append(
            [r.experiment, a.replace("_", " "),
             f(absolute[r.experiment, b], 4), f(absolute[r.experiment, a], 4),
             f(r.mean, 5, sign=True), f"[{f(r.ci_low, 4)}, {f(r.ci_high, 4)}]", f"{r.holm_p:.2g}"]
        )
    write(
        "context",
        ["Cohort", "Extended input", "201 nt", "Extended", r"$\Delta$AUROC", "95\\% CI", "Holm $p$"],
        rows,
    )

    curves = pd.read_csv(INPUT / "05_music_training.csv")
    rows = {"Epochs": [], "Selected epoch": [], "Best val. AUROC": [], "Wall-clock (h)": []}
    for m in MUSIC:
        run = curves[curves.model == m]
        last = run[run.phase == run.phase.iloc[-1]]
        best = last.loc[last.val_auc.idxmax()]
        rows["Epochs"].append(" + ".join(str(len(g)) for _, g in run.groupby("phase", sort=False)))
        rows["Selected epoch"].append(int(best.epoch))
        rows["Best val. AUROC"].append(f(best.val_auc, 4))
        rows["Wall-clock (h)"].append(f"{run.seconds.sum() / 3600:.1f}")
    write("music_training", ["", *[m.replace(" ", "-") for m in MUSIC]],
          [[k, *v] for k, v in rows.items()])

    write(
        "permutation",
        ["Configuration", "Correct", "Permuted", r"$\Delta$AUROC", "95\\% CI"],
        [
            [m, f(perm.real_auroc[m], 4), f(perm.permuted_auroc[m], 4), f(perm["mean"][m], 4, sign=True),
             f"[{f(perm.ci_low[m], 5)}, {f(perm.ci_high[m], 5)}]"]
            for m in MUSIC
        ],
    )

    cal = pd.read_csv(INPUT / "05_music_calibration.csv").query("variant == 'real'").set_index("model")
    write(
        "threshold",
        ["Configuration", "Threshold 0.5", "Best shared", "Per-RBP optimum"],
        [
            [m, f(cal["balanced_accuracy_at_0.5"][m], 4), f(cal.balanced_accuracy_at_shared[m], 4),
             f(cal.balanced_accuracy_at_per_rbp_optimum[m], 4)]
            for m in MUSIC[1:]
        ],
    )


    statistics_tables()


def p_text(p):
    """p-value for a table: two significant digits, or a bound below 1e-4."""
    if pd.isna(p):
        return "--"
    if p < 1e-4:
        return r"$<10^{-4}$"
    return f"{p:.2g}" if p < 0.1 else f"{p:.2f}"


# (family, comparison in 06_statistics_paired.csv, label in the manuscript). Main text.
MAIN = [
    ("CORAL vs. chance (8 runs)", "Released CORAL, 1,001 nt vs. 0.5", "Released CORAL (1,001 nt) $-$ 0.5"),
    ("CORAL vs. chance (8 runs)", "Released CORAL, 101 nt vs. 0.5", "Released CORAL (101 nt) $-$ 0.5"),
    ("CORAL vs. chance (8 runs)", "Frozen DNABERT-2 head, 1,001 nt vs. 0.5", "DNABERT-2 head $-$ 0.5"),
    ("CORAL vs. chance (8 runs)", "Frozen RiNALMo-mega head, 1,001 nt vs. 0.5", "RiNALMo-mega head $-$ 0.5"),
    ("Encoder substitution in CORAL (3 pairs)", "RNA-FM - DNABERT-2 (frozen heads)", "RNA-FM head $-$ DNABERT-2 head"),
    ("Encoder substitution in CORAL (3 pairs)", "RiNALMo-mega - DNABERT-2 (frozen heads)", "RiNALMo-mega head $-$ DNABERT-2 head"),
    ("Window length, primary contrast", "1,001 nt - 101 nt", "Released CORAL: 1,001 nt $-$ 101 nt"),
    ("Context, RNA-FM", "context - window", "RNA-FM: 1,001-nt context $-$ 201 nt"),
    ("Context, HydraRNA (full gene)", "context 1001 - window 201", "HydraRNA, short genes: 1,001 nt $-$ 201 nt"),
    ("Context, HydraRNA (full gene)", "full context - window 201", "HydraRNA, short genes: full gene $-$ 201 nt"),
    ("Context, HydraRNA (to 10 kb)", "context 10239 - window 201", "HydraRNA, long genes: 10,239 nt $-$ 201 nt"),
    ("Probe: language model vs. one-hot (4)", "RNA-FM - one-hot", "Probe: RNA-FM $-$ one-hot"),
    ("Probe: language model vs. one-hot (4)", "RiNALMo-mega - one-hot", "Probe: RiNALMo-mega $-$ one-hot"),
    ("Probe: language model vs. one-hot (4)", "HydraRNA - one-hot", "Probe: HydraRNA $-$ one-hot"),
    ("Probe: language model vs. one-hot (4)", "DNABERT-2 - one-hot", "Probe: DNABERT-2 $-$ one-hot"),
    ("Probe: between language models (6)", "RNA-FM - RiNALMo-mega", "Probe: RNA-FM $-$ RiNALMo-mega"),
    ("MuSIC configurations (2)", "MuSIC centre 5k - gpool 5k", "MuSIC: centre-5k $-$ gpool-5k"),
    ("MuSIC configurations (2)", "MuSIC centre 20k - centre 5k", "MuSIC: centre-20k $-$ centre-5k"),
    ("MuSIC vs. linear probes (9)", "MuSIC centre 20k - RNA-FM probe", "MuSIC centre-20k $-$ RNA-FM probe"),
    ("MuSIC vs. linear probes (9)", "MuSIC centre 20k - one-hot probe", "MuSIC centre-20k $-$ one-hot probe"),
    ("MuSIC protein permutation (3)", "MuSIC gpool 5k: correct - permuted protein", "MuSIC gpool-5k: correct $-$ permuted protein"),
    ("MuSIC protein permutation (3)", "MuSIC centre 5k: correct - permuted protein", "MuSIC centre-5k: correct $-$ permuted protein"),
]


def stat_row(r, label):
    digits = 5 if abs(r["mean"]) < 0.0005 else 3
    return [label, f"{r.n:.0f}", f(r["mean"], digits, sign=True), f"[{f(r.ci_low, 3)}, {f(r.ci_high, 3)}]",
            f(r["median"], 3, sign=True), f"{r.d_z:.2f}".replace("-", "$-$"),
            f"{r.n_positive:.0f}/{r.n:.0f}", p_text(r.holm_wilcoxon_p)]


def statistics_tables():
    stats = pd.read_csv(INPUT / "06_statistics_paired.csv")
    keyed = stats.set_index(["family", "comparison"])
    header = ["Comparison", "$n$", "Mean $\\Delta$", "95\\% CI", "Median", "$d_z$", "Improved",
              "Holm $p$"]
    write("statistics_main", header, [stat_row(keyed.loc[(fam, comp)], label) for fam, comp, label in MAIN])
    rows = []
    for fam, group in stats.groupby("family", sort=False):
        rows.append([rf"\multicolumn{{9}}{{l}}{{\emph{{{fam}}}}}"])
        rows += [stat_row(r, r.comparison.replace(" - ", " $-$ ").replace("vs. 0.5", "$-$ 0.5"))
                 + [p_text(r.holm_sign_p)] for _, r in group.iterrows()]
    write("statistics_full", header + ["Holm sign $p$"], rows)

    assoc = pd.read_csv(INPUT / "06_statistics_associations.csv")
    write("statistics_associations", ["Association across RBPs", "$n$", r"Spearman $\rho$", "Holm $p$"],
          [[r.association, r.n, f"{r.spearman_rho:.2f}".replace("-", "$-$"), p_text(r.holm_p)]
           for r in assoc.itertuples()])

    het = pd.read_csv(INPUT / "06_statistics_heterogeneity.csv")
    spread = het[het.sd_between_rbps.notna()]
    write("statistics_heterogeneity",
          ["Probe representation", "Mean", "SD across RBPs", "Range", "Mean within-RBP SE",
           "Between-RBP share"],
          [[r.quantity.replace(" probe AUROC", ""), f(r["mean"]), f(r.sd_between_rbps),
            f"{f(r['min'])}--{f(r['max'])}", f(r.mean_within_rbp_se), f"{r.share_of_variance_between_rbps:.2f}"]
           for _, r in spread.iterrows()])

    delta = pd.read_csv(INPUT / "02_probing_delta_per_rbp.csv").set_index("rbp")
    order = delta.delta_rna_fm_target.sort_values()
    music = pd.read_csv(INPUT / "05_music_per_rbp.csv").query("variant == 'real' and model == 'centre 20k'")
    gap = (music.set_index("rbp").auroc - delta.auroc_rna_fm_target).sort_values()
    rows = []
    for name, rbps in (("Largest RNA-FM gains", order.index[::-1][:6]),
                       ("Smallest RNA-FM gains", order.index[:6])):
        rows.append([rf"\multicolumn{{6}}{{l}}{{\emph{{{name}}}}}"])
        rows += [[rbp, f(delta.auroc_onehot[rbp]), f(delta.auroc_rna_fm_target[rbp]),
                  f(delta.delta_rna_fm_target[rbp], sign=True), f(delta.gc_shift[rbp], sign=True),
                  f(gap[rbp], sign=True)] for rbp in rbps]
    rows.append([r"\multicolumn{6}{l}{\emph{Largest MuSIC centre-20k deficits relative to the RNA-FM probe}}"])
    rows += [[rbp, f(delta.auroc_onehot[rbp]), f(delta.auroc_rna_fm_target[rbp]),
              f(delta.delta_rna_fm_target[rbp], sign=True), f(delta.gc_shift[rbp], sign=True),
              f(gap[rbp], sign=True)] for rbp in gap.index[:6]]
    write("probe_extremes", ["RBP", "One-hot", "RNA-FM", r"$\Delta$ RNA-FM", "GC shift",
                             r"MuSIC $-$ RNA-FM"], rows)


if __name__ == "__main__":
    main()
