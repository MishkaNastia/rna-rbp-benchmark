"""The audit's claims, declared.

Every number in ``docs/RESEARCH_AUDIT.md`` is one entry here, and an entry may only read a
table of :data:`src.analysis.audit.registry.SOURCES` -- the tracked CSVs under ``figures/`` and
the tables under ``results/``. A result the two trees do not hold therefore cannot be claimed,
which is what keeps the audit to what the repository releases.

The ids are ``D-*`` for the probing dataset and ``E<n>-*`` for experiment *n* of
``README.md``: 1 CORAL validation, 2 linear probing, 3 zero-shot CORAL and window length,
4 extended sequence context.
"""

from __future__ import annotations

from src.analysis.audit.registry import Claim

#: Labels of the four frozen encoders in figure 1, in the order the audit reports them.
_ENCODERS: tuple[tuple[str, str], ...] = (
    ("rna_fm", "RNA-FM"),
    ("dnabert2", "DNABERT-2"),
    ("rinalmo", "RiNALMo-mega"),
    ("hydra_rna", "HydraRNA"),
)

#: Feature sets of figure 2, in the order the audit reports them.
_FEATURE_SETS: tuple[tuple[str, str], ...] = (
    ("rna_fm", "rna_fm_target", "RNA-FM target"),
    ("rinalmo", "rinalmo_mega_target", "RiNALMo-mega target"),
    ("hydra_rna", "hydra_rna_target", "HydraRNA target"),
    ("onehot", "onehot", "one-hot"),
    ("dnabert2", "dnabert2_target", "DNABERT-2 target"),
)

#: The eight zero-shot runs of figure 3, in the order the audit reports them.
_RUNS: tuple[tuple[str, str, str], ...] = (
    ("l101", "pretrained_dnabert2_l101", "released CORAL at 101 nt"),
    ("l201", "pretrained_dnabert2_l201", "released CORAL at 201 nt"),
    ("l401", "pretrained_dnabert2_l401", "released CORAL at 401 nt"),
    ("l801", "pretrained_dnabert2_l801", "released CORAL at 801 nt"),
    ("l1001", "pretrained_dnabert2_l1001", "released CORAL at 1,001 nt"),
    ("frozen_dnabert2", "frozen_dnabert2_l1001", "the frozen DNABERT-2 head at 1,001 nt"),
    ("frozen_rna_fm", "frozen_rna_fm_l1001", "the frozen RNA-FM head at 1,001 nt"),
    ("frozen_rinalmo", "frozen_rinalmo_l1001", "the frozen RiNALMo-mega head at 1,001 nt"),
)


def _validation() -> list[Claim]:
    """Figure 1: the four frozen-encoder heads and the released checkpoint."""
    claims: list[Claim] = []
    for key, model in _ENCODERS:
        base = {"panel": "A", "model": model, "split": "validation", "is_selected": True}
        claims += [
            Claim(
                f"E1-mcc-{key}",
                "experiment 1",
                f"{model}: validation MCC on fold 256 at its selected epoch",
                "fig1",
                "value",
                {**base, "metric": "mcc"},
                unit="MCC",
            ),
            Claim(
                f"E1-acc-{key}",
                "experiment 1",
                f"{model}: validation accuracy on fold 256 at its selected epoch",
                "fig1",
                "value",
                {**base, "metric": "accuracy"},
                unit="accuracy",
            ),
            Claim(
                f"E1-epoch-{key}",
                "experiment 1",
                f"{model}: the epoch selected on validation MCC",
                "fig1",
                "selected_epoch",
                {"panel": "A", "model": model},
                fmt="int",
                unit="epoch",
            ),
        ]
    claims += [
        Claim(
            "E1-spike-mean",
            "experiment 1",
            "RNA-FM: mean validation MCC over the nine epochs that were not selected",
            "fig1",
            "value",
            {
                "panel": "A",
                "model": "RNA-FM",
                "split": "validation",
                "metric": "mcc",
                "is_selected": False,
            },
            reduce="mean",
            unit="MCC",
        ),
        Claim(
            "E1-spike-sd",
            "experiment 1",
            "RNA-FM: sd of validation MCC over those nine epochs",
            "fig1",
            "value",
            {
                "panel": "A",
                "model": "RNA-FM",
                "split": "validation",
                "metric": "mcc",
                "is_selected": False,
            },
            reduce="sd",
            unit="MCC",
        ),
        Claim(
            "E1-encoders",
            "experiment 1",
            "encoders trained in panel A",
            "fig1",
            "model",
            {"panel": "A"},
            reduce="nunique",
            fmt="int",
            unit="runs",
        ),
        Claim(
            "E1-released-mcc",
            "experiment 1",
            "the released checkpoint on fold 2161: MCC",
            "fig1",
            "value",
            {"panel": "B", "metric": "mcc"},
            unit="MCC",
        ),
        Claim(
            "E1-released-auroc",
            "experiment 1",
            "the released checkpoint on fold 2161: AUROC",
            "fig1",
            "value",
            {"panel": "B", "metric": "auroc"},
        ),
        Claim(
            "E1-released-accuracy",
            "experiment 1",
            "the released checkpoint on fold 2161: accuracy",
            "fig1",
            "value",
            {"panel": "B", "metric": "accuracy"},
            unit="accuracy",
        ),
        Claim(
            "E1-seen-2161",
            "experiment 1",
            "fold 2161: share of its validation positives that are positive pairs of the "
            "released checkpoint's own training set",
            "fig1_folds",
            "positives_seen_fraction",
            {"fold": 2161},
            unit="share of pairs",
        ),
        Claim(
            "E1-seen-256",
            "experiment 1",
            "fold 256: the same share, for the fold the four heads were trained and scored on",
            "fig1_folds",
            "positives_seen_fraction",
            {"fold": 256},
            unit="share of pairs",
        ),
        Claim(
            "E1-pairs-256",
            "experiment 1",
            "fold 256: validation pairs behind every panel-A number",
            "fig1_folds",
            "val_pairs",
            {"fold": 256},
            fmt="comma",
            unit="pairs",
        ),
        Claim(
            "E1-pairs-2161",
            "experiment 1",
            "fold 2161: validation pairs behind every panel-B number",
            "fig1_folds",
            "val_pairs",
            {"fold": 2161},
            fmt="comma",
            unit="pairs",
        ),
        Claim(
            "E1-seen-negatives",
            "experiment 1",
            "validation negatives of either fold that appear as training positives",
            "fig1_folds",
            "negatives_seen_as_training_positives",
            {},
            reduce="max",
            fmt="int",
            unit="pairs",
        ),
    ]
    return claims


def _probing() -> list[Claim]:
    """Figure 2: linear probing of frozen embeddings against positional one-hot."""
    claims: list[Claim] = []
    for key, feature_set, label in _FEATURE_SETS:
        claims += [
            Claim(
                f"E2-mean-{key}",
                "experiment 2",
                f"{label}: mean test AUROC over the 63 RBPs",
                "probing_descriptives",
                "mean",
                {"feature_set": feature_set},
            ),
            Claim(
                f"E2-ci-low-{key}",
                "experiment 2",
                f"{label}: lower end of the 95 % t-interval of that mean",
                "probing_descriptives",
                "t_low",
                {"feature_set": feature_set},
                document=False,
            ),
            Claim(
                f"E2-ci-high-{key}",
                "experiment 2",
                f"{label}: upper end of the 95 % t-interval of that mean",
                "probing_descriptives",
                "t_high",
                {"feature_set": feature_set},
                document=False,
            ),
        ]
    for key, _, label in _FEATURE_SETS[:3] + _FEATURE_SETS[4:]:
        comparison = f"{label} - one-hot"
        claims += [
            Claim(
                f"E2-gain-{key}",
                "experiment 2",
                f"{label} minus one-hot, paired over the 63 RBPs",
                "probing_contrasts",
                "mean",
                {"comparison": comparison},
                unit="AUROC difference",
            ),
            Claim(
                f"E2-gain-rbps-{key}",
                "experiment 2",
                f"RBPs of 63 where {label} beats one-hot",
                "probing_contrasts",
                "n_positive",
                {"comparison": comparison},
                fmt="int",
                unit="RBPs",
            ),
            Claim(
                f"E2-gain-clean-{key}",
                "experiment 2",
                f"{label} minus one-hot after the near-duplicate test windows are removed",
                "probing_contrasts",
                "mean_clean",
                {"comparison": comparison},
                unit="AUROC difference",
            ),
        ]
    claims += [
        Claim(
            "E2-gain-holm",
            "experiment 2",
            "largest Holm-adjusted p of the four confirmatory contrasts against one-hot",
            "probing_contrasts",
            "holm_p",
            {"family": "embedding vs one-hot"},
            reduce="max",
            fmt="sci",
            unit="p",
        ),
        Claim(
            "E2-gain-two-level-low",
            "experiment 2",
            "RNA-FM minus one-hot: lower end of the interval that resamples RBPs and genes",
            "probing_contrasts",
            "two_level_low",
            {"comparison": "RNA-FM target - one-hot"},
            unit="AUROC difference",
        ),
        Claim(
            "E2-gain-two-level-high",
            "experiment 2",
            "RNA-FM minus one-hot: upper end of that interval",
            "probing_contrasts",
            "two_level_high",
            {"comparison": "RNA-FM target - one-hot"},
            unit="AUROC difference",
        ),
        Claim(
            "E2-gain-first15",
            "experiment 2",
            "RNA-FM minus one-hot on the 15 RBPs reported first",
            "probing_sensitivity",
            "mean",
            {"variant": "first 15", "comparison": "RNA-FM target - one-hot"},
            unit="AUROC difference",
        ),
        Claim(
            "E2-gain-other48",
            "experiment 2",
            "RNA-FM minus one-hot on the 48 RBPs added afterwards",
            "probing_sensitivity",
            "mean",
            {"variant": "other 48", "comparison": "RNA-FM target - one-hot"},
            unit="AUROC difference",
        ),
        Claim(
            "E2-encoder-gap",
            "experiment 2",
            "RNA-FM target minus RiNALMo-mega target, the closest pair of encoders",
            "probing_contrasts",
            "mean",
            {"comparison": "RNA-FM target - RiNALMo-mega target"},
            unit="AUROC difference",
        ),
        Claim(
            "E2-windows",
            "experiment 2",
            "test windows every feature set of an RBP is scored on, summed over the 63 RBPs",
            "probing_descriptives",
            "test_windows",
            {},
            reduce="single",
            fmt="comma",
            unit="windows",
        ),
        Claim(
            "E2-genes",
            "experiment 2",
            "median test genes per RBP, the unit the per-RBP intervals resample",
            "probing_descriptives",
            "test_genes_median",
            {},
            reduce="single",
            fmt="comma",
            unit="genes",
        ),
        Claim(
            "E2-probes",
            "experiment 2",
            "probes read, one per RBP and feature set",
            "probing_checks",
            "value",
            {"check": "probes read"},
            fmt="int",
            unit="probes",
        ),
        Claim(
            "E2-figure-mean-rna_fm",
            "experiment 2",
            "RNA-FM target: the same mean as the figure's own CSV states",
            "fig2_summary",
            "mean",
            {"feature_set": "rna_fm_target"},
        ),
        Claim(
            "E2-figure-mean-onehot",
            "experiment 2",
            "one-hot: the same mean as the figure's own CSV states",
            "fig2_summary",
            "mean",
            {"feature_set": "onehot"},
        ),
        Claim(
            "E2-figure-rbps",
            "experiment 2",
            "RBPs in the figure's per-RBP table",
            "fig2",
            "rbp",
            {},
            reduce="nunique",
            fmt="int",
            unit="RBPs",
        ),
        Claim(
            "E2-published-gap",
            "experiment 2",
            "largest absolute difference between the AUROC recomputed here and the published "
            "per-RBP table",
            "probing_checks",
            "value",
            {"check": "max |auroc - published|"},
            fmt="f5",
            unit="AUROC",
        ),
    ]
    return claims


def _zero_shot() -> list[Claim]:
    """Figure 3: the eight zero-shot runs on eCLIP, and the window-length ladder."""
    claims: list[Claim] = []
    for key, run, label in _RUNS:
        claims += [
            Claim(
                f"E3-auroc-{key}",
                "experiment 3",
                f"{label}: mean AUROC over the 98 RBPs",
                "zero_shot_descriptives",
                "mean",
                {"run": run, "metric": "auroc"},
            ),
            Claim(
                f"E3-chance-{key}",
                "experiment 3",
                f"{label}: that mean minus chance",
                "zero_shot_vs_chance",
                "mean",
                {"run": run, "metric": "auroc"},
                unit="AUROC difference",
                document=False,
            ),
            Claim(
                f"E3-chance-p-{key}",
                "experiment 3",
                f"{label}: Holm-adjusted p of the test against chance",
                "zero_shot_vs_chance",
                "holm_p",
                {"run": run, "metric": "auroc"},
                fmt="sci",
                unit="p",
                document=False,
            ),
        ]
    claims += [
        Claim(
            "E3-below-chance",
            "experiment 3",
            "runs of the eight whose AUROC is below chance with Holm-adjusted p < 0.05",
            "zero_shot_vs_chance",
            "run",
            {"metric": "auroc", "direction": "below chance", "holm_p": ("<", 0.05)},
            reduce="count",
            fmt="int",
            unit="runs",
        ),
        Claim(
            "E3-above-chance",
            "experiment 3",
            "runs of the eight whose AUROC is above chance with Holm-adjusted p < 0.05",
            "zero_shot_vs_chance",
            "run",
            {"metric": "auroc", "direction": "above chance", "holm_p": ("<", 0.05)},
            reduce="count",
            fmt="int",
            unit="runs",
        ),
        Claim(
            "E3-length-gain",
            "experiment 3",
            "1,001 nt minus 101 nt, paired over the 98 RBPs",
            "zero_shot_contrasts",
            "mean",
            {
                "metric": "auroc",
                "family": "window length vs 101 nt",
                "comparison": "CORAL (released), 1,001 nt - CORAL (released), 101 nt",
            },
            unit="AUROC difference",
        ),
        Claim(
            "E3-length-gain-rbps",
            "experiment 3",
            "RBPs of 98 where 1,001 nt beats 101 nt",
            "zero_shot_contrasts",
            "n_positive",
            {
                "metric": "auroc",
                "family": "window length vs 101 nt",
                "comparison": "CORAL (released), 1,001 nt - CORAL (released), 101 nt",
            },
            fmt="int",
            unit="RBPs",
        ),
        Claim(
            "E3-length-slope",
            "experiment 3",
            "AUROC gained per doubling of the window, fitted inside each RBP",
            "zero_shot_length_trend",
            "mean",
            {"metric": "auroc", "statistic": "slope per doubling"},
            unit="AUROC per doubling",
        ),
        Claim(
            "E3-length-monotone",
            "experiment 3",
            "RBPs of 98 whose five window lengths rise monotonically",
            "zero_shot_length_trend",
            "rbps_monotone_up",
            {"metric": "auroc", "statistic": "rank correlation"},
            fmt="int",
            unit="RBPs",
        ),
        Claim(
            "E3-length-slope-macro-f1",
            "experiment 3",
            "macro-F1 gained per doubling of the window, over the same runs",
            "zero_shot_length_trend",
            "mean",
            {"metric": "macro_f1", "statistic": "slope per doubling"},
            unit="macro-F1 per doubling",
        ),
        Claim(
            "E3-encoder-rna-fm",
            "experiment 3",
            "frozen RNA-FM minus frozen DNABERT-2 at 1,001 nt, the heads' own comparison",
            "zero_shot_contrasts",
            "mean",
            {
                "metric": "auroc",
                "comparison": "frozen RNA-FM, 1,001 nt - frozen DNABERT-2, 1,001 nt",
            },
            unit="AUROC difference",
        ),
        Claim(
            "E3-encoder-rinalmo",
            "experiment 3",
            "frozen RiNALMo-mega minus frozen DNABERT-2 at 1,001 nt",
            "zero_shot_contrasts",
            "mean",
            {
                "metric": "auroc",
                "comparison": "frozen RiNALMo-mega, 1,001 nt - frozen DNABERT-2, 1,001 nt",
            },
            unit="AUROC difference",
        ),
        Claim(
            "E3-auprc-frozen-dnabert2",
            "experiment 3",
            "frozen DNABERT-2 at 1,001 nt: AUPRC minus chance, while its AUROC sits at chance",
            "zero_shot_vs_chance",
            "mean",
            {"run": "frozen_dnabert2_l1001", "metric": "auprc"},
            unit="AUPRC difference",
        ),
        Claim(
            "E3-sites",
            "experiment 3",
            "matched eCLIP test sites every run is scored on",
            "zero_shot_descriptives",
            "sites",
            {"metric": "auroc"},
            reduce="single",
            fmt="comma",
            unit="sites",
        ),
        Claim(
            "E3-experiments",
            "experiment 3",
            "eCLIP experiments (RBP and cell line) behind those sites",
            "zero_shot_descriptives",
            "experiments",
            {"metric": "auroc"},
            reduce="single",
            fmt="int",
            unit="experiments",
        ),
        Claim(
            "E3-rbps",
            "experiment 3",
            "RBPs, the statistical unit of every test in this experiment",
            "zero_shot_checks",
            "value",
            {"check": "RBPs"},
            fmt="int",
            unit="RBPs",
        ),
        Claim(
            "E3-experiments-below-101",
            "experiment 3",
            "experiments of 140 whose own interval lies below chance at 101 nt",
            "zero_shot_descriptives",
            "experiments_ci_below_null",
            {"run": "pretrained_dnabert2_l101", "metric": "auroc"},
            fmt="int",
            unit="experiments",
        ),
        Claim(
            "E3-figure-auroc-l1001",
            "experiment 3",
            "released CORAL at 1,001 nt: the same mean as the figure's own CSV states",
            "fig3",
            "mean",
            {"run": "pretrained_dnabert2_l1001", "group": "all", "metric": "auroc"},
        ),
        Claim(
            "E3-figure-auroc-frozen_dnabert2",
            "experiment 3",
            "the frozen DNABERT-2 head: the same mean as the figure's own CSV states",
            "fig3",
            "mean",
            {"run": "frozen_dnabert2_l1001", "group": "all", "metric": "auroc"},
        ),
        Claim(
            "E3-rna-fm-201",
            "experiment 3",
            "the frozen RNA-FM head at 201 nt, whose only source is the context experiment's "
            "control arm",
            "fig3",
            "mean",
            {"run": "frozen_rna_fm_l201", "group": "all", "metric": "auroc"},
        ),
    ]
    return claims


def _context() -> list[Claim]:
    """Figure 4: does the encoder gain from reading more than the 201 nt it is asked about?"""
    contrasts = (
        ("rna-fm-1001", "RNA-FM", "context - window", "all", "RNA-FM, 1,001 nt against 201 nt"),
        (
            "hydra-full-1001",
            "HydraRNA (full gene)",
            "context_1001 - window_201",
            "all",
            "HydraRNA on the full-gene subset, 1,001 nt against 201 nt",
        ),
        (
            "hydra-full-premrna",
            "HydraRNA (full gene)",
            "full_context - window_201",
            "all",
            "HydraRNA on the full-gene subset, the whole pre-mRNA against 201 nt",
        ),
        (
            "hydra-full-premrna-vs-1001",
            "HydraRNA (full gene)",
            "full_context - context_1001",
            "all",
            "HydraRNA on the full-gene subset, the whole pre-mRNA against 1,001 nt",
        ),
        (
            "hydra-10kb-1001",
            "HydraRNA (to 10 kb)",
            "context_1001 - window_201",
            "all",
            "HydraRNA on the long-gene subset, 1,001 nt against 201 nt",
        ),
        (
            "hydra-10kb-4095",
            "HydraRNA (to 10 kb)",
            "context_4095 - window_201",
            "all",
            "HydraRNA on the long-gene subset, 4,095 nt against 201 nt",
        ),
        (
            "hydra-10kb-10239",
            "HydraRNA (to 10 kb)",
            "context_10239 - window_201",
            "all",
            "HydraRNA on the long-gene subset, 10,239 nt against 201 nt",
        ),
    )
    claims: list[Claim] = []
    for key, experiment, name, subset, statement in contrasts:
        where = {
            "experiment": experiment,
            "name": name,
            "metric": "auroc",
            "cell_line": "all",
            "subset": subset,
        }
        claims += [
            Claim(
                f"E4-diff-{key}",
                "experiment 4",
                f"{statement}: paired difference over the 98 RBPs",
                "fig4_differences",
                "mean",
                where,
                fmt="f5",
                unit="AUROC difference",
            ),
            Claim(
                f"E4-low-{key}",
                "experiment 4",
                f"{statement}: lower end of the 95 % interval",
                "fig4_differences",
                "ci_low",
                where,
                fmt="f4",
                unit="AUROC difference",
                document=False,
            ),
            Claim(
                f"E4-high-{key}",
                "experiment 4",
                f"{statement}: upper end of the 95 % interval",
                "fig4_differences",
                "ci_high",
                where,
                fmt="f4",
                unit="AUROC difference",
                document=False,
            ),
            Claim(
                f"E4-p-{key}",
                "experiment 4",
                f"{statement}: Wilcoxon p, uncorrected",
                "fig4_differences",
                "wilcoxon_p",
                where,
                fmt="sci",
                unit="p",
                document=False,
            ),
        ]
    claims += [
        Claim(
            "E4-centred-hydra-full-1001",
            "experiment 4",
            "the one interval that excludes zero, repeated on the windows that no gene "
            "boundary shifted",
            "fig4_differences",
            "mean",
            {
                "experiment": "HydraRNA (full gene)",
                "name": "context_1001 - window_201",
                "metric": "auroc",
                "cell_line": "all",
                "subset": "centred",
            },
            unit="AUROC difference",
        ),
        Claim(
            "E4-best-arm",
            "experiment 4",
            "the highest mean AUROC any arm of the two context experiments reaches",
            "fig4",
            "mean",
            {
                "metric": "auroc",
                "cell_line": "all",
                "subset": "all",
                "arm": (
                    "in",
                    [
                        "201 nt window (control)",
                        "201 nt read from 1,001 nt",
                        "201 nt read from 4,095 nt",
                        "201 nt read from 10,239 nt",
                        "201 nt read from the whole pre-mRNA",
                        "1,001 nt window",
                    ],
                ),
            },
            reduce="max",
        ),
        Claim(
            "E4-rbps",
            "experiment 4",
            "RBPs each context contrast is paired over",
            "fig4_differences",
            "rbps",
            {"metric": "auroc", "cell_line": "all"},
            reduce="single",
            fmt="int",
            unit="RBPs",
        ),
    ]
    return claims


def _dataset() -> list[Claim]:
    """The probing dataset, from the tables step 1 wrote when it chose the RBPs."""
    train_test = {"earlier": "train", "later": "test"}
    return [
        Claim(
            "D-rbps",
            "dataset",
            "HepG2 RBPs in the probing dataset",
            "selection_counts",
            "RBP",
            {},
            reduce="nunique",
            fmt="int",
            unit="RBPs",
        ),
        Claim(
            "D-splits",
            "dataset",
            "RBP and split combinations, three splits per RBP",
            "selection_counts",
            "RBP",
            {},
            reduce="count",
            fmt="int",
            unit="rows",
        ),
        Claim(
            "D-windows",
            "dataset",
            "windows over every RBP and split, positives and negatives together",
            "selection_counts",
            ("window_positives", "window_negatives"),
            {},
            reduce="sum",
            fmt="comma",
            unit="windows",
        ),
        Claim(
            "D-balance-min",
            "dataset",
            "smallest positive share of any RBP and split",
            "selection_counts",
            "window_positive_share",
            {},
            reduce="min",
            unit="share of windows",
        ),
        Claim(
            "D-balance-max",
            "dataset",
            "largest positive share of any RBP and split",
            "selection_counts",
            "window_positive_share",
            {},
            reduce="max",
            unit="share of windows",
        ),
        Claim(
            "D-shared-genes",
            "dataset",
            "most gene ids any two splits of one RBP share",
            "selection_overlaps",
            "window_shared_genes",
            {},
            reduce="max",
            fmt="int",
            unit="genes",
        ),
        Claim(
            "D-shared-sequence",
            "dataset",
            "share of test windows whose sequence also appears in the training split of the "
            "same RBP",
            "selection_overlaps",
            ("later_windows_shared_sequence", "later_windows"),
            train_test,
            reduce="ratio",
            unit="share of test windows",
        ),
        Claim(
            "D-same-position",
            "dataset",
            "share of test windows that sit at a position the training split also holds",
            "selection_overlaps",
            ("later_windows_same_position", "later_windows"),
            train_test,
            reduce="ratio",
            fmt="f5",
            unit="share of test windows",
        ),
        Claim(
            "D-homologues",
            "dataset",
            "share of test genes with a homologue in the training split of the same RBP",
            "selection_overlaps",
            ("later_genes_with_homolog_in_train", "later_genes_of"),
            train_test,
            reduce="ratio",
            unit="share of test genes",
        ),
    ]


#: Every claim the audit makes, in the order the document makes them.
CLAIMS: tuple[Claim, ...] = tuple(
    _dataset() + _validation() + _probing() + _zero_shot() + _context()
)
