"""Statistical helpers and the probing stage (`src.analysis.statistics`)."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from omegaconf import DictConfig
from sklearn.metrics import roc_auc_score

from src.analysis.statistics import (
    STAGES,
    context,
    music,
    probing,
    run_stage,
    testing,
    variability,
    zero_shot,
)
from src.config import load_config

# ---------------------------------------------------------------------------------------
# testing.py
# ---------------------------------------------------------------------------------------


def test_describe_reports_spread_and_interval() -> None:
    table = testing.describe([0.1, 0.2, 0.3, 0.4, 0.5])
    assert table["n"] == 5
    assert table["mean"] == pytest.approx(0.3)
    assert table["median"] == pytest.approx(0.3)
    assert table["iqr"] == pytest.approx(0.2)
    assert table["t_low"] < table["mean"] < table["t_high"]


def test_describe_ignores_missing_values() -> None:
    assert testing.describe([1.0, np.nan, 3.0])["n"] == 2


@pytest.mark.filterwarnings("ignore:Precision loss occurred:RuntimeWarning")
def test_exact_permutation_counts_every_sign_vector() -> None:
    # Three positive differences: only the all-positive and all-negative flips reach a mean of
    # the observed size, so the exact two-sided p is 2 / 2**3.
    out = testing.paired_tests([0.1, 0.1, 0.1], exact_max=20)
    assert out["permutation_exact"] is True
    assert out["permutation_draws"] == 8
    assert out["permutation_p"] == pytest.approx(0.25)
    assert out["sign_p"] == pytest.approx(0.25)


def test_monte_carlo_permutation_agrees_with_the_exact_test() -> None:
    rng = np.random.default_rng(0)
    d = rng.normal(0.3, 1.0, size=16)
    exact = testing.paired_tests(d, exact_max=16)["permutation_p"]
    carlo = testing.paired_tests(d, permutations=40_000, exact_max=8, seed=1)
    assert carlo["permutation_exact"] is False
    assert carlo["permutation_p"] == pytest.approx(exact, abs=0.01)


def test_paired_tests_without_a_difference_are_undefined() -> None:
    out = testing.paired_tests([0.0, 0.0, 0.0])
    assert np.isnan(out["permutation_p"]) and np.isnan(out["wilcoxon_p"])
    assert out["n_zero"] == 3


def test_effect_sizes_scale_with_the_difference() -> None:
    small = testing.effect_sizes([0.01, 0.02, 0.01, 0.02], resamples=2000, seed=0)
    large = testing.effect_sizes([0.10, 0.20, 0.10, 0.20], resamples=2000, seed=0)
    # d_z is the mean over the spread, so scaling every difference by ten leaves it alone.
    assert small["cohen_dz"] == pytest.approx(large["cohen_dz"])
    assert large["mean"] == pytest.approx(10 * small["mean"])
    assert small["rank_biserial"] == pytest.approx(1.0)
    assert testing.effect_sizes([-0.1, -0.2, -0.3])["rank_biserial"] == pytest.approx(-1.0)


def test_bootstrap_interval_brackets_the_mean() -> None:
    rng = np.random.default_rng(3)
    values = rng.normal(0.5, 0.05, size=40)
    out = testing.bootstrap_mean(values, resamples=4000, seed=2)
    assert out["boot_low"] < values.mean() < out["boot_high"]


def test_two_level_interval_is_wider_than_the_unit_level_one() -> None:
    rng = np.random.default_rng(4)
    centres = rng.normal(0.03, 0.01, size=30)
    draws = [c + rng.normal(0.0, 0.05, size=200) for c in centres]
    unit = testing.bootstrap_mean(centres, resamples=4000, seed=5)
    both = testing.two_level_bootstrap(draws, resamples=4000, seed=5)
    assert both["units"] == 30
    assert both["two_level_high"] - both["two_level_low"] > unit["boot_high"] - unit["boot_low"]


def test_tost_separates_a_small_effect_from_an_unknown_one() -> None:
    rng = np.random.default_rng(6)
    tight = testing.tost(rng.normal(0.0, 0.002, size=60), margin=0.01)
    loose = testing.tost(rng.normal(0.0, 0.05, size=6), margin=0.01)
    assert tight["equivalent"] is True and tight["tost_p"] < 0.05
    assert loose["equivalent"] is False  # a null that only reflects a small sample


def test_concentration_tells_a_broad_effect_from_a_driven_one() -> None:
    broad = testing.concentration([0.03] * 20)
    driven = testing.concentration([0.6] + [0.0] * 19)
    assert broad["units_for_share"] == 10 and broad["share_top1"] == pytest.approx(0.05)
    assert driven["units_for_share"] == 1 and driven["share_top1"] == pytest.approx(1.0)
    assert driven["units_improved"] == 1
    assert np.isnan(testing.concentration([-0.1, 0.1])["share_top1"])  # total not positive


def test_concentration_reports_the_leave_one_out_range() -> None:
    out = testing.concentration([0.0, 0.0, 0.3])
    assert out["loo_mean_max"] == pytest.approx(0.15)
    assert out["loo_mean_min"] == pytest.approx(0.0)


def test_holm_corrects_inside_a_family_only() -> None:
    frame = pd.DataFrame(
        {"family": ["A", "A", "B"], "p": [0.01, 0.04, 0.01]},
    )
    out = testing.holm_within(frame, "family", "p")
    assert out.holm_p.tolist() == pytest.approx([0.02, 0.04, 0.01])


# ---------------------------------------------------------------------------------------
# The probing stage
# ---------------------------------------------------------------------------------------


def test_run_stage_rejects_an_unknown_stage() -> None:
    cfg = load_config("statistics", ["statistics.stage=nonsense"])
    with pytest.raises(ValueError, match="choose all or one of"):
        run_stage(cfg)
    assert {"probing", "zero_shot", "context", "music", "variability"} <= set(STAGES)


def _probe_tree(root: Path, rbps: list[str], feature_sets: dict[str, float]) -> None:
    """A minimal probe results tree: one folder per RBP and feature set, as step 4 writes it."""
    rng = np.random.default_rng(11)
    summary = []
    for rbp in rbps:
        genes = np.repeat([f"{rbp}_g{i}" for i in range(12)], 10)
        labels = np.tile([0, 1], len(genes) // 2)
        for feature_set, strength in feature_sets.items():
            score = labels * strength + rng.normal(0.0, 1.0, size=len(labels))
            frame = pd.DataFrame(
                {
                    "site_id": [f"{rbp}_{i}" for i in range(len(labels))],
                    "gene_id": genes,
                    "label": labels,
                    "score": score,
                    "train_distance": 10_000,
                    "same_site_as_train": False,
                    "shares_train_sequence": np.arange(len(labels)) < 5,
                }
            )
            folder = root / "results" / rbp / feature_set
            folder.mkdir(parents=True)
            frame.to_parquet(folder / "predictions.parquet", index=False)
            (folder / "metrics.json").write_text(
                pd.Series(
                    {
                        "rbp": rbp,
                        "feature_set": feature_set,
                        "dim": 4,
                        "n": {"train": 100, "val": 20, "test": len(labels)},
                        "positives": {"test": int(labels.sum())},
                        "C": 0.1,
                        "C_exponent": -1,
                        "C_extended": False,
                        "C_at_limit": False,
                        "refit": None,
                        "converged": True,
                        "selected_fit": {"n_iter": 10, "converged": True},
                        "fits": 8,
                        "train_auroc": 0.7,
                        "val_auroc": 0.7,
                        "test_auroc": 0.7,
                        "seconds": {"total": 1.0},
                    }
                ).to_json()
            )
            # The published values the stage checks itself against, computed here straight
            # from the frame with sklearn rather than through the stage's own resampling.
            keep = ~frame.shares_train_sequence.to_numpy()
            summary.append(
                {
                    "rbp": rbp,
                    "feature_set": feature_set,
                    "subset": "first 15",
                    "auroc": roc_auc_score(labels, score),
                    "auroc_clean": roc_auc_score(labels[keep], score[keep]),
                    "test_windows": len(labels),
                    "test_genes": len(set(genes)),
                }
            )
    pd.DataFrame(summary).to_csv(root / "summary" / probing.PER_RBP_FILE, index=False)


@pytest.fixture
def probe_root(tmp_path: Path) -> Path:
    """A three-RBP, two-feature-set probe tree and its published per-RBP table."""
    (tmp_path / "summary").mkdir()
    _probe_tree(tmp_path, ["AUH", "QKI", "SF3B4"], {"rna_fm_target": 0.6, "onehot": 0.3})
    return tmp_path


#: The one contrast the synthetic tree supports, in Hydra's override syntax.
ONE_CONTRAST = (
    "statistics.probing.contrasts="
    "[{family: embedding vs one-hot, role: confirmatory, a: rna_fm_target, b: onehot}]"
)


def _config(root: Path, out: Path) -> DictConfig:
    """The task config pointed at a synthetic tree, with the slow settings turned down."""
    return load_config(
        "statistics",
        [
            f"statistics.dir={out}",
            f"statistics.figure_dir={out}/figures",
            f"statistics.cache_dir={out}/cache",
            f"statistics.probing.results_dirs=[{root}/results]",
            f"statistics.probing.summary_dir={root}/summary",
            "statistics.probing.feature_sets=[rna_fm_target,onehot]",
            "statistics.probing.sensitivity=[rna_fm_target]",
            ONE_CONTRAST,
            "statistics.bootstrap.resamples=200",
            "statistics.bootstrap.gene_resamples=50",
            "statistics.permutations=1000",
        ],
    )


def test_probing_stage_writes_its_tables(probe_root: Path, tmp_path: Path) -> None:
    out = tmp_path / "out"
    probing.run(_config(probe_root, out))
    names = [
        "probing_checks",
        "probing_descriptives",
        "probing_contrasts",
        "probing_per_rbp",
        "probing_consistency",
        "probing_sensitivity",
    ]
    tables = {name: pd.read_csv(out / f"{name}.csv") for name in names}

    assert tables["probing_checks"].passed.all()
    assert set(tables["probing_descriptives"].feature_set) == {"rna_fm_target", "onehot"}
    contrasts = tables["probing_contrasts"]
    assert len(contrasts) == 1
    row = contrasts.iloc[0]
    # The synthetic scores give rna_fm_target the stronger signal; 120 windows per RBP leave
    # enough noise that one of the three can still come out the other way.
    assert row["mean"] > 0 and row["n_positive"] >= 2
    assert row["unit"] == "RBP (paired, same test windows)"
    assert row["two_level_low"] < row["mean"] < row["two_level_high"]
    assert row["holm_p"] == pytest.approx(row["permutation_p"])  # one test in the family
    assert len(tables["probing_per_rbp"]) == 3
    assert set(tables["probing_sensitivity"].variant) >= {"all 63 RBPs", "leakage-controlled"}


def test_probing_stage_reuses_its_cache(probe_root: Path, tmp_path: Path) -> None:
    out = tmp_path / "out"
    cfg = _config(probe_root, out)
    probing.run(cfg)
    first = pd.read_csv(out / "probing_contrasts.csv")
    # Deleting the predictions proves the second run read the cache, not the parquet files.
    for path in probe_root.rglob("predictions.parquet"):
        path.unlink()
    probing.run(cfg)
    pd.testing.assert_frame_equal(first, pd.read_csv(out / "probing_contrasts.csv"))


def test_unit_trend_fits_inside_each_unit() -> None:
    # Two units: the first gains 0.01 per doubling, the second is flat.
    lengths = [100, 200, 400, 800]
    values = np.array([[0.40, 0.41, 0.42, 0.43], [0.50, 0.50, 0.50, 0.50]])
    out = testing.unit_trend(values, lengths)
    assert out["slope"][0] == pytest.approx(0.01)
    assert out["slope"][1] == pytest.approx(0.0)
    assert out["spearman"][0] == pytest.approx(1.0)
    assert np.isnan(out["spearman"][1])  # flat: no rank correlation to report


def test_unit_trend_rejects_a_mismatched_ladder() -> None:
    with pytest.raises(ValueError, match="does not match"):
        testing.unit_trend(np.zeros((2, 3)), [1, 2, 4, 8])


# ---------------------------------------------------------------------------------------
# The zero-shot stage
# ---------------------------------------------------------------------------------------

ZERO_SHOT_RUNS = (
    "pretrained_dnabert2_l101",
    "pretrained_dnabert2_l201",
    "pretrained_dnabert2_l401",
    "pretrained_dnabert2_l801",
    "pretrained_dnabert2_l1001",
    "frozen_dnabert2_l1001",
    "frozen_rna_fm_l1001",
    "frozen_rinalmo_l1001",
)
ZERO_SHOT_METRICS = ("auroc", "auprc", "macro_f1")


@pytest.fixture
def baseline_root(tmp_path: Path) -> Path:
    """A synthetic P2 baseline folder: metrics.csv, intervals.csv and one replicates.npz."""
    rng = np.random.default_rng(7)
    root = tmp_path / "baseline"
    (root / "rbps").mkdir(parents=True)
    rbps = ["AUH", "QKI", "SF3B4", "TIA1"]
    cells = {"AUH": ["HepG2", "K562"], "QKI": ["HepG2"], "SF3B4": ["K562"], "TIA1": ["HepG2"]}
    # AUROC rises with the window; macro_f1 falls, as in the real ladder.
    centre = dict(zip(ZERO_SHOT_RUNS, [0.46, 0.47, 0.48, 0.49, 0.50, 0.50, 0.47, 0.47]))
    metrics, intervals = [], []
    for rbp in rbps:
        values = np.zeros((len(ZERO_SHOT_RUNS), len(cells[rbp]), len(ZERO_SHOT_METRICS), 40))
        for i, run in enumerate(ZERO_SHOT_RUNS):
            for j, cell in enumerate(cells[rbp]):
                row = {"run": run, "rbp": rbp, "cell_line": cell, "n_sites": 8000, "n_genes": 800}
                for k, metric in enumerate(ZERO_SHOT_METRICS):
                    base = centre[run] if metric != "macro_f1" else 1.0 - centre[run]
                    truth = base + rng.normal(0.0, 0.01)
                    row[metric] = truth
                    values[i, j, k] = truth + rng.normal(0.0, 0.005, size=40)
                    intervals.append(
                        {
                            "run": run,
                            "rbp": rbp,
                            "cell_line": cell,
                            "metric": metric,
                            "estimate": truth,
                            "low": truth - 0.01,
                            "high": truth + 0.01,
                            "null": 0.5,
                        }
                    )
                metrics.append(row)
        (root / "rbps" / rbp).mkdir(parents=True, exist_ok=True)
        np.savez_compressed(
            root / "rbps" / rbp / "replicates.npz",
            values=values.astype(np.float32),
            runs=np.array(ZERO_SHOT_RUNS),
            cell_lines=np.array(cells[rbp]),
            metrics=np.array(ZERO_SHOT_METRICS),
        )
    pd.DataFrame(metrics).to_csv(root / "metrics.csv", index=False)
    pd.DataFrame(intervals).to_csv(root / "intervals.csv", index=False)
    return root


def test_zero_shot_stage_writes_its_tables(baseline_root: Path, tmp_path: Path) -> None:
    out = tmp_path / "out"
    cfg = load_config(
        "statistics",
        [
            f"statistics.dir={out}",
            f"statistics.cache_dir={out}/cache",
            f"statistics.zero_shot.baseline_dir={baseline_root}",
            "statistics.bootstrap.resamples=200",
            "statistics.permutations=1000",
        ],
    )
    zero_shot.run(cfg)
    checks = pd.read_csv(out / "zero_shot_checks.csv")
    assert checks.passed.all()

    descriptives = pd.read_csv(out / "zero_shot_descriptives.csv")
    assert len(descriptives) == len(ZERO_SHOT_RUNS) * len(ZERO_SHOT_METRICS)
    assert (descriptives.n == 4).all()  # the unit is the RBP, not the 7 experiments
    assert descriptives.experiments.sum() > 0

    chance = pd.read_csv(out / "zero_shot_vs_chance.csv")
    assert set(chance.metric) == {"auroc", "auprc"}  # macro_f1 has no 0.5 null
    assert (chance[chance.run == "pretrained_dnabert2_l101"]["mean"] < 0).all()

    contrasts = pd.read_csv(out / "zero_shot_contrasts.csv")
    ladder = contrasts[
        (contrasts.metric == "auroc")
        & (contrasts.a == "pretrained_dnabert2_l1001")
        & (contrasts.b == "pretrained_dnabert2_l101")
    ]
    assert ladder["mean"].iloc[0] == pytest.approx(0.04, abs=0.02)
    # Only comparisons that hold the training data fixed are declared.
    assert contrasts.held_fixed.str.contains("training=").all()

    trend = pd.read_csv(out / "zero_shot_length_trend.csv")
    auroc_slope = trend[(trend.metric == "auroc") & (trend.statistic == "slope per doubling")]
    f1_slope = trend[(trend.metric == "macro_f1") & (trend.statistic == "slope per doubling")]
    assert auroc_slope["mean"].iloc[0] > 0 > f1_slope["mean"].iloc[0]


# ---------------------------------------------------------------------------------------
# The sequence-context stage
# ---------------------------------------------------------------------------------------


def _context_experiment(folder: Path, arms: dict[str, float], pairs: list[str]) -> None:
    """One comparison's results folder: metrics.csv, differences.csv and strata.csv."""
    rng = np.random.default_rng(13)
    rbps = [f"RBP{i:02d}" for i in range(98)]
    metrics, differences, strata = [], [], []
    for rbp in rbps:
        for cell in ("HepG2", "K562"):
            for arm, centre in arms.items():
                metrics.append(
                    {
                        "cell_line": cell,
                        "rbp": rbp,
                        "subset": "all",
                        "source": arm,
                        "sites": 1000,
                        "auroc": centre + rng.normal(0, 0.02),
                        "within_gene_auroc": centre + rng.normal(0, 0.02),
                    }
                )
            for pair in pairs:
                a, b = (part.strip() for part in pair.split(" - "))
                for subset in ("all", "centred"):
                    for metric in ("auroc", "within_gene_auroc"):
                        delta = arms[a] - arms[b] + rng.normal(0, 0.02)
                        differences.append(
                            {
                                "cell_line": cell,
                                "rbp": rbp,
                                "subset": subset,
                                "pair": pair,
                                "metric": metric,
                                "difference": delta,
                                "ci_low": delta - 0.03,
                                "ci_high": delta + 0.03,
                            }
                        )
                strata.append(
                    {
                        "cell_line": cell,
                        "rbp": rbp,
                        "stratum": "region",
                        "value": "CDS",
                        "sites": 50,
                        "kind": "difference",
                        "name": pair,
                        "auroc": arms[a] - arms[b] + rng.normal(0, 0.02),
                    }
                )
    folder.mkdir(parents=True)
    pd.DataFrame(metrics).to_csv(folder / "metrics.csv", index=False)
    pd.DataFrame(differences).to_csv(folder / "differences.csv", index=False)
    pd.DataFrame(strata).to_csv(folder / "strata.csv", index=False)


def _ladder_table(path: Path) -> None:
    """A probe-ladder table in the shape of the audit's PER_RBP_RESULTS.csv."""
    rows = []
    gains = {"context_5": 0.0, "context_10": 0.05, "context_50": 0.09, "context_500": 0.11}
    gains["context_all"] = gains["context_500"]
    rng = np.random.default_rng(17)
    for dataset, base in (("eCLIP_HepG2", 0.64), ("iCLIP", 0.71)):
        for i in range(10):
            for condition, gain in gains.items():
                rows.append(
                    {
                        "thread": "T6 rbpkit probe suite (collaborator C)",
                        "encoder": "RiNaLMoModelGiga",
                        "metric": "auroc",
                        "eval_dataset": dataset,
                        "condition": condition,
                        "rbp": f"{dataset}_RBP{i}",
                        "value": base + gain + rng.normal(0, 0.005),
                    }
                )
    pd.DataFrame(rows).to_csv(path, index=False)


@pytest.fixture
def context_root(tmp_path: Path) -> Path:
    """Two synthetic context experiments and a synthetic probe ladder."""
    _context_experiment(
        tmp_path / "rna_fm",
        {"window": 0.47, "context": 0.47},  # a true null
        ["context - window"],
    )
    _context_experiment(
        tmp_path / "hydra",
        {"window_201": 0.45, "context_1001": 0.48},  # a true gain
        ["context_1001 - window_201"],
    )
    _ladder_table(tmp_path / "ladder.csv")
    return tmp_path


def _context_experiments(root: Path) -> str:
    """The two synthetic experiments as one Hydra override.

    ``no_effect``, not ``null``: Hydra reads a key of ``null`` as the YAML null. ``++``
    replaces the whole mapping, because the config's own experiments are not wanted here.
    """
    one = "contrasts: [{pair: context - window, role: confirmatory, question: q}]"
    two = "contrasts: [{pair: context_1001 - window_201, role: confirmatory, question: q}]"
    return (
        "++statistics.context.experiments="
        f"{{no_effect: {{dir: {root}/rna_fm, encoder: RNA-FM, sites: all, {one}}}, "
        f"real_gain: {{dir: {root}/hydra, encoder: HydraRNA, sites: subset, {two}}}}}"
    )


@pytest.mark.filterwarnings("ignore:Precision loss occurred:RuntimeWarning")
def test_context_stage_separates_a_null_from_a_gain(context_root: Path, tmp_path: Path) -> None:
    out = tmp_path / "out"
    cfg = load_config(
        "statistics",
        [
            f"statistics.dir={out}",
            f"statistics.cache_dir={out}/cache",
            _context_experiments(context_root),
            "statistics.context.strata.pairs=[context - window,context_1001 - window_201]",
            f"statistics.context.probe_ladder.table={context_root}/ladder.csv",
            "statistics.bootstrap.resamples=200",
            "statistics.permutations=1000",
        ],
    )
    context.run(cfg)
    assert pd.read_csv(out / "context_checks.csv").passed.all()

    contrasts = pd.read_csv(out / "context_contrasts.csv")
    primary = contrasts[(contrasts.metric == "auroc") & (contrasts.subset == "all")]
    null_row = primary[primary.experiment == "no_effect"].iloc[0]
    gain_row = primary[primary.experiment == "real_gain"].iloc[0]
    # The point of the stage: a null is called equivalent, a gain is not.
    assert null_row["equivalent"] and null_row["practically_small"]
    assert not gain_row["equivalent"]
    assert gain_row["mean"] == pytest.approx(0.03, abs=0.01)
    # Families never span two experiments, so Holm never corrects one against the other.
    assert contrasts.groupby("family").experiment.nunique().eq(1).all()
    assert (contrasts.comparable_with.str.contains("only")).all()

    ladder = pd.read_csv(out / "context_ladder.csv")
    assert set(ladder.group) == {"eCLIP_HepG2", "iCLIP", "pooled (two protocols)"}
    saturation = ladder[ladder.contrast == "context_all - context_500"]
    assert saturation["equivalent"].all()  # the ladder saturates
    trend = pd.read_csv(out / "context_ladder_trend.csv")
    assert (trend[trend.statistic == "rank correlation"]["mean"] > 0.9).all()
    assert not pd.read_csv(out / "context_strata.csv").empty


# ---------------------------------------------------------------------------------------
# The MuSIC stage
# ---------------------------------------------------------------------------------------

#: experiment id -> its true AUROC. The protein channel does nothing; the readout matters.
MUSIC_RUNS = {
    "joint63_centre (201nt, centre readout)": 0.76,
    "joint63_finetune (201nt, gpool readout)": 0.68,
    "joint63_centre_20k (201nt, centre, 20k/class)": 0.78,
}
#: feature set -> its true AUROC, around MuSIC's 0.76.
MUSIC_PROBES = {
    "rna_fm_target": 0.79,
    "rinalmo_mega_target": 0.785,
    "hydra_rna_target": 0.78,
    "dnabert2_target": 0.74,
    "onehot": 0.75,
}


@pytest.fixture
def music_root(tmp_path: Path) -> Path:
    """An audit-shaped MuSIC table and a probe table over the same 12 RBPs.

    Four of the twelve are scored on three windows more than the probes, so the stage's
    window-count check has something to report.
    """
    rng = np.random.default_rng(23)
    rbps = [f"RBP{i:02d}" for i in range(12)]
    windows = {rbp: 8000 + 100 * i for i, rbp in enumerate(rbps)}
    rows = []
    for experiment, centre in MUSIC_RUNS.items():
        on_test = "20k" not in experiment
        splits = ("test(heldout)", "val") if on_test else ("val",)
        for condition in ("real protein embeddings", "protein embeddings permuted between RBPs"):
            for split in splits:
                for metric in ("auroc", "auprc"):
                    for i, rbp in enumerate(rbps):
                        rows.append(
                            {
                                "thread": "T5 MuSIC (collaborator B)",
                                "experiment_id": experiment,
                                "condition": condition,
                                "eval_split": split,
                                "metric": metric,
                                "rbp": rbp,
                                "value": centre + rng.normal(0.0, 0.004),
                                "n_sites": windows[rbp] + (3 if i >= 8 else 0),
                            }
                        )
    pd.DataFrame(rows).to_csv(tmp_path / "audit.csv", index=False)
    probes = [
        {
            "rbp": rbp,
            "feature_set": feature_set,
            "auroc": value + rng.normal(0.0, 0.01),
            "test_windows": windows[rbp],
        }
        for rbp in rbps
        for feature_set, value in MUSIC_PROBES.items()
    ]
    pd.DataFrame(probes).to_csv(tmp_path / probing.PER_RBP_FILE, index=False)
    return tmp_path


def test_music_stage_separates_the_protein_control_from_the_readout(
    music_root: Path, tmp_path: Path
) -> None:
    out = tmp_path / "out"
    cfg = load_config(
        "statistics",
        [
            f"statistics.dir={out}",
            f"statistics.cache_dir={out}/cache",
            f"statistics.music.table={music_root}/audit.csv",
            f"statistics.music.probing_table={music_root}/{probing.PER_RBP_FILE}",
            "statistics.music.expect.rbps=12",
            "statistics.music.expect.matching_windows=8",
            "statistics.bootstrap.resamples=200",
            "statistics.permutations=1000",
        ],
    )
    music.run(cfg)
    assert pd.read_csv(out / "music_checks.csv").passed.all()

    descriptives = pd.read_csv(out / "music_descriptives.csv")
    assert set(descriptives[descriptives.split == "test(heldout)"].run) == {"centre", "gpool"}
    validation_only = descriptives[descriptives.run == "centre_20k"]
    assert not validation_only.empty and not validation_only.scored_on_test.any()
    assert validation_only.comparable_with.str.contains("validation only").all()

    contrasts = pd.read_csv(out / "music_contrasts.csv")
    control = contrasts[
        (contrasts.family == "permuted-protein control | auroc")
        & contrasts.comparison.str.startswith("MuSIC, centre readout")
    ].iloc[0]
    # Real minus permuted protein is a claim of no effect, so it is tested for equivalence.
    assert control["equivalent"] and control["practically_small"]
    readout = contrasts[contrasts.family == "readout | auroc"].iloc[0]
    assert readout["mean"] == pytest.approx(0.08, abs=0.015)
    assert not readout["equivalent"] and readout["n_positive"] == 12

    versus = pd.read_csv(out / "music_versus_probes.csv")
    assert set(versus.subset) == {"all 12 RBPs", "equal window counts"}
    assert (versus[versus.subset == "equal window counts"].n == 8).all()
    full = versus[versus.subset == "all 12 RBPs"].set_index("feature_set")
    assert full.loc["rna_fm_target", "mean"] < 0 < full.loc["dnabert2_target", "mean"]
    assert full.protocols_differ.str.contains("fitted jointly").all()
    # Holm corrects inside one family, so the sensitivity subset never corrects the primary one.
    assert versus.groupby("family").subset.nunique().eq(1).all()


# ---------------------------------------------------------------------------------------
# The variability stage
# ---------------------------------------------------------------------------------------

#: The arm given a large within-RBP noise and almost no real spread between RBPs.
NOISY_ARM = "frozen_rna_fm_l1001"

#: The probe feature sets of the variability fixture, and their offset from the one-hot level.
VARIABILITY_PROBES = (("rna_fm_target", 0.03), ("onehot", 0.0), ("dnabert2_target", -0.01))


@pytest.fixture
def variability_root(tmp_path: Path) -> Path:
    """A baseline whose RBPs are all assayed twice, plus a probe table and a published tau."""
    rng = np.random.default_rng(29)
    root = tmp_path / "baseline"
    (root / "rbps").mkdir(parents=True)
    rbps = [f"RBP{i}" for i in range(8)]
    cells = ["HepG2", "K562"]
    # One difficulty per RBP, shared by every arm and by both cell lines, so the arms agree
    # about which RBPs are hard and the two cell lines nearly replicate each other.
    difficulty = dict(zip(rbps, np.linspace(-0.06, 0.06, len(rbps)), strict=True))
    metrics, heterogeneity = [], []
    for rbp in rbps:
        values = np.zeros((len(ZERO_SHOT_RUNS), len(cells), len(ZERO_SHOT_METRICS), 40))
        for i, run in enumerate(ZERO_SHOT_RUNS):
            spread = difficulty[rbp] * (0.05 if run == NOISY_ARM else 1.0)
            within = 0.05 if run == NOISY_ARM else 0.002
            for j, cell in enumerate(cells):
                truth = 0.5 + spread + rng.normal(0.0, 0.01)
                row = {"run": run, "rbp": rbp, "cell_line": cell, "n_sites": 8000, "n_genes": 800}
                for k, metric in enumerate(ZERO_SHOT_METRICS):
                    row[metric] = truth
                    values[i, j, k] = truth + rng.normal(0.0, within, size=40)
                metrics.append(row)
        (root / "rbps" / rbp).mkdir()
        np.savez_compressed(
            root / "rbps" / rbp / "replicates.npz",
            values=values.astype(np.float32),
            runs=np.array(ZERO_SHOT_RUNS),
            cell_lines=np.array(cells),
            metrics=np.array(ZERO_SHOT_METRICS),
        )
    for run in ZERO_SHOT_RUNS:
        for metric in ZERO_SHOT_METRICS:
            heterogeneity.append({"run": run, "metric": metric, "tau": 0.03, "i2": 0.9, "q": 500.0})
    pd.DataFrame(metrics).to_csv(root / "metrics.csv", index=False)
    pd.DataFrame(heterogeneity).to_csv(root / "heterogeneity.csv", index=False)
    # The probes' published table. No cached draws, so the within-RBP SD falls back to the
    # interval's half-width over 1.96, the path a fresh checkout takes.
    (tmp_path / "summary").mkdir()
    probes = [
        {
            "rbp": rbp,
            "feature_set": feature_set,
            "auroc": 0.75 + difficulty[rbp] + shift,
            "ci_low": 0.75 + difficulty[rbp] + shift - 0.02,
            "ci_high": 0.75 + difficulty[rbp] + shift + 0.02,
        }
        for rbp in rbps
        for feature_set, shift in VARIABILITY_PROBES
    ]
    pd.DataFrame(probes).to_csv(tmp_path / "summary" / probing.PER_RBP_FILE, index=False)
    return tmp_path


@pytest.mark.filterwarnings("ignore:divide by zero encountered in arctanh:RuntimeWarning")
def test_variability_stage_separates_real_spread_from_sampling_noise(
    variability_root: Path, tmp_path: Path
) -> None:
    out = tmp_path / "out"
    cfg = load_config(
        "statistics",
        [
            f"statistics.dir={out}",
            f"statistics.cache_dir={out}/cache",
            f"statistics.zero_shot.baseline_dir={variability_root}/baseline",
            f"statistics.probing.summary_dir={variability_root}/summary",
            "statistics.variability.extremes=3",
            "statistics.bootstrap.resamples=200",
        ],
    )
    variability.run(cfg)

    between = pd.read_csv(out / "variability_between_rbp.csv").set_index("arm")
    assert len(between) == len(ZERO_SHOT_RUNS) + len(VARIABILITY_PROBES)
    assert between.between_share.between(0.0, 1.0).all()
    # The noisy arm's spread is all sampling noise; the others' is almost all real.
    assert between.loc[NOISY_ARM, "between_share"] == 0.0
    assert between.loc["pretrained_dnabert2_l101", "between_share"] > 0.9
    assert between.loc["onehot", "between_share"] > 0.9
    assert between.loc["pretrained_dnabert2_l101", "published_i2"] == pytest.approx(0.9)
    assert np.isnan(between.loc["onehot", "published_i2"])  # the probes have no published tau

    cells = pd.read_csv(out / "variability_cell_lines.csv")
    assert len(cells) == len(ZERO_SHOT_RUNS)
    assert (cells.rbps_in_both == 8).all()
    # Every arm with a real spread between RBPs replicates its ranking in the other cell line;
    # the noisy arm, whose spread is sampling noise, does not.
    assert (cells[cells.run != NOISY_ARM].spearman > 0.5).all()
    assert cells[cells.run == NOISY_ARM].spearman.iloc[0] < 0.5
    assert (cells.ci_low <= cells.spearman).all()

    agreement = pd.read_csv(out / "variability_rank_agreement.csv").set_index("group")
    assert set(agreement.index) == {
        "CORAL window-length arms",
        "frozen-encoder arms (fold 256)",
        "probe feature sets",
    }
    # Every probe feature set orders these RBPs identically, which is what W = 1 means.
    assert agreement.loc["probe feature sets", "kendall_w"] == pytest.approx(1.0)
    assert agreement.loc["probe feature sets", "pairwise_spearman_min"] == pytest.approx(1.0)

    extremes = pd.read_csv(out / "variability_extremes.csv")
    assert len(extremes) == 6 and (extremes.rbps_total == 8).all()
    lowest = extremes[extremes.end == "lowest"].mean_over_arms
    highest = extremes[extremes.end == "highest"].mean_over_arms
    assert lowest.max() < highest.min()
