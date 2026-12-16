from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from omegaconf import OmegaConf

from src.figures import DEFAULT_STAGES, FIGURES, STAGES, run_stage
from src.figures.check import _equal, _Report


def test_all_runs_collect_and_plot_but_not_check() -> None:
    """``check`` reads the storage root, so it is asked for by name, never by ``all``."""
    assert DEFAULT_STAGES == ("collect", "plot")
    assert set(DEFAULT_STAGES) < set(STAGES)
    assert "check" in STAGES


def test_an_unknown_stage_is_refused() -> None:
    cfg = OmegaConf.create({"figures": {"stage": "draw", "only": None}})
    with pytest.raises(ValueError, match="choose all or one of"):
        run_stage(cfg)


def test_an_unknown_figure_is_refused() -> None:
    cfg = OmegaConf.create({"figures": {"stage": "plot", "only": [9]}})
    with pytest.raises(ValueError, match="no figure"):
        run_stage(cfg)


def test_every_figure_has_a_function_in_every_stage() -> None:
    from importlib import import_module

    for stage in STAGES:
        module = import_module(f"src.figures.{stage}")
        for stem in FIGURES.values():
            assert callable(getattr(module, f"{stage}_{stem}"))


def test_equal_compares_numbers_and_counts_two_missing_values_as_equal() -> None:
    a = pd.Series([1.0, 2.0, np.nan, 4.0])
    b = pd.Series([1.0, 2.0, np.nan, 4.0 + 1e-9])
    assert list(_equal(a, b)) == [True, True, True, False]


def test_equal_compares_text_columns_as_text() -> None:
    a = pd.Series(["RNA-FM", "HydraRNA", None])
    b = pd.Series(["RNA-FM", "DNABERT-2", None])
    assert list(_equal(a, b)) == [True, False, True]


def test_the_report_flags_a_changed_value_and_counts_the_rest() -> None:
    report = _Report()
    merged = pd.DataFrame({"auroc": [0.5, 0.6], "auroc_src": [0.5, 0.7]})
    report.compare_merged("one table", merged, ["auroc"])
    assert report.values == 2
    assert report.failures and "auroc (1 of 2)" in report.failures[0]


def test_the_report_flags_rows_that_did_not_match() -> None:
    report = _Report()
    left = pd.DataFrame({"value": [1.0, 2.0]})
    report.compare("one table", left, left.head(1), ["value"])
    assert report.failures and "2 rows published, 1 matched" in report.failures[0]


def test_every_label_of_the_paper_has_its_fixed_colour() -> None:
    from src.analysis.style import label_color

    assert label_color("RNA-FM") == "#58A6A6"
    assert label_color("RiNALMo-mega") == "#439879"
    assert label_color("HydraRNA") == "#E3B352"
    assert label_color("DNABERT-2") == "#AD345F"
    assert label_color("one-hot") == "#A5A7AD"
    assert label_color("CORAL (released)") == "#526D91"
    with pytest.raises(KeyError):
        label_color("an unknown model")


def test_shade_mixes_towards_white_or_black_and_keeps_the_ends() -> None:
    from src.analysis.style import dark, light, shade

    assert shade("#808080", 0.0) == "#808080"
    assert shade("#808080", 1.0) == "#ffffff"
    assert shade("#808080", -1.0) == "#000000"
    assert shade("#000000", 0.5) == "#808080"
    base = "#58A6A6"
    assert sum(int(light(base)[i : i + 2], 16) for i in (1, 3, 5)) > sum(
        int(base[i : i + 2], 16) for i in (1, 3, 5)
    )
    assert sum(int(dark(base)[i : i + 2], 16) for i in (1, 3, 5)) < sum(
        int(base[i : i + 2], 16) for i in (1, 3, 5)
    )
    with pytest.raises(ValueError, match="must lie in"):
        shade(base, 1.5)


def test_the_paper_style_resets_and_applies_its_settings() -> None:
    import matplotlib as mpl

    from src.analysis.style import PAPER_STYLE, use_paper_style

    mpl.rcParams["lines.linestyle"] = "--"
    use_paper_style()
    assert mpl.rcParams["lines.linestyle"] == "-"
    assert mpl.rcParams["font.size"] == PAPER_STYLE["font.size"]
    assert not mpl.rcParams["axes.spines.top"]
    mpl.rcdefaults()


def test_figure_2_draws_one_violin_figure_per_metric_and_the_scatter(tmp_path: Path) -> None:
    from src.figures.plot import plot_linear_probing

    tracked = Path(__file__).parents[1] / "figures"
    for source in tracked.glob("fig2_*.csv"):
        (tmp_path / source.name).write_bytes(source.read_bytes())
    size = {"width": 3.25, "height": 2.2, "narrow_width": 1.6}
    plot_linear_probing(
        OmegaConf.create({"figures": {"dir": str(tmp_path), "dpi": 50, "size": size}})
    )
    assert {p.stem for p in tmp_path.glob("*.png")} == {
        "fig2a_linear_probing_auroc",
        "fig2a_linear_probing_macro_f1",
        "fig2a_linear_probing_mcc",
        "fig2b_linear_probing_vs_onehot",
    }
    auroc = pd.read_csv(tmp_path / "fig2a_linear_probing_auroc.csv")
    source = pd.read_csv(tracked / "fig2_linear_probing.csv")
    merged = auroc.merge(source, on=["rbp", "feature_set"])
    assert len(merged) == len(auroc) == len(source)
    assert np.allclose(merged.value, merged.auroc)
    summary = pd.read_csv(tracked / "fig2_linear_probing_summary.csv").set_index("feature_set")
    drawn_mean = auroc.groupby("feature_set").mean_over_rbps.first()
    assert np.allclose(drawn_mean, summary.loc[drawn_mean.index, "mean"])
    assert np.allclose(drawn_mean, auroc.groupby("feature_set").value.mean())
    mcc = pd.read_csv(tmp_path / "fig2a_linear_probing_mcc.csv")
    assert list(mcc.label.unique()) == [
        "RNA-FM",
        "RiNALMo-mega",
        "HydraRNA",
        "DNABERT-2",
        "one-hot",
    ]
    scatter = pd.read_csv(tmp_path / "fig2b_linear_probing_vs_onehot.csv")
    assert len(scatter) == 4 * source.rbp.nunique()
    assert "onehot" not in set(scatter.feature_set)


def test_threshold_metrics_match_a_hand_counted_confusion_matrix() -> None:
    from src.figures.collect import threshold_metrics

    labels = np.array([1, 1, 1, 0, 0, 0])
    scores = np.array([2.0, 1.0, -1.0, -2.0, -0.5, 0.5])  # tp 2, fn 1, tn 2, fp 1
    metrics = threshold_metrics(labels, scores, 0.0)
    assert (metrics["tp"], metrics["fn"], metrics["tn"], metrics["fp"]) == (2, 1, 2, 1)
    assert metrics["accuracy"] == pytest.approx(4 / 6)
    assert metrics["f1_pos"] == pytest.approx(2 * 2 / (2 * 2 + 1 + 1))
    assert metrics["macro_f1"] == pytest.approx(metrics["f1_pos"])  # symmetric here
    assert metrics["balanced_accuracy"] == pytest.approx(2 / 3)


def test_threshold_metrics_agree_with_sklearn_on_random_scores() -> None:
    from sklearn.metrics import accuracy_score, f1_score, matthews_corrcoef

    from src.figures.collect import threshold_metrics

    rng = np.random.default_rng(0)
    labels = rng.integers(0, 2, 500)
    scores = rng.normal(size=500) + labels
    metrics = threshold_metrics(labels, scores, 0.0)
    predicted = (scores > 0.0).astype(int)
    assert metrics["accuracy"] == pytest.approx(accuracy_score(labels, predicted))
    assert metrics["macro_f1"] == pytest.approx(f1_score(labels, predicted, average="macro"))
    assert metrics["mcc"] == pytest.approx(matthews_corrcoef(labels, predicted))


def test_the_thresholded_summary_has_one_row_per_feature_set_and_metric() -> None:
    from src.figures.collect import summarise_threshold_metrics

    tracked = Path(__file__).parents[1] / "figures" / "fig2_linear_probing_metrics.csv"
    per_rbp = pd.read_csv(tracked)
    summary = summarise_threshold_metrics(per_rbp)
    assert len(summary) == per_rbp.feature_set.nunique() * 8
    assert set(summary.n) == {per_rbp.rbp.nunique()}
    accuracy = summary[summary.metric == "accuracy"].set_index("feature_set")["mean"]
    assert accuracy["rna_fm_target"] > accuracy["onehot"] > accuracy["dnabert2_target"]


def test_figure_1_is_one_standalone_figure_per_metric_plus_the_released_checkpoint(
    tmp_path: Path,
) -> None:
    from src.figures.plot import plot_coral_validation

    tracked = Path(__file__).parents[1] / "figures"
    source = pd.read_csv(tracked / "fig1_coral_validation.csv")
    (tmp_path / "fig1_coral_validation.csv").write_bytes(
        (tracked / "fig1_coral_validation.csv").read_bytes()
    )
    cfg = OmegaConf.create(
        {
            "figures": {
                "dir": str(tmp_path),
                "dpi": 50,
                "size": {"width": 3.25, "height": 2.2, "narrow_width": 1.6},
            }
        }
    )
    plot_coral_validation(cfg)
    stems = {p.stem for p in tmp_path.glob("*.png")}
    assert stems == {
        "fig1a_coral_validation_accuracy",
        "fig1a_coral_validation_f1",
        "fig1a_coral_validation_mcc",
        "fig1b_released_coral_validation",
    }
    selected = source[source.is_selected & (source.split == "validation")]
    for stem in stems:
        drawn = pd.read_csv(tmp_path / f"{stem}.csv")
        merged = drawn.merge(selected, on=["model", "fold", "metric"], suffixes=("", "_src"))
        assert len(merged) == len(drawn)
        assert np.allclose(merged.value, merged.value_src)
    mcc = pd.read_csv(tmp_path / "fig1a_coral_validation_mcc.csv")
    assert list(mcc.model) == ["RNA-FM", "RiNALMo-mega", "HydraRNA", "DNABERT-2"]
    assert set(mcc.fold) == {"componentwise_splits_60_80/256"}
    released = pd.read_csv(tmp_path / "fig1b_released_coral_validation.csv")
    assert set(released.fold) == {"componentwise_splits_60_80/2161"}


def test_figure_3_splits_window_length_from_the_encoders_one_figure_per_metric(
    tmp_path: Path,
) -> None:
    from src.figures.plot import ZERO_SHOT_METRICS, plot_zero_shot_length

    tracked = Path(__file__).parents[1] / "figures"
    (tmp_path / "fig3_zero_shot_length.csv").write_bytes(
        (tracked / "fig3_zero_shot_length.csv").read_bytes()
    )
    cfg = OmegaConf.create(
        {
            "figures": {
                "dir": str(tmp_path),
                "dpi": 50,
                "size": {"width": 3.25, "height": 2.2, "narrow_width": 1.6},
                "zero_shot": {
                    "lengths": [101, 201, 401, 801, 1001],
                    "chance": {"auroc": 0.5, "mcc": 0.0},
                },
            }
        }
    )
    plot_zero_shot_length(cfg)
    assert {p.stem for p in tmp_path.glob("*.png")} == {
        f"fig3{part}_zero_shot_{experiment}_{metric}"
        for part, experiment in (("a", "length"), ("b", "encoders"))
        for metric in ZERO_SHOT_METRICS
    }
    source = pd.read_csv(tracked / "fig3_zero_shot_length.csv")
    source = source[source.group == "all"]
    for path in tmp_path.glob("fig3?_*.csv"):
        drawn = pd.read_csv(path)
        merged = drawn.merge(source, on=["run", "metric"], suffixes=("", "_src"))
        assert len(merged) == len(drawn) > 0
        for column in ("mean", "rbps_low", "rbps_high"):
            assert np.allclose(merged[column], merged[f"{column}_src"])
    length = pd.read_csv(tmp_path / "fig3a_zero_shot_length_auroc.csv")
    released = length[length.arm == "pretrained_dnabert2"]
    assert list(released.length) == [101, 201, 401, 801, 1001]
    encoders = pd.read_csv(tmp_path / "fig3b_zero_shot_encoders_auroc.csv")
    assert set(encoders.length) == {1001}
    assert encoders.source.str.startswith("P2").all()
    assert encoders.arm.iloc[-1] == "pretrained_dnabert2"
