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


def test_figure_2_also_draws_each_embedding_against_onehot(tmp_path: Path) -> None:
    from src.figures.plot import plot_linear_probing

    tracked = Path(__file__).parents[1] / "figures"
    for source in tracked.glob("fig2_*.csv"):
        (tmp_path / source.name).write_bytes(source.read_bytes())
    plot_linear_probing(OmegaConf.create({"figures": {"dir": str(tmp_path), "dpi": 50}}))
    assert {p.name for p in tmp_path.glob("*.png")} == {
        "fig2_linear_probing.png",
        "fig2_linear_probing_vs_onehot.png",
    }
