"""The tertile-contrast helper and the two binning helpers, on synthetic data."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from appendix.heterogeneity.confounding import tertile
from appendix.heterogeneity.confounding_prespecified import rank_tertile
from appendix.heterogeneity.contrasts import tertile_contrast

CI = (2.5, 97.5)
LABELS = ("low", "mid", "high")


def rbps(n: int = 30, slope: float = 0.2) -> pd.DataFrame:
    """``n`` RBPs whose AUROC rises with ``feature``, with the size columns a contrast needs."""
    feature = np.linspace(0.0, 1.0, n)
    return pd.DataFrame(
        {
            "rbp": [f"RBP{i}" for i in range(n)],
            "feature": feature,
            "auroc": 0.5 + slope * (feature - 0.5),
            "n_sites": np.full(n, 100),
            "n_pos": np.full(n, 50),
            "n_genes": np.full(n, 20),
        }
    )


def contrast(frame: pd.DataFrame, **overrides: object) -> dict[str, object] | None:
    settings: dict[str, object] = {
        "n_boot": 400,
        "rng": np.random.default_rng(20261213),
        "min_units": 3,
        "ci_percentiles": CI,
        "bins": 3,
        "labels": LABELS,
        "min_rbps": 15,
        "min_values": 4,
    }
    settings.update(overrides)
    return tertile_contrast(frame, "feature", **settings)


def test_tertile_contrast_reports_both_tertiles_and_the_difference() -> None:
    result = contrast(rbps())
    assert result is not None
    assert result["feature"] == "feature"
    assert result["n_rbps_low"] == result["n_rbps_high"] == 10
    assert result["baseline_auroc_low_tertile"] < result["comparison_auroc_high_tertile"]
    assert result["delta_auroc_high_minus_low"] == pytest.approx(
        result["comparison_auroc_high_tertile"] - result["baseline_auroc_low_tertile"]
    )
    assert result["ci_low"] < result["delta_auroc_high_minus_low"] < result["ci_high"]
    assert result["p_perm"] < 0.05
    # Sizes are summed over the RBPs of each tertile.
    assert result["n_sites_low"] == result["n_sites_high"] == 1000
    assert result["n_pos_low"] == result["n_genes_low"] * 2.5
    assert result["tertile_cut_low"] < result["tertile_cut_high"]


def test_tertile_contrast_finds_no_difference_without_a_slope() -> None:
    result = contrast(rbps(slope=0.0))
    assert result is not None
    assert result["delta_auroc_high_minus_low"] == pytest.approx(0.0)
    assert result["p_perm"] > 0.05


def test_tertile_contrast_skips_variables_it_cannot_bin() -> None:
    assert contrast(rbps(n=10)) is None  # fewer RBPs than min_rbps
    few_values = rbps()
    few_values["feature"] = [0.0, 1.0] * 15  # two distinct values, below min_values
    assert contrast(few_values) is None
    constant = rbps()
    constant["feature"] = 1.0
    assert contrast(constant) is None


def test_tertile_contrast_ignores_rows_missing_the_variable_or_the_outcome() -> None:
    d = rbps()
    d.loc[:5, "feature"] = np.nan
    d.loc[6:8, "auroc"] = np.nan
    result = contrast(d)
    assert result is not None
    assert result["n_rbps_low"] + result["n_rbps_high"] < len(d)


def test_tertile_bins_are_equal_sized_and_ordered() -> None:
    values = pd.Series(np.linspace(0.0, 1.0, 30))
    binned = tertile(values, LABELS, 3)
    assert list(binned.value_counts(sort=False)) == [10, 10, 10]
    assert binned.iloc[0] == "low" and binned.iloc[-1] == "high"


def test_tertile_returns_all_missing_when_it_cannot_cut() -> None:
    assert tertile(pd.Series([np.nan] * 5), LABELS, 3).isna().all()
    # A single repeated value gives fewer bin edges than labels.
    assert tertile(pd.Series([1.0] * 30), LABELS, 3).isna().all()


def test_rank_tertile_splits_ties_evenly() -> None:
    """Ranking first keeps the bins equal where two thirds of the values are identical.

    The plain cut cannot place two of its three edges at all here and gives up, which is the
    reason the pre-specified contrasts bin the ranks instead.
    """
    values = pd.Series([0.0] * 20 + list(np.linspace(0.1, 1.0, 10)))
    assert list(rank_tertile(values, LABELS, 3).value_counts(sort=False)) == [10, 10, 10]
    assert tertile(values, LABELS, 3).isna().all()
