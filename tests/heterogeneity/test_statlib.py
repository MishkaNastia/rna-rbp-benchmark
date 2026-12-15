"""The resampling helpers of the heterogeneity analysis, on synthetic data.

Every test builds its own frame of RBPs; none of them reads a result file or a checkpoint.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from src.heterogeneity import statlib

CI = (2.5, 97.5)


def rng(seed: int = 20261213) -> np.random.Generator:
    return np.random.default_rng(seed)


def frame(n: int = 40, noise: float = 0.0, seed: int = 0) -> pd.DataFrame:
    """``n`` RBPs whose AUROC rises with ``feature``, plus optional noise."""
    generator = np.random.default_rng(seed)
    feature = np.linspace(0.0, 1.0, n)
    auroc = 0.4 + 0.2 * feature + noise * generator.normal(size=n)
    return pd.DataFrame({"rbp": [f"RBP{i}" for i in range(n)], "feature": feature, "auroc": auroc})


def test_spearman_needs_enough_finite_pairs() -> None:
    x = np.array([1.0, 2.0, 3.0, np.nan, np.nan])
    y = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
    assert np.isnan(statlib.spearman(x, y, min_units=5)[0])
    assert statlib.spearman(x, y, min_units=5)[1] == 3
    assert statlib.spearman(x, y, min_units=3) == (1.0, 3)


def test_spearman_is_nan_without_variance() -> None:
    constant = np.ones(10)
    assert np.isnan(statlib.spearman(constant, np.arange(10.0), min_units=5)[0])


def test_spearman_rbp_recovers_a_monotone_association() -> None:
    result = statlib.spearman_rbp(
        frame(),
        "feature",
        outcome="auroc",
        n_boot=200,
        n_perm=200,
        rng=rng(),
        min_units=8,
        ci_percentiles=CI,
    )
    assert result["n_rbps"] == 40
    assert result["rho"] == pytest.approx(1.0)
    assert result["ci_low"] <= result["rho"] <= result["ci_high"] + 1e-12
    assert result["p_perm"] == pytest.approx(1 / 201)
    # A perfectly monotone relation cannot depend on any single RBP.
    assert result["loo_min"] == pytest.approx(1.0)
    assert result["loo_max"] == pytest.approx(1.0)


def test_spearman_rbp_finds_nothing_in_noise() -> None:
    noise = pd.DataFrame(
        {
            "feature": np.random.default_rng(1).normal(size=60),
            "auroc": np.random.default_rng(2).normal(size=60),
        }
    )
    result = statlib.spearman_rbp(
        noise,
        "feature",
        outcome="auroc",
        n_boot=500,
        n_perm=500,
        rng=rng(),
        min_units=8,
        ci_percentiles=CI,
    )
    assert abs(result["rho"]) < 0.3
    assert result["p_perm"] > 0.05
    assert result["ci_low"] < 0 < result["ci_high"]


def test_spearman_rbp_below_the_minimum_returns_only_the_count() -> None:
    result = statlib.spearman_rbp(
        frame(n=6),
        "feature",
        outcome="auroc",
        n_boot=10,
        n_perm=10,
        rng=rng(),
        min_units=8,
        ci_percentiles=CI,
    )
    assert result["n_rbps"] == 6
    assert np.isnan(result["rho"]) and np.isnan(result["p_perm"])


def test_spearman_rbp_is_reproducible_from_the_seed() -> None:
    kwargs = {
        "outcome": "auroc",
        "n_boot": 200,
        "n_perm": 200,
        "min_units": 8,
        "ci_percentiles": CI,
    }
    d = frame(noise=0.05, seed=3)
    first = statlib.spearman_rbp(d, "feature", rng=rng(), **kwargs)
    second = statlib.spearman_rbp(d, "feature", rng=rng(), **kwargs)
    assert first == second
    other = statlib.spearman_rbp(d, "feature", rng=rng(7), **kwargs)
    assert other["rho"] == first["rho"]  # the point estimate does not resample
    assert (other["ci_low"], other["p_perm"]) != (first["ci_low"], first["p_perm"])


def test_bh_keeps_the_order_and_bounds_the_q_values() -> None:
    p = [0.001, 0.01, 0.2, 0.5]
    q = statlib.bh(p)
    assert np.all(np.diff(q) >= 0)
    assert np.all(q >= np.asarray(p) - 1e-12)
    assert np.all(q <= 1)
    assert q[-1] == pytest.approx(0.5)


def test_bh_excludes_nan_from_the_family() -> None:
    q = statlib.bh([0.01, np.nan, 0.02])
    assert np.isnan(q[1])
    # Two tested hypotheses, not three: the smallest q is 0.01 * 2 / 1.
    assert q[0] == pytest.approx(0.02)
    assert np.all(np.isnan(statlib.bh([np.nan, np.nan])))


def test_group_permutation_separates_groups() -> None:
    d = pd.DataFrame(
        {
            "family": ["A"] * 10 + ["B"] * 10,
            "auroc": [0.40] * 10 + [0.60] * 10,
        }
    )
    result = statlib.group_permutation(
        d, "family", outcome="auroc", n_perm=200, rng=rng(), min_group=3, min_total=10
    )
    assert result is not None
    assert result["k_groups"] == 2
    assert result["n_rbps"] == 20
    assert result["eta_squared"] == pytest.approx(1.0)
    assert result["p_perm"] < 0.05
    assert list(result["groups"]["group"]) == ["A", "B"]


def test_group_permutation_pools_small_groups() -> None:
    d = pd.DataFrame(
        {
            "family": ["A"] * 8 + ["B"] * 8 + ["C", "D"],
            "auroc": np.linspace(0.4, 0.6, 18),
        }
    )
    result = statlib.group_permutation(
        d, "family", outcome="auroc", n_perm=50, rng=rng(), min_group=3, min_total=10
    )
    assert result is not None
    assert set(result["groups"]["group"]) == {"A", "B", "other_small"}


def test_group_permutation_needs_two_groups_and_enough_rbps() -> None:
    one_group = pd.DataFrame({"family": ["A"] * 20, "auroc": np.linspace(0.4, 0.6, 20)})
    assert (
        statlib.group_permutation(
            one_group, "family", outcome="auroc", n_perm=10, rng=rng(), min_group=3, min_total=10
        )
        is None
    )
    too_few = pd.DataFrame({"family": ["A"] * 4 + ["B"] * 4, "auroc": np.linspace(0.4, 0.6, 8)})
    assert (
        statlib.group_permutation(
            too_few, "family", outcome="auroc", n_perm=10, rng=rng(), min_group=3, min_total=10
        )
        is None
    )


def test_boot_mean_diff_paired_detects_a_constant_shift() -> None:
    a = np.linspace(0.45, 0.65, 30)
    result = statlib.boot_mean_diff(
        a, a - 0.05, n_boot=400, rng=rng(), min_units=3, ci_percentiles=CI, paired=True
    )
    assert result is not None
    assert result["n"] == 30
    assert result["diff"] == pytest.approx(0.05)
    # Every difference has the same sign, so no sign flip reaches the observed mean.
    assert result["p"] == pytest.approx(1 / 401)
    assert result["ci_low"] == pytest.approx(0.05)
    assert result["ci_high"] == pytest.approx(0.05)


def test_boot_mean_diff_paired_drops_incomplete_units() -> None:
    a = np.array([0.5, 0.6, 0.7, np.nan])
    b = np.array([0.4, 0.5, 0.6, 0.3])
    result = statlib.boot_mean_diff(
        a, b, n_boot=100, rng=rng(), min_units=3, ci_percentiles=CI, paired=True
    )
    assert result is not None and result["n"] == 3
    assert (
        statlib.boot_mean_diff(
            a[:2], b[:2], n_boot=100, rng=rng(), min_units=3, ci_percentiles=CI, paired=True
        )
        is None
    )


def test_boot_mean_diff_unpaired_reports_both_group_sizes() -> None:
    high = np.full(20, 0.6)
    low = np.full(25, 0.5)
    result = statlib.boot_mean_diff(
        high, low, n_boot=300, rng=rng(), min_units=3, ci_percentiles=CI
    )
    assert result is not None
    assert (result["n"], result["n_a"], result["n_b"]) == (45, 20, 25)
    assert result["diff"] == pytest.approx(0.1)
    assert result["p"] < 0.05


def test_boot_mean_diff_unpaired_finds_nothing_between_equal_groups() -> None:
    values = np.linspace(0.4, 0.6, 40)
    result = statlib.boot_mean_diff(
        values[::2], values[1::2], n_boot=400, rng=rng(), min_units=3, ci_percentiles=CI
    )
    assert result is not None
    assert result["p"] > 0.05
    assert result["ci_low"] < 0 < result["ci_high"]


def test_partial_spearman_removes_a_shared_cause() -> None:
    """A variable that only tracks the confounder has no partial association left."""
    generator = np.random.default_rng(11)
    confounder = np.linspace(0.0, 1.0, 60)
    d = pd.DataFrame(
        {
            "confounder": confounder,
            "feature": confounder + 0.01 * generator.normal(size=60),
            "auroc": 0.4 + 0.2 * confounder + 0.01 * generator.normal(size=60),
        }
    )
    marginal = statlib.spearman(d["feature"].to_numpy(), d["auroc"].to_numpy(), min_units=5)[0]
    assert marginal > 0.9
    result = statlib.partial_spearman(
        d,
        "feature",
        "auroc",
        ["confounder"],
        n_boot=100,
        rng=rng(),
        min_units=12,
        ci_percentiles=CI,
    )
    assert result is not None
    assert result["n_rbps"] == 60
    assert result["controls"] == "confounder"
    assert abs(result["rho_partial"]) < 0.4
    assert result["ci_low"] < result["rho_partial"] < result["ci_high"]


def test_partial_spearman_keeps_an_independent_association() -> None:
    generator = np.random.default_rng(12)
    d = pd.DataFrame(
        {
            "confounder": generator.normal(size=60),
            "feature": np.linspace(0.0, 1.0, 60),
            "auroc": np.linspace(0.4, 0.6, 60),
        }
    )
    result = statlib.partial_spearman(
        d,
        "feature",
        "auroc",
        ["confounder"],
        n_boot=100,
        rng=rng(),
        min_units=12,
        ci_percentiles=CI,
    )
    assert result is not None
    assert result["rho_partial"] > 0.9


def test_partial_spearman_below_the_minimum_returns_none() -> None:
    d = pd.DataFrame(
        {"feature": np.arange(8.0), "auroc": np.arange(8.0), "confounder": np.arange(8.0)}
    )
    assert (
        statlib.partial_spearman(
            d,
            "feature",
            "auroc",
            ["confounder"],
            n_boot=10,
            rng=rng(),
            min_units=12,
            ci_percentiles=CI,
        )
        is None
    )
