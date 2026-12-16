"""Tests of the feature engine of P3 and P4 on synthetic inputs."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from omegaconf import OmegaConf

from appendix.failure_analysis import features as ft
from appendix.failure_analysis import features_combine as fc


def test_feature_codes() -> None:
    values = pd.Series([0.0, 0.1, 0.25, 0.3, 0.7, np.nan])
    codes, labels = ft.feature_codes(values, OmegaConf.create({"bins": [0.25, 0.6], "zero": True}))
    assert labels == ["0", "0-0.25", "0.25-0.6", ">0.6"]
    assert codes.tolist() == [0, 1, 1, 2, 3, -1]
    codes, labels = ft.feature_codes(values, OmegaConf.create({"bins": [0.25, 0.6]}))
    assert labels == ["<=0.25", "0.25-0.6", ">0.6"] and codes.tolist() == [0, 0, 0, 1, 2, -1]
    codes, labels = ft.feature_codes(pd.Series([True, False, None]), OmegaConf.create({}))
    assert labels == ["no", "yes"] and codes.tolist() == [1, 0, -1]
    codes, labels = ft.feature_codes(
        pd.Series(["pos", "x", "none"]), OmegaConf.create({"categories": ["none", "pos"]})
    )
    assert codes.tolist() == [1, -1, 0]


def test_continuous_stats() -> None:
    rng = np.random.default_rng(0)
    n = 400
    label = np.r_[np.ones(n // 2), np.zeros(n // 2)].astype(int)
    feature = rng.normal(size=n)
    margin = feature + rng.normal(scale=0.5, size=n)  # the feature drives the score in both classes
    prediction = (margin > 0).astype(int)
    out = ft.continuous_stats(feature, margin, label, prediction, 20)
    assert out["rho_pos"] > 0.7 and out["rho_neg"] > 0.7
    assert out["auc_tp_fn"] > 0.8 and out["auc_tn_fp"] < 0.2  # TP high, FP high
    assert out["label_auc"] == pytest.approx(0.5, abs=0.1)
    assert out["n_tp"] + out["n_fn"] == n // 2
    # too few sites in a group: NaN
    small = ft.continuous_stats(feature[:30], margin[:30], label[:30], prediction[:30], 20)
    assert np.isnan(small["auc_tp_fn"])
    # missing values are left out and counted
    feature[:10] = np.nan
    assert ft.continuous_stats(feature, margin, label, prediction, 20)["n_missing"] == 10


def test_pooled_strata_cancels_offsets() -> None:
    # two RBPs with very different TPR levels; the familiar stratum sits only in the high RBP
    rows = []
    for rbp, tpr_level in (("A", 0.9), ("B", 0.1)):
        for stratum, order, n in (("no", 0, 100), ("yes", 1, 20 if rbp == "A" else 0)):
            tp = round(tpr_level * n)
            rows.append(
                {
                    "run": "r",
                    "rbp": rbp,
                    "cell_line": "HepG2",
                    "feature": "f",
                    "stratum": stratum,
                    "order": order,
                    "n_pos": n,
                    "n_neg": n,
                    "tp": tp,
                    "fn": n - tp,
                    "tn": n - tp,
                    "fp": tp,
                    "auroc_raw": 0.6 if n else np.nan,
                }
            )
    strata = pd.DataFrame(rows)
    cfg = OmegaConf.create(
        {
            "baseline": {"confidence": 0.95},
            "features": {
                "seed": 1,
                "pooled_resamples": 200,
                "pooled_min_rbps": 1,
                "pooled_min_sites": 1,
            },
        }
    )
    out = fc.pooled_strata(strata, cfg).set_index("stratum")
    # pooled raw TPR of "yes" would be 0.9 against 0.5 for "no"; the within-experiment
    # difference is 0 (A: 0.9 vs 0.9)
    assert out.loc["yes", "delta_tpr"] == pytest.approx(0.0)
    assert out.loc["yes", "auroc"] == pytest.approx(0.6)
    assert out.loc["yes", "delta_auroc"] == pytest.approx(0.0)
    assert out.loc["no", "n_pos"] == 200 and out.loc["yes", "rbps"] == 1


def _strata_rows(n_rbps_yes: int, n_rbps: int = 12) -> pd.DataFrame:
    rows = []
    for k in range(n_rbps):
        for stratum, order, n in (("no", 0, 60), ("yes", 1, 30 if k < n_rbps_yes else 0)):
            rows.append(
                {
                    "run": "r",
                    "rbp": f"R{k}",
                    "cell_line": "HepG2",
                    "feature": "f",
                    "stratum": stratum,
                    "order": order,
                    "n_pos": n,
                    "n_neg": n,
                    "tp": n // 2 + (5 if stratum == "yes" and n else 0),
                    "fn": n - n // 2 - (5 if stratum == "yes" and n else 0),
                    "tn": n // 2,
                    "fp": n - n // 2,
                    "auroc_raw": (0.7 if stratum == "yes" else 0.5) if n else np.nan,
                }
            )
    return pd.DataFrame(rows)


def test_pooled_strata_minimums_and_p_values() -> None:
    cfg = OmegaConf.create(
        {
            "baseline": {"confidence": 0.95},
            "features": {
                "seed": 1,
                "pooled_resamples": 199,
                "pooled_min_rbps": 5,
                "pooled_min_sites": 20,
            },
        }
    )
    # the stratum in 2 RBPs only: no pooled metric, no p value (the RBP bootstrap would be
    # degenerate and return p = 0)
    sparse = fc.pooled_strata(_strata_rows(2), cfg).set_index("stratum")
    assert np.isnan(sparse.loc["yes", "auroc"]) and np.isnan(sparse.loc["yes", "delta_tpr"])
    assert np.isnan(sparse.loc["yes", "delta_auroc_p"])
    assert sparse.loc["no", "auroc"] == pytest.approx(0.5)
    # in 8 RBPs: defined; every replicate of the difference is positive, so p is the floor
    # 2 / (replicates + 1), never 0
    dense = fc.pooled_strata(_strata_rows(8), cfg).set_index("stratum")
    assert dense.loc["yes", "auroc"] == pytest.approx(0.7)
    assert dense.loc["yes", "delta_auroc"] == pytest.approx(0.2)
    assert dense.loc["yes", "delta_auroc_p"] == pytest.approx(2 / 200)
    assert dense.loc["yes", "delta_tpr"] > 0


def test_bootstrap_p() -> None:
    assert fc.bootstrap_p(np.full(99, 0.3)) == pytest.approx(2 / 100)
    assert fc.bootstrap_p(np.r_[np.full(50, -1.0), np.full(50, 1.0)]) == pytest.approx(1.0)
    assert np.isnan(fc.bootstrap_p(np.array([np.nan, np.nan])))


def test_cross_codes() -> None:
    first = (np.array([0, 1, -1, 1]), ["x", "y"])
    second = (np.array([1, 0, 0, -1]), ["p", "q", "r"])
    codes, labels = ft.cross_codes([first, second])
    assert labels == ["x | p", "x | q", "x | r", "y | p", "y | q", "y | r"]
    assert codes.tolist() == [1, 3, -1, -1]


def test_subset_keep_and_stats() -> None:
    label = np.array([0, 0, 0, 1, 1])
    above = OmegaConf.create({"label": 0, "above": 0})
    keep = ft.subset_keep(pd.Series([0.0, 2.0, np.nan, 5.0, 0.0]), label, above)
    assert keep.tolist() == [True, False, True, True, True]  # missing kept; positives kept
    below = OmegaConf.create({"label": 0, "below": 1000})
    keep = ft.subset_keep(pd.Series([100.0, 3000.0, 500.0, 1.0, 1.0]), label, below)
    assert keep.tolist() == [False, True, False, True, True]
    # negatives with high scores dropped: the kept AUROC rises, the counts follow
    rng = np.random.default_rng(0)
    margin = np.r_[rng.normal(1.0, 1.0, 50), rng.normal(0.0, 1.0, 40), rng.normal(3.0, 0.5, 10)]
    lab = np.r_[np.ones(50), np.zeros(50)].astype(int)
    drop = np.r_[np.zeros(90, bool), np.ones(10, bool)]
    out = ft.subset_stats(margin, lab, ~drop, 20)
    assert out["kept_neg"] == 40 and out["n_neg"] == 50 and out["kept_pos"] == 50
    assert out["auroc_kept"] > out["auroc_all"] and out["delta_auroc"] > 0
    assert out["u_all"] == pytest.approx(out["auroc_all"] * 50 * 50)
    assert np.isnan(ft.subset_stats(margin, lab, ~drop, 45)["auroc_kept"])  # 40 < 45 negatives


def test_write_report_tables(tmp_path) -> None:
    """The report puts runs side by side, merges runs with equal counts, marks only the reference
    stratum, escapes the ' | ' of crossed strata and says how many contrasts it leaves out."""
    runs = ["a_l1001", "b_l1001", "c_l1001"]
    strata = pd.DataFrame(
        {
            "run": np.repeat(runs, 2),
            "rbp": "R1",
            "cell_line": "HepG2",
            "feature": "region_by_x",
            "stratum": ["CDS | no", "intron | no"] * 3,
            "order": [0, 1] * 3,
            "n_pos": [10, 20, 10, 20, 11, 20],
            "n_neg": [12, 22, 12, 22, 12, 22],
        }
    )
    pooled = strata.drop(columns=["rbp", "cell_line"]).assign(
        reference="intron | no",
        rbps_both=7,
        auroc=0.6,
        auroc_low=0.55,
        auroc_high=0.65,
        delta_tpr=[0.1, np.nan] * 3,
        delta_tpr_q=[0.01, np.nan] * 3,
        delta_tnr=[-0.05, np.nan] * 3,
        delta_tnr_q=[0.5, np.nan] * 3,
    )
    summary = pd.DataFrame(
        {
            "run": runs * 2,
            "feature": "region_by_x",
            "stratum": "CDS | no",
            "metric": "tpr",
            "rbps": 12,
            "mean": 0.3,
            "rbps_low": 0.2,
            "rbps_high": 0.4,
            "delta_mean": [0.1, 0.2, 0.3, 0.05, 0.02, 0.01],
            "delta_rbps_low": 0.0,
            "delta_rbps_high": 0.5,
            "delta_q": 0.001,
        }
    )
    cfg = OmegaConf.create(
        {
            "baseline": {
                "fdr": 0.05,
                "confidence": 0.95,
                "min_rbps": 10,
                "strata": {"min_sites": 20, "min_genes": 1},
                "figures": {
                    "encoders": runs[:2],
                    "reference": runs[2:],
                    "lengths": [],
                    "labels": {"a_l1001": "A", "b_l1001": "B", "c_l1001": "C"},
                },
            },
            "features": {
                "pooled_min_sites": 20,
                "pooled_min_rbps": 5,
                "categorical": {"region_by_x": {}},
                "continuous": {},
                "subsets": {},
                "report": {"length_features": [], "top": 2, "min_effect": 0.02},
            },
        }
    )
    results = {
        "strata": strata,
        "summary": summary,
        "pooled": pooled,
        "continuous_summary": pd.DataFrame(),
    }
    text = fc.write_report(tmp_path, results, cfg).read_text()
    assert "| A = B | C |" in text  # equal counts share a column, C differs
    assert (
        "| region_by_x | CDS \\| no | +0.100* / -0.050 | +0.100* / -0.050 | +0.100* / -0.050 |"
        in text
    )
    assert text.count("| reference | reference | reference |") == 1  # only the reference stratum
    assert "6 contrasts with the reference stratum have BH q < 0.05" in text
    assert "the 2 largest in absolute size are listed" in text


def _row(run: str, rbp: str, stratum: str, order: int, n_pos: int, n_neg: int, auc: float) -> dict:
    tp = n_pos // 2
    tn = n_neg // 2
    return {
        "run": run,
        "rbp": rbp,
        "cell_line": "HepG2",
        "feature": "f",
        "stratum": stratum,
        "order": order,
        "n_pos": n_pos,
        "n_neg": n_neg,
        "tp": tp,
        "fn": n_pos - tp,
        "tn": tn,
        "fp": n_neg - tn,
        "auroc_raw": auc if n_pos and n_neg else np.nan,
    }


def test_pooled_strata_reference_per_run_and_within_experiment_delta() -> None:
    rows = []
    # r1: "no" is the largest stratum; r2 (a window-level feature at another length): "yes"
    for run, n_yes in (("r1", 20), ("r2", 100)):
        rows += [
            _row(run, "A", "no", 0, 20, 20, 0.8),
            _row(run, "A", "yes", 1, n_yes, n_yes, 0.8),
            _row(run, "B", "no", 0, 20, 20, 0.4),
            _row(run, "B", "yes", 1, 0, 0, np.nan),
        ]
    cfg = OmegaConf.create(
        {
            "baseline": {"confidence": 0.95},
            "features": {
                "seed": 1,
                "pooled_resamples": 50,
                "pooled_min_rbps": 1,
                "pooled_min_sites": 1,
            },
        }
    )
    out = fc.pooled_strata(pd.DataFrame(rows), cfg)
    r1 = out[out["run"] == "r1"].set_index("stratum")
    r2 = out[out["run"] == "r2"].set_index("stratum")
    assert (r1["reference"] == "no").all() and (r2["reference"] == "yes").all()
    # "yes" lies in A only and ranks there as well as "no": the within-experiment difference
    # is 0, while the pooled "no" mixes A (0.8) and B (0.4)
    assert r1.loc["no", "auroc"] == pytest.approx(0.6)
    assert r1.loc["yes", "delta_auroc"] == pytest.approx(0.0)
    assert r2.loc["no", "delta_auroc"] == pytest.approx(0.0)  # B has no reference there


def test_pooled_strata_minimum_counts_paired_sites() -> None:
    cfg = OmegaConf.create(
        {
            "baseline": {"confidence": 0.95},
            "features": {
                "seed": 1,
                "pooled_resamples": 50,
                "pooled_min_rbps": 1,
                "pooled_min_sites": 20,
            },
        }
    )
    rows = [
        _row("r", "A", "no", 0, 50, 50, 0.5),
        _row("r", "B", "no", 0, 50, 50, 0.5),
        # A's 15 positives of "yes" have no negative there: no pair, so only B's 10 count
        _row("r", "A", "yes", 1, 15, 0, np.nan),
        _row("r", "B", "yes", 1, 10, 25, 0.7),
    ]
    out = fc.pooled_strata(pd.DataFrame(rows), cfg).set_index("stratum")
    assert out.loc["yes", "n_pos"] == 25 and out.loc["yes", "n_neg"] == 25
    assert np.isnan(out.loc["yes", "auroc"]) and np.isnan(out.loc["yes", "delta_auroc"])
    # the TPR contrast is defined in both RBPs (25 positives): (15 * (7/15 - 0.5) + 0) / 25
    assert out.loc["yes", "delta_tpr"] == pytest.approx(-0.02)
