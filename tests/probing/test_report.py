"""Tests of step 5 (weighted AUROC, gene bootstrap, t-intervals, Holm, Fisher z, partial
Spearman, variance decomposition, contrasts, report).

CPU only, without real data: probes are written as small synthetic result folders.
"""

from __future__ import annotations

import json

import matplotlib
import numpy as np
import pandas as pd
import pytest
from scipy import stats
from sklearn.metrics import roc_auc_score

from src.probing import report as R

matplotlib.use("Agg")


def test_weighted_auroc_matches_sklearn_with_ties():
    rng = np.random.default_rng(0)
    scores = rng.integers(0, 5, 200).astype(float)  # many ties
    labels = rng.integers(0, 2, 200)
    weights = rng.integers(0, 4, (3, 200)).astype(float)
    got = R.weighted_auroc(scores, labels, weights)
    for b in range(3):
        assert got[b] == pytest.approx(roc_auc_score(labels, scores, sample_weight=weights[b]))
    assert float(R.weighted_auroc(scores, labels, np.ones(200))) == pytest.approx(
        roc_auc_score(labels, scores)
    )


def test_weighted_auroc_nan_without_a_class():
    out = R.weighted_auroc(np.array([0.1, 0.2]), np.array([1, 0]), np.array([[1.0, 0.0]]))
    assert np.isnan(out).all()


def test_gene_counts_draw_as_many_genes_as_there_are():
    counts = R.gene_counts(np.arange(7), 50, np.random.default_rng(1))
    assert counts.shape == (50, 7)
    assert (counts.sum(axis=1) == 7).all()


def predictions(n_genes=40, per_gene=6, signal=1.0, seed=0, shared=0.1):
    rng = np.random.default_rng(seed)
    n = n_genes * per_gene
    labels = np.tile([0, 1], n // 2)
    return pd.DataFrame(
        {
            "site_id": [f"s{i}" for i in range(n)],
            "gene_id": np.repeat([f"g{i}" for i in range(n_genes)], per_gene),
            "label": labels,
            "score": labels * signal + rng.normal(size=n),
            "shares_train_sequence": rng.random(n) < shared,
        }
    )


def test_rbp_bootstrap_points_and_paired_draws():
    strong, weak = predictions(signal=2.0), predictions(signal=0.2, seed=1)
    weak["site_id"] = strong["site_id"]
    table, draws = R.rbp_bootstrap({"a": strong, "b": weak}, 200, 3)
    a = table.set_index("feature_set").loc["a"]
    assert a["auroc"] == pytest.approx(roc_auc_score(strong["label"], strong["score"]))
    assert a["ci_low"] < a["auroc"] < a["ci_high"]
    clean = ~strong["shares_train_sequence"]
    assert a["auroc_clean"] == pytest.approx(
        roc_auc_score(strong["label"][clean], strong["score"][clean])
    )
    assert a["removed_windows"] == int((~clean).sum())
    assert (draws["a"]["full"] > draws["b"]["full"]).mean() > 0.95
    # the same draws for both feature sets: same seed gives the same table again
    again, _ = R.rbp_bootstrap({"a": strong, "b": weak}, 200, 3)
    pd.testing.assert_frame_equal(table, again)


def test_rbp_bootstrap_refuses_different_rows():
    a, b = predictions(), predictions()
    b["site_id"] = b["site_id"][::-1].to_numpy()
    with pytest.raises(ValueError, match="differ"):
        R.rbp_bootstrap({"a": a, "b": b}, 10, 0)


def test_t_interval():
    out = R.t_interval([0.6, 0.7, 0.8])
    assert out["mean"] == pytest.approx(0.7) and out["n"] == 3
    half = 4.302652729911275 * 0.1 / np.sqrt(3)  # t(0.975, 2)
    assert out["t_low"] == pytest.approx(0.7 - half) and out["t_high"] == pytest.approx(0.7 + half)


def test_holm():
    adjusted = R.holm([0.01, 0.04, 0.03, np.nan])
    assert adjusted[:3].tolist() == pytest.approx([0.03, 0.06, 0.06])
    assert np.isnan(adjusted[3])


def test_fisher_interval_brackets_rho_and_stays_in_range():
    out = R.fisher_interval(0.6, 63)
    half = 1.96 * np.sqrt(1.06 / 60)
    assert out["ci_low"] == pytest.approx(np.tanh(np.arctanh(0.6) - half))
    assert out["ci_high"] == pytest.approx(np.tanh(np.arctanh(0.6) + half))
    assert out["ci_low"] < 0.6 < out["ci_high"]
    # symmetric around 0 and never outside (-1, 1), however strong the correlation
    zero = R.fisher_interval(0.0, 63)
    assert zero["ci_low"] == pytest.approx(-zero["ci_high"])
    strong = R.fisher_interval(0.99, 10)
    assert -1 < strong["ci_low"] < strong["ci_high"] < 1
    # a wider interval with fewer pairs
    assert R.fisher_interval(0.6, 20)["ci_high"] > out["ci_high"]


def test_rank_residuals_removes_the_controls():
    rng = np.random.default_rng(0)
    control = rng.normal(size=40)
    frame = pd.DataFrame(
        {
            "control": control,
            "follows": control * 3 + 1,  # a monotone function of the control: nothing is left
            "free": rng.normal(size=40),
            "name": [f"r{i}" for i in range(40)],  # dropped, not numeric
        }
    )
    residuals = R.rank_residuals(frame, ["control"])
    assert list(residuals.columns) == ["control", "follows", "free"]
    assert residuals["control"].abs().max() == pytest.approx(0.0, abs=1e-9)
    assert residuals["follows"].abs().max() == pytest.approx(0.0, abs=1e-9)
    assert residuals["free"].abs().max() > 1
    # residuals of a least-squares fit: mean 0 and uncorrelated with the control's ranks
    assert residuals["free"].mean() == pytest.approx(0.0, abs=1e-9)
    assert np.corrcoef(residuals["free"], frame["control"].rank())[0, 1] == pytest.approx(
        0.0, abs=1e-9
    )


def test_partial_spearman_matches_spearman_without_controls():
    rng = np.random.default_rng(1)
    frame = pd.DataFrame({"x": rng.normal(size=30), "y": rng.normal(size=30)})
    frame["y"] += 0.8 * frame["x"]
    residuals = R.rank_residuals(frame, [])
    out = R.partial_spearman(residuals["x"], residuals["y"], 0)
    expected = stats.spearmanr(frame["x"], frame["y"])
    assert out["rho"] == pytest.approx(expected.statistic)
    assert out["p"] == pytest.approx(expected.pvalue, rel=1e-6)
    assert out["df"] == 28


def test_partial_spearman_drops_a_correlation_that_is_only_the_control():
    rng = np.random.default_rng(2)
    control = rng.normal(size=80)
    frame = pd.DataFrame(
        {
            "control": control,
            "x": control + 0.2 * rng.normal(size=80),
            "y": control + 0.2 * rng.normal(size=80),
        }
    )
    residuals = R.rank_residuals(frame, ["control"])
    out = R.partial_spearman(residuals["x"], residuals["y"], 1)
    assert stats.spearmanr(frame["x"], frame["y"]).statistic > 0.9
    assert abs(out["rho"]) < 0.3 and out["p"] > 0.05
    assert out["df"] == 77


def test_variance_decomposition_splits_the_total():
    rng = np.random.default_rng(3)
    rows, columns = 63, 10
    row_effect = rng.normal(0, 1.0, (rows, 1))
    column_effect = rng.normal(0, 0.3, (1, columns))
    table = pd.DataFrame(
        5 + row_effect + column_effect + rng.normal(0, 0.05, (rows, columns)),
        index=[f"rbp{i}" for i in range(rows)],
        columns=[f"fs{j}" for j in range(columns)],
    )
    out = R.variance_decomposition(table).set_index("source")
    assert list(out.index) == ["rbp", "feature_set", "residual", "total"]
    assert out.loc[["rbp", "feature_set", "residual"], "sum_sq"].sum() == pytest.approx(
        out.loc["total", "sum_sq"]
    )
    assert out.loc[["rbp", "feature_set", "residual"], "share"].sum() == pytest.approx(1.0)
    assert out.loc["rbp", "df"] == 62 and out.loc["feature_set", "df"] == 9
    assert out.loc["residual", "df"] == 558 and out.loc["total", "df"] == 629
    assert out.loc["rbp", "share"] > out.loc["feature_set", "share"] > out.loc["residual", "share"]
    assert out.loc["rbp", "mean_sq"] == pytest.approx(out.loc["rbp", "sum_sq"] / 62)
    # an additive table without noise is explained by the two factors alone
    exact = pd.DataFrame(row_effect + column_effect)
    assert R.variance_decomposition(exact).set_index("source").loc["residual", "share"] == (
        pytest.approx(0.0, abs=1e-12)
    )


def test_variance_decomposition_refuses_missing_values():
    table = pd.DataFrame({"a": [1.0, 2.0], "b": [3.0, np.nan]})
    with pytest.raises(ValueError, match="missing"):
        R.variance_decomposition(table)


def test_contrast_list_counts():
    sets = [f"{m}_{v}" for m in R.MODELS for v in ("target", "mean")] + ["onehot", "kmer4"]
    families = pd.Series([c["family"] for c in R.contrast_list(sets)]).value_counts()
    assert families["mean - target"] == 4
    assert families["embedding - one-hot"] == 8 and families["embedding - 4-mer"] == 8
    assert families.filter(like="exploratory").sum() == 12


def write_probe(root, rbp, fs, frame, test_auroc):
    folder = root / rbp / fs
    folder.mkdir(parents=True)
    fit = {"n_iter": 10, "converged": True, "warnings": [], "seconds": 1.0}
    metrics = {
        "dim": 4,
        "n": {"train": 10, "val": 10, "test": len(frame)},
        "C": 0.01,
        "C_exponent": -2,
        "C_extended": False,
        "C_at_limit": False,
        "refit": None,
        "converged": True,
        "selected_fit": fit,
        "fits": 8,
        "train_auroc": 0.8,
        "val_auroc": 0.75,
        "test_auroc": test_auroc,
        "seconds": {"total": 5.0},
    }
    (folder / "metrics.json").write_text(json.dumps(metrics))
    frame.to_parquet(folder / "predictions.parquet", index=False)


def test_summarise_end_to_end(tmp_path):
    results, summary = tmp_path / "results", tmp_path / "summary"
    sets = ["dnabert2_target", "dnabert2_mean", "onehot", "kmer4"]
    rbps = ["R1", "R2", "R3"]
    for r, rbp in enumerate(rbps):
        base = predictions(seed=10 * r)
        for k, fs in enumerate(sets):
            frame = base.assign(
                score=base["label"] * (0.5 + k * 0.3)
                + np.random.default_rng(r * 7 + k).normal(size=len(base))
            )
            write_probe(results, rbp, fs, frame, roc_auc_score(frame["label"], frame["score"]))
    info = R.summarise(results, summary, rbps, sets, {"resamples": 50, "seed": 42, "level": 0.95})
    assert info["probes_finished"] == 12 and not info["missing"]
    contrasts = pd.read_csv(summary / "contrasts.csv")
    assert len(contrasts) == 1 + 2 + 2  # mean-target, 2 vs one-hot, 2 vs 4-mer
    assert {"holm_p", "wilcoxon_p", "rbps_ci_favours_a"} <= set(contrasts.columns)
    for name in ("auroc_by_feature_set", "auroc_heatmap", "contrasts", "leakage"):
        assert (summary / "figures" / f"{name}.png").stat().st_size > 0
    report = (summary / "report.md").read_text()
    assert "Leakage sensitivity" in report and "DNABERT-2 target" in report


def test_summarise_refuses_a_mismatch_with_metrics(tmp_path):
    results = tmp_path / "results"
    frame = predictions()
    write_probe(results, "R1", "onehot", frame, 0.123)
    with pytest.raises(ValueError, match="differs"):
        R.summarise(
            results, tmp_path / "s", ["R1"], ["onehot"], {"resamples": 10, "seed": 0, "level": 0.95}
        )


def test_rbp_seed_depends_on_the_name_only():
    assert R.rbp_seed(42, "QKI") == R.rbp_seed(42, "QKI")
    assert R.rbp_seed(42, "QKI") != R.rbp_seed(42, "PTBP1")


def test_summarise_two_result_folders_and_subsets(tmp_path):
    first, second, summary = tmp_path / "a", tmp_path / "b", tmp_path / "s"
    sets = ["dnabert2_target", "dnabert2_mean", "onehot"]
    for r, (rbp, root) in enumerate([("R1", first), ("R2", first), ("R3", second), ("R4", second)]):
        base = predictions(seed=r)
        for k, fs in enumerate(sets):
            frame = base.assign(
                score=base["label"] * (0.4 + 0.3 * k)
                + np.random.default_rng(10 * r + k).normal(size=len(base))
            )
            write_probe(root, rbp, fs, frame, roc_auc_score(frame["label"], frame["score"]))
    info = R.summarise(
        [first, second],
        summary,
        ["R1", "R2", "R3", "R4"],
        sets,
        {"resamples": 30, "seed": 42, "level": 0.95},
        subsets={"first": ["R1", "R2"], "second": ["R3", "R4"]},
        title="Test",
    )
    assert info["probes_finished"] == 12
    by_subset = pd.read_csv(summary / "contrasts_by_subset.csv")
    assert set(by_subset["subset"]) == {"first", "second"}
    assert "Within each set of RBPs" in (summary / "report.md").read_text()
    # an RBP's CI does not depend on which RBPs are summarised with it
    alone = tmp_path / "alone"
    R.summarise([first], alone, ["R1"], sets, {"resamples": 30, "seed": 42, "level": 0.95})
    both = pd.read_csv(summary / "auroc_per_rbp.csv").query("rbp == 'R1'").reset_index(drop=True)
    single = pd.read_csv(alone / "auroc_per_rbp.csv").reset_index(drop=True)
    assert np.allclose(both["ci_low"], single["ci_low"])
