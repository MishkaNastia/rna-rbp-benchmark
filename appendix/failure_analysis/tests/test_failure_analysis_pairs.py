"""P5 (stages 8 and 10): pair kernels, models, combine helpers and one RBP end to end."""

from __future__ import annotations

import json
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from omegaconf import OmegaConf
from scipy import stats
from sklearn import metrics as skm
from sklearn.linear_model import LogisticRegression

from appendix.failure_analysis import pair_models as pm
from appendix.failure_analysis import pairs as pr
from appendix.failure_analysis import pairs_combine as pc
from appendix.failure_analysis.tests.test_failure_analysis_baseline import make_cfg, root  # noqa: F401  (fixture)

# ---------------------------------------------------------------------------------------------
# Kernels
# ---------------------------------------------------------------------------------------------


def test_within_cell_pairs_weights_each_positive_once() -> None:
    cell = np.array([0, 0, 0, 1, 1, 1, 1, 2])
    label = np.array([1, 0, 0, 1, 1, 0, 0, 1])  # cell 2: a positive without a negative
    pos, neg, w = pr.within_cell_pairs(cell, label)
    assert len(pos) == 2 + 4
    assert (cell[pos] == cell[neg]).all() and (label[pos] == 1).all() and (label[neg] == 0).all()
    per_positive = pd.Series(w).groupby(pos).sum()
    assert np.allclose(per_positive, 1.0) and 7 not in per_positive.index


def test_pair_correct_ties_half() -> None:
    margin = np.array([2.0, 1.0, 1.0, 3.0])
    out = pr.pair_correct(margin, np.array([0, 1, 1]), np.array([1, 2, 3]))
    assert out.tolist() == [1.0, 0.5, 0.0]


def test_weighted_spearman_matches_expanded_rows() -> None:
    rng = np.random.default_rng(1)
    x = np.round(rng.normal(size=40), 1)  # with ties
    y = x + rng.normal(size=40)
    w = rng.integers(1, 4, size=40)
    expected = stats.spearmanr(np.repeat(x, w), np.repeat(y, w)).statistic
    assert pr.weighted_spearman(x, y, w.astype(float)) == pytest.approx(expected)
    assert np.isnan(pr.weighted_spearman(np.ones(10), y[:10], np.ones(10)))


def test_weighted_group_auc_and_smd() -> None:
    rng = np.random.default_rng(2)
    x = rng.normal(size=60)
    correct = (x + rng.normal(size=60) > 0).astype(float)
    w = np.ones(60)
    auc = pr.weighted_group_auc(x, correct, w)
    assert auc == pytest.approx(skm.roc_auc_score(correct, x))
    # a tied pair (0.5) counts half in each group: the same as two half-weight rows
    c = correct.copy()
    c[:5] = 0.5
    rows = np.r_[x, x[:5]]
    labels = np.r_[np.where(c == 0.5, 1, c), np.zeros(5)]
    weights = np.r_[np.where(c == 0.5, 0.5, 1.0), np.full(5, 0.5)]
    assert pr.weighted_group_auc(x, c, w) == pytest.approx(
        skm.roc_auc_score(labels, rows, sample_weight=weights)
    )
    smd = pr.weighted_smd(x, correct, w)
    assert smd["smd"] == pytest.approx((x[correct == 1].mean() - x[correct == 0].mean()) / x.std())


def test_category_membership_probabilities() -> None:
    outcomes = np.array(list(product([0.0, 0.5, 1.0], repeat=3))).T
    member = pr.category_membership(*outcomes)
    assert np.allclose(member[:4].sum(0), 1.0)  # all right / all wrong / one right / one wrong
    assert (member[4] <= member[3] + 1e-12).all() and (member[5] <= member[2] + 1e-12).all()
    k = {c: i for i, c in enumerate(pr.CATEGORIES)}
    # DNABERT-2 wrong, both RNA-native right
    col = np.flatnonzero((outcomes[0] == 0) & (outcomes[1] == 1) & (outcomes[2] == 1))[0]
    assert member[k["rna_native_only"], col] == 1 and member[k["one_wrong"], col] == 1
    # all tied: every pattern has probability 1/8
    col = np.flatnonzero((outcomes == 0.5).all(0))[0]
    assert member[k["all_right"], col] == pytest.approx(1 / 8)
    assert member[k["one_right"], col] == pytest.approx(3 / 8)


def test_agreement_kappa_matches_cohen() -> None:
    rng = np.random.default_rng(3)
    a = (rng.random(200) < 0.6).astype(float)
    b = np.where(rng.random(200) < 0.7, a, 1 - a)
    w = np.ones(200)
    out = pr.agreement_stats(w.sum(), (w * a).sum(), (w * b).sum(), (w * a * b).sum())
    assert float(out["kappa"]) == pytest.approx(skm.cohen_kappa_score(a, b))
    assert float(out["observed"]) == pytest.approx((a == b).mean())
    assert float(out["difference"]) == pytest.approx(a.mean() - b.mean())
    shares = [float(out[s]) for s in ("both_right", "a_only", "b_only", "both_wrong")]
    assert sum(shares) == pytest.approx(1.0)


def test_bin_codes_categories_and_numbers() -> None:
    spec = OmegaConf.create({"categories": [-1, 0, 1]})
    codes, labels = pr.bin_codes(np.array([-1.0, 0.0, 1.0, np.nan, 0.5]), None, spec)
    assert codes.tolist() == [0, 1, 2, -1, -1] and labels == ["-1", "0", "1"]
    spec = OmegaConf.create({"categories": ["CDS", "intron"]})
    codes, _ = pr.bin_codes(np.zeros(3), np.array(["intron", "CDS", "UTR"]), spec)
    assert codes.tolist() == [1, 0, -1]


def test_pair_variables_levels() -> None:
    table = pd.DataFrame(
        {"g": [10.0, 10.0, 100.0], "s": [0.2, 0.5, 0.9], "r": ["CDS", "CDS", "intron"]}
    )
    specs = {
        "g": OmegaConf.create(
            {"provider": "x", "column": "g", "level": "shared", "transform": "log10"}
        ),
        "s": OmegaConf.create({"provider": "x", "column": "s"}),
        "n": OmegaConf.create({"provider": "x", "column": "s", "level": "negative"}),
        "r": OmegaConf.create(
            {"provider": "x", "column": "r", "level": "shared", "categories": ["CDS", "intron"]}
        ),
    }
    variables, raw, mismatches = pr.pair_variables(
        {"x": table}, specs, np.array([0, 0]), np.array([1, 2])
    )
    assert variables["g"].tolist() == [1.0, 1.0] and mismatches["g"] == 1  # pair 2 crosses genes
    assert np.allclose(variables["s_diff"], [-0.3, -0.7])
    assert np.allclose(variables["s_mean"], [0.35, 0.55])
    assert np.allclose(variables["n_neg"], [0.5, 0.9])
    assert variables["r=CDS"].tolist() == [1.0, 1.0] and raw["r"].tolist() == ["CDS", "CDS"]
    assert mismatches["r"] == 1


# ---------------------------------------------------------------------------------------------
# Models
# ---------------------------------------------------------------------------------------------


def _model_frame(n: int = 600, seed: int = 4) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    region = rng.choice(["intron", "CDS", "UTR"], size=n)
    encoder = rng.choice(["a", "b", "c"], size=n)
    eta = 0.5 * x + 0.8 * (region == "CDS") - 0.6 * x * (encoder == "b")
    y = (rng.random(n) < 1 / (1 + np.exp(-eta))).astype(float)
    y[:20] = 0.5  # ties
    return pd.DataFrame(
        {
            "correct": y,
            "x": x,
            "region": region,
            "encoder": encoder,
            "gene_id": rng.integers(0, 60, size=n).astype(str),
            "rbp": rng.integers(0, 8, size=n).astype(str),
            "cell_line": "c",
        }
    )


def test_build_design_interactions_have_no_nested_terms() -> None:
    frame = _model_frame()
    design = pm.build_design(
        frame,
        ["x"],
        {"region": (["intron", "CDS", "UTR"], "intron")},
        factor=("encoder", ["a", "b", "c"]),
        interactions=["x", "region"],
    )
    columns = list(design.X.columns)
    assert "region=CDS:encoder=b" in columns and "region=CDS:encoder=c" in columns
    assert "x:encoder=c" in columns
    assert not any(c.count(":") > 1 for c in columns)  # regression: no column x level x level
    assert (design.X.std() > 0).all()
    assert abs(design.X["x"].mean()) < 1e-12 and design.X["x"].std(ddof=0) == pytest.approx(1)


def test_build_design_zero_fill_and_dropped_rows() -> None:
    frame = _model_frame().assign(m=np.nan)
    frame.loc[:99, "m"] = np.arange(100.0)
    frame.loc[0, "x"] = np.nan
    design = pm.build_design(frame, ["x", "m"], {}, zero_fill=["m"])
    assert design.dropped == 1 and len(design.y) == len(frame) - 1


def test_fit_logistic_matches_sklearn_and_cluster_covariance() -> None:
    frame = _model_frame()
    frame["correct"] = np.round(frame["correct"])  # binary, for sklearn
    design = pm.build_design(frame, ["x"], {"region": (["intron", "CDS", "UTR"], "intron")})
    X = design.X.to_numpy()
    beta, mu, bread = pm.fit_logistic(X, design.y)
    reference = LogisticRegression(C=np.inf, tol=1e-10, max_iter=1000).fit(X, design.y)
    assert np.allclose(beta, np.r_[reference.intercept_, reference.coef_[0]], atol=1e-5)
    # every row its own cluster: n / (n - 1) times the HC0 sandwich
    n = len(design.y)
    own = np.arange(n)
    one, _ = pm.cluster_covariance(X, design.y, mu, bread, [own])
    Z = np.column_stack([np.ones(n), X])
    scores = Z * (design.y - mu)[:, None]
    hc0 = bread @ scores.T @ scores @ bread
    assert np.allclose(one, n / (n - 1) * hc0)
    # two-way with one clustering at row level: the intersection equals it, leaving gene only
    gene_only, _ = pm.cluster_covariance(X, design.y, mu, bread, [design.gene])
    two, _ = pm.cluster_covariance(X, design.y, mu, bread, [design.gene, own])
    assert np.allclose(two, gene_only)


def test_combined_effects_adds_interaction() -> None:
    names = ["x", "encoder=b", "x:encoder=b"]
    beta = np.array([0.1, 0.5, 0.2, -0.3])
    cov = np.diag([0.01, 0.04, 0.01, 0.09])
    out = pm.combined_effects(names, beta, cov, ["x"], "encoder", ["a", "b"], 0.95)
    est = out.set_index("level")["estimate"]
    assert est["a"] == pytest.approx(0.5) and est["b"] == pytest.approx(0.2)
    se = out.set_index("level")["se"]
    assert se["b"] == pytest.approx(np.sqrt(0.04 + 0.09))


def test_grouped_cv_and_tree() -> None:
    frame = _model_frame(n=900)
    design = pm.build_design(frame, ["x"], {"region": (["intron", "CDS", "UTR"], "intron")})
    X = design.X.to_numpy()
    best, table = pm.choose_penalty(X, design.y, design.gene, [0.01, 1.0], 3, 0)
    assert best in (0.01, 1.0) and len(table) == 2
    result = pm.grouped_cv(X, design.y, design.gene, best, 3, 0)
    assert 0.5 < result["auroc"] < 1 and result["deviance_explained"] > 0
    tree = pm.shallow_tree(
        design.raw, design.y, {"gene": design.gene, "rbp": design.rbp}, 2, 0.05, 3, 0
    )
    assert {"cv_auroc_gene", "cv_auroc_rbp"} <= set(tree) and "weights" in tree["rules"]
    assert tree["leaves"]["rows"].sum() == len(design.y)


# ---------------------------------------------------------------------------------------------
# Combine helpers
# ---------------------------------------------------------------------------------------------


def test_rbp_summary_counts_each_rbp_once() -> None:
    table = pd.DataFrame(
        {
            "rbp": ["A", "A", "B", "C"],
            "cell_line": ["H", "K", "H", "H"],
            "g": "x",
            "v": [0.0, 1.0, 0.5, 0.8],
        }
    )
    out = pc.rbp_summary(table, ["g"], "v", 0.0, 0.95, 2).iloc[0]
    assert out["rbps"] == 3 and out["mean"] == pytest.approx((0.5 + 0.5 + 0.8) / 3)
    assert out["low"] < out["mean"] < out["high"] and out["rbps_above"] == 3


def test_binned_pooled_paired_difference(monkeypatch: pytest.MonkeyPatch) -> None:
    rows = []
    for k, rbp in enumerate("ABCDEF"):
        for run, shift in (("e1", 0.1), ("e2", 0.0), ("e3", 0.0)):
            for order, stratum in enumerate(("low", "high")):
                weight = 10.0 + k
                gap = shift if stratum == "high" else 0.0  # e1 better only in the high bin
                rows.append(
                    {
                        "rbp": rbp,
                        "cell_line": "H",
                        "run": run,
                        "binned": "f",
                        "stratum": stratum,
                        "order": order,
                        "pairs": 10,
                        "weight": weight,
                        "right": weight * (0.5 + gap),
                    }
                )
    cfg = OmegaConf.create(
        {
            "baseline": {"confidence": 0.95},
            "features": {"pooled_resamples": 50, "seed": 1, "pooled_min_rbps": 3},
        }
    )
    monkeypatch.setattr(pc, "encoder_runs", lambda cfg: ["e1", "e2", "e3"])
    pooled, diffs = pc.binned_pooled(pd.DataFrame(rows), cfg)
    high = pooled[(pooled["run"] == "e1") & (pooled["stratum"] == "high")].iloc[0]
    assert high["concordance"] == pytest.approx(0.6) and high["rbps"] == 6
    d = diffs[(diffs["run_a"] == "e1") & (diffs["run_b"] == "e2")].set_index("stratum")
    assert d.loc["high", "difference"] == pytest.approx(0.1)
    assert d.loc["low", "difference"] == pytest.approx(0.0)
    contrast = d.loc[d.index != d["reference"].iloc[0], "contrast"].iloc[0]
    assert abs(contrast) == pytest.approx(0.1)


# ---------------------------------------------------------------------------------------------
# One RBP end to end (P2's synthetic sites)
# ---------------------------------------------------------------------------------------------


def _pairs_cfg(root_dir: Path):
    cfg = make_cfg(root_dir)
    OmegaConf.update(
        cfg,
        "pairs",
        {
            "step": "rbps",
            "rbp_index": None,
            "workers": 1,
            "overwrite": False,
            "dnabert2": "good_l11",
            "rna_native": ["bad_l11", "flat_l11"],
            "reference": [],
            "lengths": [],
            "resamples": 10,
            "min_pairs": 2,
            "seed": 3,
            "features": {
                "gene_size": {
                    "provider": "fake",
                    "column": "gene_size",
                    "level": "shared",
                    "transform": "log10",
                },
                "region": {
                    "provider": "fake",
                    "column": "region",
                    "level": "shared",
                    "categories": ["CDS", "intron"],
                },
                "gc": {"provider": "fake", "column": "gc"},
                "xl": {"provider": "fake", "column": "xl", "level": "negative"},
            },
            "bins": {
                "region": {"variable": "region", "categories": ["CDS", "intron"]},
                "gc_diff": {"variable": "gc_diff", "bins": [0.0]},
            },
        },
        merge=False,
    )
    return cfg


def _fake_provider(cfg, rbp: str):
    sites = pd.read_parquet(Path(cfg.paths.failure_analysis_dir) / "unify" / "sites.parquet")
    sites = sites[sites["RBP"] == rbp].set_index("site_id")
    rng = np.random.default_rng(len(rbp))
    table = pd.DataFrame(
        {
            "gene_size": sites["gene_id"].str[-2:].astype(int) * 100.0 + 1000.0,
            "region": sites["region_col"].astype(str),
            "gc": rng.random(len(sites)),
            "xl": rng.integers(0, 5, len(sites)).astype(float),
        },
        index=sites.index,
    )
    return lambda run: table


def test_pairs_rbp_end_to_end(root: Path, monkeypatch: pytest.MonkeyPatch) -> None:  # noqa: F811
    cfg = _pairs_cfg(root)
    monkeypatch.setattr(pr, "PROVIDERS", {"fake": _fake_provider})
    monkeypatch.setattr(pr, "provider_inputs", lambda cfg, rbp, providers: {})
    monkeypatch.setattr(pr, "feature_key", lambda cfg, run: ("t", 11))
    folder = pr.pairs_rbp(cfg, "RBPA")
    for name in (
        "stage8.parquet",
        "stage8_replicates.npz",
        "category_features.parquet",
        "univariate.parquet",
        "binned.parquet",
        "sample.parquet",
        "sample_features.parquet",
        "complete.json",
    ):
        assert (folder / name).is_file(), name
    done = json.loads((folder / "complete.json").read_text())
    s8 = pd.read_parquet(folder / "stage8.parquet")
    reps = np.load(folder / "stage8_replicates.npz")["values"]
    assert s8["replicate"].max() == len(reps) - 1 and reps.shape[1] == 10

    # concordance of each run: brute force over the population's within-cell pairs
    sites = pd.read_parquet(root / "out" / "unify" / "sites.parquet")
    preds = pd.read_parquet(root / "out" / "unify" / "predictions.parquet")
    for cell_line in ("HepG2", "K562"):
        own = sites[
            (sites["RBP"] == "RBPA") & (sites["cell_line"] == cell_line) & sites["in_all_runs"]
        ]
        margins = preds.pivot(index="site_id", columns="run", values="margin")
        right = {r: 0.0 for r in ("good_l11", "bad_l11")}
        weight = 0.0
        for _, cell in own.groupby("match_cell"):
            pos = cell[cell["label"] == 1]["site_id"]
            neg = cell[cell["label"] == 0]["site_id"]
            for p_id in pos:
                for n_id in neg:
                    weight += 1 / len(neg)
                    for r in right:
                        a, b = margins.loc[p_id, r], margins.loc[n_id, r]
                        right[r] += (1.0 if a > b else 0.5 if a == b else 0.0) / len(neg)
        rows = s8[
            (s8["cell_line"] == cell_line)
            & (s8["kind"] == "agreement")
            & (s8["run_a"] == "good_l11")
            & (s8["run_b"] == "bad_l11")
        ]
        get = rows.set_index("statistic")["value"]
        assert get["accuracy_a"] == pytest.approx(right["good_l11"] / weight)
        assert get["accuracy_b"] == pytest.approx(right["bad_l11"] / weight)
        # bad = -good: a pair right for one is wrong for the other unless tied
        assert get["both_right"] == pytest.approx(get["both_wrong"])
        summary = next(e for e in done["experiments"] if e["cell_line"] == cell_line)
        assert summary["weight"] == pytest.approx(weight)
        cats = s8[
            (s8["cell_line"] == cell_line)
            & (s8["kind"] == "category")
            & (s8["statistic"] == "observed")
        ].set_index("category")["value"]
        assert cats[["all_right", "all_wrong", "one_right", "one_wrong"]].sum() == pytest.approx(1)

    sample = pd.read_parquet(folder / "sample.parquet")
    features = pd.read_parquet(folder / "sample_features.parquet")
    assert not sample.duplicated(["rbp", "cell_line", "pos_id"]).any()  # one pair per positive
    assert len(features) == len(sample)
    assert {"gene_size", "region", "region=CDS", "gc_pos", "gc_diff", "xl_neg"} <= set(features)
    assert set(done["experiments"][0]["shared_mismatches"].values()) == {0}
    binned = pd.read_parquet(folder / "binned.parquet")
    per = binned[binned["binned"] == "region"].groupby(["cell_line", "run"])["weight"].sum()
    assert np.allclose(per.unstack().to_numpy().std(axis=1), 0)  # same pairs for every run

    # resume: unchanged settings skip the RBP
    stamp = (folder / "complete.json").stat().st_mtime_ns
    pr.pairs_rbp(cfg, "RBPA")
    assert (folder / "complete.json").stat().st_mtime_ns == stamp


def test_stage8_runs_checks(root: Path) -> None:  # noqa: F811
    cfg = _pairs_cfg(root)
    cfg.pairs.rna_native = ["bad_l11"]
    with pytest.raises(pr.PairsError, match="two RNA-native"):
        pr.stage8_runs(cfg)
    cfg.pairs.rna_native = ["bad_l11", "nope_l11"]
    with pytest.raises(pr.PairsError, match="not a run"):
        pr.stage8_runs(cfg)
