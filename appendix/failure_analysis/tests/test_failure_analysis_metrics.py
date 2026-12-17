"""Tests of the weighted metric kernels against scikit-learn, scipy and brute force."""

from __future__ import annotations

import itertools

import numpy as np
import pytest
from scipy import optimize, special, stats
from sklearn import metrics as skm

from appendix.failure_analysis import metrics as m


def tied_case(seed: int, n: int = 60) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Scores with many ties, labels, integer weights (zeros included)."""
    rng = np.random.default_rng(seed)
    scores = rng.integers(0, 8, size=n).astype(np.float32) / 4
    labels = rng.integers(0, 2, size=n)
    labels[:2] = [0, 1]  # both labels present
    weights = rng.integers(0, 4, size=n)
    weights[:2] = 1
    return scores, labels, weights


def brute_auroc(scores: np.ndarray, labels: np.ndarray, weights: np.ndarray) -> float:
    right = pairs = 0.0
    for i, j in itertools.product(range(len(scores)), repeat=2):
        if labels[i] == 1 and labels[j] == 0:
            w = weights[i] * weights[j]
            pairs += w
            right += w * (1.0 if scores[i] > scores[j] else 0.5 if scores[i] == scores[j] else 0)
    return right / pairs


@pytest.mark.parametrize("seed", range(5))
def test_auroc_matches_sklearn_and_brute_force_with_ties_and_weights(seed: int) -> None:
    scores, labels, weights = tied_case(seed)
    got = m.weighted_auroc(scores, labels, weights)
    assert got == pytest.approx(skm.roc_auc_score(labels, scores, sample_weight=weights))
    assert got == pytest.approx(brute_auroc(scores, labels, weights))
    repeated = np.repeat(np.arange(len(scores)), weights)  # weight k = the row k times
    assert got == pytest.approx(skm.roc_auc_score(labels[repeated], scores[repeated]))


def test_auroc_rows_are_replicates_and_one_label_gives_nan() -> None:
    scores, labels, _ = tied_case(7)
    rows = np.random.default_rng(1).integers(0, 3, size=(4, len(scores)))
    rows[:, :2] = 1
    got = m.weighted_auroc(scores, labels, rows)
    assert got.shape == (4,)
    for k in range(4):
        assert got[k] == pytest.approx(brute_auroc(scores, labels, rows[k]))
    assert np.isnan(m.weighted_auroc(scores, np.ones_like(labels), np.ones(len(scores))))
    right, pairs = m.concordant_mass(scores, labels, rows)
    np.testing.assert_allclose(right / pairs, got)
    right, pairs = m.concordant_mass(scores, np.zeros_like(labels), rows)
    assert (right == 0).all() and (pairs == 0).all()


@pytest.mark.parametrize("seed", range(5))
def test_average_precision_matches_sklearn_with_ties_and_weights(seed: int) -> None:
    scores, labels, weights = tied_case(seed)
    got = m.weighted_average_precision(scores, labels, weights)
    want = skm.average_precision_score(labels, scores, sample_weight=weights)
    assert got == pytest.approx(want)
    rows = np.vstack([weights, np.ones_like(weights)])
    got_rows = m.weighted_average_precision(scores, labels, rows)
    assert got_rows[1] == pytest.approx(skm.average_precision_score(labels, scores))


def test_group_terms_and_site_concordance_match_brute_force() -> None:
    scores, labels, _ = tied_case(3, n=80)
    groups = np.random.default_rng(3).integers(0, 9, size=80)
    groups[groups == 8] = 7  # some groups bigger
    right, pairs = m.group_terms(scores, labels, groups, 9)
    per_site = m.site_concordance(scores, labels, groups)
    for g in range(9):
        idx = np.flatnonzero(groups == g)
        pos, neg = idx[labels[idx] == 1], idx[labels[idx] == 0]
        k = [[1.0 if scores[i] > scores[j] else 0.5 if scores[i] == scores[j] else 0.0
              for j in neg] for i in pos]  # fmt: skip
        k = np.array(k).reshape(len(pos), len(neg))
        assert pairs[g] == len(pos) * len(neg)
        assert right[g] == pytest.approx(k.sum())
        if len(pos) and len(neg):
            np.testing.assert_allclose(per_site[pos], k.mean(axis=1))
            np.testing.assert_allclose(per_site[neg], k.mean(axis=0))
            assert per_site[pos].mean() == pytest.approx(right[g] / pairs[g])
        else:
            assert np.isnan(per_site[idx]).all()


def test_nested_concordance_counts_each_drawn_gene_copy_as_its_own_stratum() -> None:
    rng = np.random.default_rng(5)
    genes = np.repeat(np.arange(6), 10)
    scores = rng.normal(size=60).round(1)
    labels = np.tile([0, 1], 30)
    right, pairs = m.group_terms(scores, labels, genes, 6)
    gene_weights = np.array([[2, 0, 1, 3, 1, 0], [1, 1, 1, 1, 1, 1]])
    got = m.nested_concordance(right, pairs, np.arange(6), gene_weights)
    # explicit resample: copy c of gene g is a new group
    for row, weights in enumerate(gene_weights):
        s, y, g = [], [], []
        for gene, count in enumerate(weights):
            for copy in range(count):
                idx = genes == gene
                s.append(scores[idx])
                y.append(labels[idx])
                g.append(np.full(idx.sum(), 10 * gene + copy))
        s, y, g = np.concatenate(s), np.concatenate(y), np.concatenate(g)
        r, p = m.group_terms(s, y, g, g.max() + 1)
        assert got[row] == pytest.approx(r.sum() / p.sum())


@pytest.mark.parametrize("seed", range(4))
def test_class_rates_match_sklearn(seed: int) -> None:
    """Equal to scikit-learn where defined; NaN (not sklearn's 0) where undefined."""
    rng = np.random.default_rng(seed)
    labels = rng.integers(0, 2, size=200)
    predicted = (rng.random(200) < [0.5, 0.0, 1.0, 0.1][seed]).astype(int)  # incl. collapse
    weights = rng.integers(0, 3, size=200)
    counts = m.confusion_counts(labels, predicted, weights)
    rates = m.class_rates(**counts)
    tn, fp, fn, tp = skm.confusion_matrix(labels, predicted, sample_weight=weights).ravel()
    assert (counts["tp"], counts["fp"], counts["tn"], counts["fn"]) == (tp, fp, tn, fn)
    kw = {"sample_weight": weights, "zero_division": 0}

    def same(value: float, expected: float, defined: bool) -> None:
        if defined:
            assert value == pytest.approx(expected)
        else:
            assert np.isnan(value)

    assert rates["tpr"] == pytest.approx(skm.recall_score(labels, predicted, **kw))
    assert rates["tnr"] == pytest.approx(skm.recall_score(labels, predicted, pos_label=0, **kw))
    same(rates["ppv"], skm.precision_score(labels, predicted, **kw), tp + fp > 0)
    same(rates["npv"], skm.precision_score(labels, predicted, pos_label=0, **kw), tn + fn > 0)
    assert rates["f1_pos"] == pytest.approx(skm.f1_score(labels, predicted, **kw))
    assert rates["f1_neg"] == pytest.approx(skm.f1_score(labels, predicted, pos_label=0, **kw))
    assert rates["macro_f1"] == pytest.approx(
        skm.f1_score(labels, predicted, average="macro", **kw)
    )
    same(
        rates["mcc"],
        skm.matthews_corrcoef(labels, predicted, sample_weight=weights),
        min(tp + fp, tn + fn) > 0,
    )
    assert rates["balanced_accuracy"] == pytest.approx(
        skm.balanced_accuracy_score(labels, predicted, sample_weight=weights)
    )
    assert rates["predicted_positive"] == pytest.approx(np.average(predicted, weights=weights))
    assert rates["fpr"] + rates["tnr"] == pytest.approx(1)


def test_weighted_quantiles_invert_the_weighted_distribution() -> None:
    rng = np.random.default_rng(3)
    quantiles = (0.0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0)
    for n in (1, 2, 7, 300):
        values = np.round(rng.normal(size=n), 1)  # ties
        weights = rng.poisson(1.0, size=(20, n))
        got = m.weighted_quantiles(values, weights, quantiles)
        for r in range(20):
            repeated = np.repeat(values, weights[r])
            if len(repeated):
                expected = np.quantile(repeated, quantiles, method="inverted_cdf")
                np.testing.assert_allclose(got[r], expected)
            else:
                assert np.isnan(got[r]).all()
    assert m.kish_effective(np.array([1.0, 1.0, 1.0, 1.0])) == pytest.approx(4)
    assert m.kish_effective(np.array([4.0, 0.0, 0.0])) == pytest.approx(1)


def test_weighted_logistic_solves_the_score_equations() -> None:
    rng = np.random.default_rng(4)
    x = rng.normal(size=2000)
    y = (rng.random(2000) < 1 / (1 + np.exp(-(0.3 + 0.7 * x)))).astype(int)
    weights = rng.poisson(1.0, size=(4, 2000)).astype(float)
    intercept, slope = m.weighted_logistic(x, y, weights)
    for r in range(4):
        p = 1 / (1 + np.exp(-(intercept[r] + slope[r] * x)))
        assert abs((weights[r] * (y - p)).sum()) < 1e-6
        assert abs((weights[r] * (y - p) * x).sum()) < 1e-6
    offset, fixed = m.weighted_logistic(x, y, np.ones(2000), fixed_slope=1.0)
    assert fixed[0] == 1.0
    assert abs((y - 1 / (1 + np.exp(-(offset[0] + x)))).sum()) < 1e-6
    constant = m.weighted_logistic(np.ones(10), np.r_[np.ones(5), np.zeros(5)], np.ones(10))
    assert np.isnan(constant[0]).all() and np.isnan(constant[1]).all()


def test_weighted_logistic_converges_far_from_zero() -> None:
    # plain Newton from 0 diverges here (margins far below 0, balanced labels)
    rng = np.random.default_rng(5)
    x = rng.normal(-6, 1, size=2000)
    y = np.r_[np.ones(1000), np.zeros(1000)]
    weights = rng.poisson(1.0, size=(6, 2000)).astype(float)
    offset, slope = m.weighted_logistic(x, y, weights, fixed_slope=1.0)
    assert np.isfinite(offset).all() and (slope == 1.0).all()
    for r in range(6):
        reference = optimize.brentq(
            lambda a, w=weights[r]: np.sum(w * (y - special.expit(a + x))), -100, 100, xtol=1e-14
        )
        assert offset[r] == pytest.approx(reference, abs=1e-8)
    warm, _ = m.weighted_logistic(x, y, weights, fixed_slope=1.0, start=(offset[0], 1.0))
    np.testing.assert_allclose(warm, offset, atol=1e-8)
    free = m.weighted_logistic(x, y, weights)
    for r in range(6):
        p = special.expit(free[0][r] + free[1][r] * x)
        assert abs((weights[r] * (y - p)).sum()) < 1e-6
    # separation and a missing class have no finite fit
    separated = m.weighted_logistic(
        np.r_[np.zeros(5), np.ones(5)], np.r_[np.zeros(5), np.ones(5)], np.ones(10)
    )
    assert np.isnan(separated[1]).all()
    one_class = m.weighted_logistic(x[:10], np.ones(10), np.ones(10), fixed_slope=1.0)
    assert np.isnan(one_class[0]).all()


def test_free_logistic_needs_overlap_both_ways() -> None:
    # no maximum of the likelihood, however close a saturated fit gets: complete separation
    # (bootstrap rows of it converged to slopes of 300-400 before), quasi-complete separation
    # (a tie at the boundary) and a constant x (it stopped at a stationary point before)
    rng = np.random.default_rng(7)
    separated = np.r_[rng.uniform(0.6, 3, 50), rng.uniform(-3, 0.4, 50)]
    labels = np.r_[np.ones(50), np.zeros(50)]
    draws = rng.poisson(1.0, size=(200, 100)).astype(float)
    quasi = separated.copy()
    quasi[[0, 50]] = 0.5  # one positive and one negative tied at the boundary
    for x, y, w in (
        (separated, labels, draws),
        (quasi, labels, draws),
        (np.full(10, 0.1), np.r_[np.ones(5), np.zeros(5)], np.ones(10)),
    ):
        intercept, slope = m.weighted_logistic(x, y, w)
        assert np.isnan(intercept).all() and np.isnan(slope).all()
    y = np.r_[np.ones(4), np.zeros(4)]
    weights = np.ones((3, 8))
    weights[2, [0, 7]] = 0.0  # row 2 drops the two sites that make the classes overlap
    # one positive below one negative makes the classes overlap both ways: a finite fit,
    # unless the weights drop those two sites again
    x = np.r_[-2.5, 3, 4, 5, 2.5, -2, -3, -4]
    intercept, slope = m.weighted_logistic(x, y, weights)
    for r in (0, 1):

        def loss(theta: np.ndarray, r: int = r) -> float:
            z = theta[0] + theta[1] * x
            return float(np.sum(weights[r] * (np.logaddexp(0, z) - y * z)))

        best = optimize.minimize(loss, np.zeros(2), method="BFGS", options={"gtol": 1e-10}).x
        assert intercept[r] == pytest.approx(best[0], abs=1e-5)
        assert slope[r] == pytest.approx(best[1], abs=1e-5)
    assert np.isnan(intercept[2]) and np.isnan(slope[2])


def test_fixed_logistic_never_bounces_between_bracket_edges() -> None:
    # far-apart clusters, rounded (tied) scores and extreme weight scales: every row with
    # both classes converges to the root of the score equation
    rng = np.random.default_rng(11)
    checked = 0
    for _ in range(400):
        k = rng.integers(1, 6)
        centres = rng.uniform(-45, 45, k)
        spreads = rng.choice([0.0, 0.01, 1.0, 5.0], k)
        n = int(rng.integers(2, 300))
        part = rng.integers(0, k, n)
        x = centres[part] + spreads[part] * rng.normal(size=n)
        if rng.random() < 0.5:
            x = np.round(x * 8) / 8
        y = (rng.random(n) < rng.random()).astype(float)
        weights = rng.poisson(rng.choice([0.3, 1.0, 5.0]), size=(8, n)).astype(float)
        weights *= rng.choice([1.0, 1e-3, 1e5])
        offset, _ = m.weighted_logistic(x, y, weights, fixed_slope=1.0)
        for r in range(8):
            w = weights[r]
            if (w * y).sum() <= 0 or (w * (1 - y)).sum() <= 0:
                assert np.isnan(offset[r])
                continue
            checked += 1
            assert np.isfinite(offset[r])
            score = np.sum(w * (y - special.expit(offset[r] + x))) / w.sum()
            assert abs(score) < 1e-8
    assert checked > 1000


def test_top_share_splits_a_tie_block_cut_by_the_edge() -> None:
    scores = np.array([5.0, 4, 4, 4, 4, 1, 0, 0, 0, 0])
    labels = np.array([1, 1, 0, 0, 0, 1, 0, 1, 0, 0])
    # top 30 % = 3 sites: the 5, then 2 of the 4 tied 4s (each in with probability 1/2)
    membership = m.top_membership(scores, 0.3)
    np.testing.assert_allclose(membership, [1, 0.5, 0.5, 0.5, 0.5, 0, 0, 0, 0, 0])
    pos, neg = m.top_share(scores, labels, np.ones(10), 0.3)
    assert pos[0] == pytest.approx(1 + 0.5) and neg[0] == pytest.approx(1.5)
    # bottom 20 % = 2 of the 4 tied 0s
    pos, neg = m.top_share(-scores, labels, np.ones(10), 0.2)
    assert pos[0] == pytest.approx(0.5) and neg[0] == pytest.approx(1.5)
    # weights: copies of a site count as sites
    weights = np.array([[2.0, 0, 0, 0, 0, 1, 1, 1, 1, 1]])
    pos, neg = m.top_share(scores, labels, weights, 0.5)  # 3.5 of 7: the 5 (2), the 1, half a 0
    assert pos[0] == pytest.approx(2 + 1 + 0.5 * 1 / 4) and neg[0] == pytest.approx(0.5 * 3 / 4)


def test_concordance_weighting_pinned_example() -> None:
    # a 1:1 cell ranked right and a 5:5 cell ranked wrong
    scores = np.r_[1.0, 0.0, np.zeros(5), np.ones(5)]
    labels = np.r_[1, 0, np.ones(5, int), np.zeros(5, int)]
    groups = np.r_[0, 0, np.ones(10, int)]
    right, pairs = m.group_terms(scores, labels, groups, 2)
    np.testing.assert_allclose(right, [1, 0])
    np.testing.assert_allclose(pairs, [1, 25])
    positives = np.bincount(groups, weights=labels == 1)
    negatives = np.bincount(groups, weights=labels == 0)
    ones = np.ones((1, 2))
    primary = m.nested_concordance(right / negatives, positives, np.array([0, 1]), ones)
    pooled = m.nested_concordance(right, pairs, np.array([0, 1]), ones)
    assert primary[0] == pytest.approx(1 / 6)  # each positive once
    assert pooled[0] == pytest.approx(1 / 26)  # each pair once: the big cell dominates
    shares = m.site_concordance(scores, labels, groups)
    assert shares[labels == 1].mean() == pytest.approx(1 / 6)


def test_tied_share_counts_equal_scores_within_groups() -> None:
    scores = np.array([1, 1, 2, 2, 3])
    labels = np.array([1, 0, 1, 0, 1])
    groups = np.array([0, 0, 0, 1, 1])
    assert m.tied_share(scores, labels) == pytest.approx(2 / 6)
    assert m.tied_share(scores, labels, groups) == pytest.approx(1 / 3)


def test_weighted_moments_poisson_weights_and_intervals() -> None:
    rng = np.random.default_rng(0)
    x, w = rng.normal(size=50), rng.integers(0, 4, size=(3, 50))
    np.testing.assert_allclose(m.weighted_mean(x, w), [np.average(x, weights=r) for r in w])
    np.testing.assert_allclose(
        m.weighted_sd(x, w),
        [np.sqrt(np.average((x - np.average(x, weights=r)) ** 2, weights=r)) for r in w],
    )
    a, b = m.poisson_weights(100, 20, seed=4), m.poisson_weights(100, 20, seed=4)
    assert a.shape == (20, 100) and a.dtype == np.uint8 and (a == b).all()
    assert abs(a.mean() - 1) < 0.1
    low, high = m.percentile_interval(np.arange(1001.0)[None, :], 0.95)
    assert (low[0], high[0]) == pytest.approx((25.0, 975.0))
    assert m.wald_p(0.5, 0.1, null=0.5) == pytest.approx(1.0)
    assert m.wald_p(1.96, 1.0) == pytest.approx(0.05, abs=1e-3)
    assert np.isnan(m.wald_p(1.0, 0.0))


def test_bh_qvalues_match_scipy_and_keep_nan() -> None:
    p = np.array([0.01, 0.04, np.nan, 0.03, 0.5, 0.001])
    q = m.bh_qvalues(p)
    known = np.isfinite(p)
    np.testing.assert_allclose(q[known], stats.false_discovery_control(p[known], method="bh"))
    assert np.isnan(q[2])


def test_random_effects_without_and_with_heterogeneity() -> None:
    same = m.random_effects(np.full(10, 0.6), np.full(10, 0.01), 0.95)
    assert same["tau"] == 0 and same["i2"] == 0 and same["mean"] == pytest.approx(0.6)
    rng = np.random.default_rng(2)
    truth = rng.normal(0.5, 0.05, size=400)
    spread = m.random_effects(truth + rng.normal(0, 0.01, size=400), np.full(400, 0.01), 0.95)
    assert spread["tau"] == pytest.approx(0.05, rel=0.15)
    assert spread["i2"] > 0.9
    assert spread["prediction_low"] < 0.45 and spread["prediction_high"] > 0.55
    assert m.random_effects(np.ones(2), np.ones(2), 0.95)["k"] == 2


def test_overlap_coefficient() -> None:
    x = np.random.default_rng(0).normal(size=1000)
    assert m.overlap_coefficient(x, x) == pytest.approx(1.0)
    assert m.overlap_coefficient(x, x + 100) == pytest.approx(0.0)
    y = np.random.default_rng(1).normal(0.5, 1, size=1000)
    # quantile bins: the same under a monotone transform of both samples
    assert m.overlap_coefficient(x, y) == pytest.approx(m.overlap_coefficient(np.exp(x), np.exp(y)))
    assert m.overlap_coefficient(np.ones(5), np.ones(7)) == 1.0
