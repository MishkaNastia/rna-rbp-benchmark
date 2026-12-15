"""Tests of step 4 (baselines, leakage flags, C selection, convergence and test scoring).

CPU only, without models or real data: features are small synthetic matrices.
"""

from __future__ import annotations

import json
from itertools import product

import numpy as np
import pandas as pd
import pytest

from linear_probing import probe as P
from linear_probing.baselines import encode_letters, kmer_frequencies, onehot
from linear_probing.leakage import nearest_distance, train_overlap
from linear_probing.selection import nearby_sites

SETTINGS = {
    "C_exponents": [-3, -2, -1, 0, 1],
    "C_limits": [-6, 3],
    "max_iter": 500,
    "refit_max_iter": 5000,
    "tol": 1e-4,
}


# ---------------------------------------------------------------- baselines


def test_encode_letters_and_errors():
    assert encode_letters(["ACGT", "TTAA"]).tolist() == [[0, 1, 2, 3], [3, 3, 0, 0]]
    with pytest.raises(ValueError, match="one length"):
        encode_letters(["ACG", "ACGT"])
    with pytest.raises(ValueError, match="outside ACGT"):
        encode_letters(["ACGN"])


def test_onehot_columns():
    x = onehot(["ACGT", "GGGA"])
    assert x.shape == (2, 16) and x.dtype == np.float32
    assert x.sum(axis=1).tolist() == [4, 4]
    # column 4 * i + c is letter c at position i
    assert np.flatnonzero(x[0]).tolist() == [0, 5, 10, 15]
    assert np.flatnonzero(x[1]).tolist() == [2, 6, 10, 12]


def test_kmer_frequencies_match_counting():
    rng = np.random.default_rng(0)
    seqs = ["".join(rng.choice(list("ACGT"), 30)) for _ in range(5)]
    x = kmer_frequencies(seqs, 3)
    names = ["".join(p) for p in product("ACGT", repeat=3)]
    for seq, row in zip(seqs, x):
        windows = [seq[i : i + 3] for i in range(len(seq) - 2)]
        expected = [windows.count(name) / len(windows) for name in names]
        assert np.allclose(row, expected)
    assert np.allclose(x.sum(axis=1), 1.0)
    assert kmer_frequencies(["AAAAAA"], 4)[0, 0] == 1.0
    assert kmer_frequencies(["TTTTTT"], 4)[0, 255] == 1.0


# ---------------------------------------------------------------- leakage flags


def windows(rows):
    return pd.DataFrame(rows, columns=["split", "chrom_col", "strand_col", "start_col", "label"])


def test_nearest_distance_per_strand():
    reference = windows([("train", "chr1", "+", 1000, 1), ("train", "chr1", "+", 5000, 0)])
    query = windows(
        [
            ("test", "chr1", "+", 1000, 1),  # same site
            ("test", "chr1", "+", 1150, 0),  # 150 nt away: overlaps
            ("test", "chr1", "-", 1000, 1),  # other strand
            ("test", "chr2", "+", 1000, 1),  # other chromosome
            ("test", "chr1", "+", 3100, 0),  # 1,900 to the right neighbour, 2,100 to the left
        ]
    )
    d = nearest_distance(reference, query)
    big = np.iinfo(np.int64).max
    assert d.tolist() == [0, 150, big, big, 1900]


def test_train_overlap_flags_agree_with_step_1_counts():
    rng = np.random.default_rng(1)
    n = 400
    sites = windows(
        {
            "split": rng.choice(["train", "val", "test"], n, p=[0.6, 0.2, 0.2]),
            "chrom_col": rng.choice(["chr1", "chr2"], n),
            "strand_col": rng.choice(["+", "-"], n),
            "start_col": rng.integers(0, 20000, n),
            "label": rng.integers(0, 2, n),
        }
    )
    flags = train_overlap(sites, 201)
    test = sites[sites["split"] == "test"]
    assert flags.index.equals(test.index)
    counts = nearby_sites(sites[sites["split"] == "train"], test, 201)
    assert int(flags["shares_train_sequence"].sum()) == counts["shared_sequence"]
    assert int(flags["same_site_as_train"].sum()) == counts["same_position"]
    assert 0 < counts["shared_sequence"] < len(test)


# ---------------------------------------------------------------- tasks and inputs


def test_task_order():
    rbps, sets = ["A", "B"], ["x", "y", "z"]
    assert [P.task(i, rbps, sets) for i in range(6)] == [
        ("A", "x"),
        ("A", "y"),
        ("A", "z"),
        ("B", "x"),
        ("B", "y"),
        ("B", "z"),
    ]
    with pytest.raises(ValueError):
        P.task(6, rbps, sets)


def test_split_feature_set():
    assert P.split_feature_set("rinalmo_mega_target") == ("rinalmo_mega", "target")
    assert P.split_feature_set("dnabert2_mean") == ("dnabert2", "mean")
    with pytest.raises(ValueError):
        P.split_feature_set("onehot")


def manifest(**changes):
    base = {
        "model": "m",
        "complete": True,
        "table_hash": "h",
        "rows": 10,
        "limit": None,
        "nonfinite": {"target": 0, "mean": 0},
    }
    return {**base, **changes}


def test_check_embedding():
    P.check_embedding(manifest(), "h", 10)
    for bad in (
        manifest(complete=False),
        manifest(table_hash="other"),
        manifest(rows=5),
        manifest(limit=5),
        manifest(nonfinite={"target": 1, "mean": 0}),
    ):
        with pytest.raises(ValueError):
            P.check_embedding(bad, "h", 10)


def test_feature_matrix_reads_the_rows(tmp_path):
    folder = tmp_path / "m"
    folder.mkdir()
    target = np.arange(30, dtype=np.float32).reshape(10, 3)
    np.save(folder / "target.npy", target)
    np.save(folder / "mean.npy", -target)
    (folder / "manifest.json").write_text(json.dumps(manifest()))
    rows = np.array([7, 2])
    x = P.feature_matrix("m_target", rows, [], tmp_path, "h", 10)
    assert x.dtype == np.float64 and x.tolist() == target[rows].tolist()
    assert (
        P.feature_matrix("m_mean", rows, [], tmp_path, "h", 10).tolist() == (-target[rows]).tolist()
    )
    with pytest.raises(ValueError):
        P.feature_matrix("m_target", rows, [], tmp_path, "other", 10)
    assert P.feature_matrix("onehot", rows, ["AC", "GT"], tmp_path, "h", 10).shape == (2, 8)


# ---------------------------------------------------------------- C selection and the probe


def data(n=600, dim=5, signal=1.0, seed=0):
    rng = np.random.default_rng(seed)
    x = rng.normal(size=(n, dim))
    y = (x[:, 0] * signal + rng.normal(size=n) > 0).astype(int)
    return x, y


def split(x, y):
    third = len(y) // 3
    return {
        "x": {"train": x[:third], "val": x[third : 2 * third], "test": x[2 * third :]},
        "y": {"train": y[:third], "val": y[third : 2 * third], "test": y[2 * third :]},
    }


def test_select_c_extends_down_and_stops_at_the_limit(monkeypatch):
    # val AUROC rises as C falls, so the lowest C always wins and the grid extends to the limit
    monkeypatch.setattr(P, "roc_auc_score", lambda y, s: -float(np.log10(current["C"])))
    current = {}
    real_fit = P.fit

    def fit(x, y, c, max_iter, tol):
        current["C"] = c
        return real_fit(x, y, c, max_iter, tol)

    monkeypatch.setattr(P, "fit", fit)
    x, y = data()
    exponent, _, _, sweep = P.select_c((x, y), (x, y), [-2, -1, 0], [-4, 2], 200, 1e-4)
    assert exponent == -4
    assert sweep["exponent"].tolist() == [-2, -1, 0, -3, -4]
    assert sweep["extension"].tolist() == [False, False, False, True, True]


def test_select_c_extends_up(monkeypatch):
    current = {}
    monkeypatch.setattr(P, "roc_auc_score", lambda y, s: float(np.log10(current["C"])))
    real_fit = P.fit

    def fit(x, y, c, max_iter, tol):
        current["C"] = c
        return real_fit(x, y, c, max_iter, tol)

    monkeypatch.setattr(P, "fit", fit)
    x, y = data()
    exponent, _, _, sweep = P.select_c((x, y), (x, y), [-2, -1, 0], [-4, 2], 200, 1e-4)
    assert exponent == 2 and sweep["exponent"].tolist() == [-2, -1, 0, 1, 2]


def test_select_c_tie_takes_the_smaller_c(monkeypatch):
    monkeypatch.setattr(P, "roc_auc_score", lambda y, s: 0.7)
    x, y = data()
    exponent, _, _, sweep = P.select_c((x, y), (x, y), [-2, -1, 0], [-2, 0], 200, 1e-4)
    assert exponent == -2 and len(sweep) == 3  # at the lower limit: no extension


def test_run_probe_learns_and_scores_test_once():
    x, y = data(n=900, signal=2.0)
    parts = split(x, y)
    metrics, sweep, scores = P.run_probe(parts["x"], parts["y"], SETTINGS)
    assert metrics["converged"] and metrics["refit"] is None
    assert metrics["test_auroc"] > 0.8
    assert scores.shape == (300,)
    assert metrics["n"] == {"train": 300, "val": 300, "test": 300}
    assert metrics["dim"] == 5 and metrics["fits"] == len(sweep)
    assert set(sweep["exponent"]) >= set(SETTINGS["C_exponents"])


def test_run_probe_never_uses_test_to_choose_c():
    x, y = data(n=900, signal=2.0)
    parts = split(x, y)
    first, _, _ = P.run_probe(parts["x"], parts["y"], SETTINGS)
    shuffled = {**parts["y"], "test": np.random.default_rng(5).permutation(parts["y"]["test"])}
    second, _, _ = P.run_probe(parts["x"], shuffled, SETTINGS)
    assert first["C"] == second["C"] and first["val_auroc"] == second["val_auroc"]
    assert first["test_auroc"] != second["test_auroc"]


def test_run_probe_refits_and_withholds_test_when_not_converged(monkeypatch):
    real_fit = P.fit

    def never_converges(x, y, c, max_iter, tol):
        model, record = real_fit(x, y, c, max_iter, tol)
        return model, {**record, "converged": False}

    monkeypatch.setattr(P, "fit", never_converges)
    x, y = data()
    parts = split(x, y)
    metrics, sweep, scores = P.run_probe(parts["x"], parts["y"], SETTINGS)
    assert metrics["refit"] is not None and not metrics["converged"]
    assert metrics["test_auroc"] is None and scores is None
    assert sweep["refit"].fillna(False).astype(bool).sum() == 1


def test_run_probe_refit_that_converges_is_scored(monkeypatch):
    real_fit = P.fit

    def converges_with_more_iterations(x, y, c, max_iter, tol):
        model, record = real_fit(x, y, c, max_iter, tol)
        return model, {**record, "converged": max_iter >= SETTINGS["refit_max_iter"]}

    monkeypatch.setattr(P, "fit", converges_with_more_iterations)
    x, y = data()
    parts = split(x, y)
    metrics, _, scores = P.run_probe(parts["x"], parts["y"], SETTINGS)
    assert metrics["converged"] and metrics["refit"]["converged"]
    assert metrics["test_auroc"] is not None and scores is not None


def test_fit_records_a_convergence_warning():
    x, y = data(dim=20, signal=5.0)
    _, record = P.fit(x, y, 1e4, 2, 1e-12)
    assert not record["converged"] and record["warnings"]
