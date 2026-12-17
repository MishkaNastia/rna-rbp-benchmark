"""Offline checks for the public analysis and the optional per-site scorer."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "analysis"))
import tables
from rescore import point

from verify import verify


def test_archive(monkeypatch, tmp_path):
    monkeypatch.setattr(tables, "OUT", tmp_path)
    verify()
    assert tables.validation().selected_epoch.iloc[:4].tolist() == [3, 4, 4, 3]
    assert len(tables.context()) == 6
    assert {p.name for p in tmp_path.glob("*.csv")} >= {
        "03_transfer_paired.csv",
        "05_music_permutation.csv",
        "05_music_regions_summary.csv",
    }
    assert "05_music_metrics_summary.csv" in {p.name for p in tmp_path.glob("*.csv")}
    assert len(list(tmp_path.glob("*.csv"))) == 11


def test_music_metric_panel(monkeypatch, tmp_path):
    """The saved MuSIC panel agrees with the headline AUROC and with its own summary."""
    import music_metrics

    assert music_metrics.THRESHOLD == tables.MUSIC_THRESHOLD
    per = pd.read_csv(tables.INPUT / "05_music_metrics_per_rbp.csv")
    assert len(per) == 3 * 2 * 63
    # Every RBP's held-out panel is exactly 1:1, so accuracy is balanced accuracy.
    assert (per.n_positives * 2 == per.n_windows).all()
    np.testing.assert_allclose(per.accuracy, per.balanced_accuracy, atol=1e-12)
    assert (per.threshold == 0.5).all()
    head = pd.read_csv(tables.INPUT / "05_music_headline.csv").set_index(["model", "variant"])
    mine = per.groupby(["model", "variant"]).auroc.mean()
    np.testing.assert_allclose(mine, head.auroc[mine.index], atol=1e-6)
    monkeypatch.setattr(tables, "OUT", tmp_path)
    summary = tables.music_panel().set_index(["model", "variant"])
    saved = pd.read_csv(tables.INPUT / "05_music_metrics_summary.csv").set_index(
        ["model", "variant"]
    )
    np.testing.assert_allclose(summary[saved.columns], saved.loc[summary.index], atol=1e-12)


def test_reject_misaligned_panel():
    frame = pd.read_csv(tables.INPUT / "03_transfer_units.csv")
    with pytest.raises(ValueError):
        tables.matched(frame.iloc[1:])


def test_scoring():
    p = np.array([0.2, 0.1, 0.6, 0.4, 0.7, 0.9])
    y = np.array([0, 0, 0, 1, 1, 1])
    frame = pd.DataFrame(
        {"probability": p, "margin": np.log(p / (1 - p)), "prediction": (p >= 0.5).astype(int)}
    )
    values = point(y, frame)
    assert values["auroc"] == pytest.approx(8 / 9)
    assert values["balanced_accuracy"] == pytest.approx(2 / 3)


def test_figures(tmp_path, monkeypatch):
    import figures

    monkeypatch.setattr(figures, "OUT", tmp_path)
    for plot in figures.ALL:
        plot()
    pngs = {p.name for p in tmp_path.glob("*.png")}
    assert {
        "01_validation_mcc.png",
        "02_probing_auroc.png",
        "03_transfer_auroc.png",
        "04_context_auroc.png",
        "05_music_auroc.png",
    } <= pngs
    assert all((tmp_path / n).read_bytes().startswith(b"\x89PNG") for n in pngs)


def test_statistics(tmp_path, monkeypatch):
    import statistical_tests

    monkeypatch.setattr(statistical_tests, "OUT", tmp_path)
    tests = statistical_tests.main().set_index("comparison")
    rna_fm = tests.loc["RNA-FM - one-hot"]
    assert (rna_fm.n, rna_fm.n_positive) == (63, 62)
    assert rna_fm["mean"] == pytest.approx(0.035102, abs=1e-6)
    assert rna_fm.ci_low == pytest.approx(0.0297, abs=1e-4)
    # Holm is applied within each family, so adjusted p-values never fall below raw ones.
    assert (tests.holm_wilcoxon_p >= tests.wilcoxon_p - 1e-15).all()
    # The context tests must agree with the contrasts the experiment code wrote.
    contrasts = pd.read_csv(tables.INPUT / "04_context_contrasts.csv")
    contrasts = contrasts[contrasts.metric == "auroc"].set_index(["experiment", "name"])
    row = tests.loc["context - window"]
    reference = contrasts.loc[("RNA-FM", "context - window")]
    assert row["mean"] == pytest.approx(reference["mean"], abs=1e-12)
    assert row.wilcoxon_p == pytest.approx(reference.wilcoxon_p, rel=1e-5)
    assert {p.name for p in tmp_path.glob("*.csv")} == {
        "06_statistics_paired.csv",
        "06_statistics_associations.csv",
        "06_statistics_heterogeneity.csv",
        "02_probing_delta_per_rbp.csv",
    }


def test_checkpoint_install(tmp_path, monkeypatch):
    import hashlib

    from scripts import download_weights as weights

    calls = []

    def curl(url, path):
        calls.append(url)
        path.write_bytes(b"checkpoint")

    monkeypatch.setattr(weights, "curl", curl)
    digest = hashlib.sha256(b"checkpoint").hexdigest()
    entry = {"name": "head", "dest": "head.pt", "source": {"type": "url", "url": "u"}}
    with pytest.raises(ValueError, match="SHA-256"):
        weights.install(entry | {"sha256": "0" * 64}, tmp_path, None)
    assert not (tmp_path / "head.pt").exists()
    for _ in range(2):
        weights.install(entry | {"sha256": digest}, tmp_path, None)
    assert len(calls) == 2  # the bad attempt and one valid download; the rerun is skipped


def test_manifest_is_complete():
    from scripts import download_weights as weights

    entries = weights.load()
    trained = [e for e in entries.values() if e["trained"]]
    assert len(trained) == 7
    for e in entries.values():
        assert e["source"]["type"] in {"url", "drive", "git", "hf_file", "hf_snapshot", "zenodo"}
        if e["source"]["type"] in {"url", "drive", "hf_file"}:
            assert len(e["sha256"]) == 64
        if "revision" in e["source"] and e["source"]["revision"] != "PENDING":
            assert len(e["source"]["revision"]) == 40
