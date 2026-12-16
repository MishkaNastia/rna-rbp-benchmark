"""Offline checks for the public analysis and the optional per-site scorer."""

import sys
from pathlib import Path
import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "analysis"))
import tables
from verify import verify
from rescore import point


def test_archive(monkeypatch, tmp_path):
    monkeypatch.setattr(tables, "OUT", tmp_path)
    verify()
    assert tables.validation().selected_epoch.iloc[:4].tolist() == [3, 4, 4, 3]
    assert len(tables.context()) == 6
    assert len(list(tmp_path.glob("*.csv"))) == 7


def test_reject_misaligned_panel():
    frame = pd.read_csv(tables.INPUT / "03_transfer_units.csv")
    with pytest.raises(ValueError):
        tables.matched(frame.iloc[1:])


def test_scoring():
    p = np.array([0.2, 0.1, 0.6, 0.4, 0.7, 0.9])
    y = np.array([0, 0, 0, 1, 1, 1])
    frame = pd.DataFrame(
        dict(probability=p, margin=np.log(p / (1 - p)), prediction=(p >= 0.5).astype(int))
    )
    values = point(y, frame)
    assert values["auroc"] == pytest.approx(8 / 9)
    assert values["balanced_accuracy"] == pytest.approx(2 / 3)


def test_figures(tmp_path, monkeypatch):
    import figures

    monkeypatch.setattr(tables, "OUT", tmp_path)
    monkeypatch.setattr(figures, "OUT", tmp_path)
    for plot in (figures.fig1, figures.fig2, figures.fig3, figures.fig4):
        plot()
    expected = {"01_validation.png", "02_probing.png", "03_transfer.png", "04_context.png"}
    assert {p.name for p in tmp_path.glob("*.png")} == expected
    for name in expected:
        assert (tmp_path / name).read_bytes().startswith(b"\x89PNG\r\n\x1a\n")


def test_checkpoint_install(tmp_path, monkeypatch):
    import hashlib
    from scripts import download_weights as weights

    calls = []

    def fetch(url, path):
        calls.append(url)
        path.write_bytes(b"checkpoint")

    monkeypatch.setattr(weights, "fetch", fetch)
    digest = hashlib.sha256(b"checkpoint").hexdigest()
    target = tmp_path / "head.pt"
    with pytest.raises(ValueError, match="SHA-256"):
        weights.install("bad", target, "0" * 64)
    assert not target.exists()
    for _ in range(2):
        weights.install("valid", target, digest)
    assert calls == ["bad", "valid"]
    assert len(weights.manifest("checkpoints")) == 4
