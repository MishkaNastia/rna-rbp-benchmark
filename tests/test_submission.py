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
    assert len(list(tmp_path.glob("*/*.csv"))) == 11


def test_reject_misaligned_panel():
    frame = pd.read_csv(tables.ARCHIVE / "transfer/matched.csv")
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
