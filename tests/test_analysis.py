"""Descriptive tables of a sequence set (`src.analysis.sequences`)."""

import pandas as pd
import pytest

from src.analysis import sequences as an


@pytest.fixture
def sites() -> pd.DataFrame:
    """Six sites in two files; two identical windows with conflicting labels in file 1."""
    return pd.DataFrame(
        {
            "cell_line": ["HepG2", "HepG2", "HepG2", "HepG2", "K562", "K562"],
            "RBP": ["AUH", "AUH", "AUH", "AUH", "AUH", "AUH"],
            "replicate": [1, 1, 1, 1, 1, 1],
            "label": [1, 0, 1, 0, 1, 0],
            "region_col": ["intron", "intron", "CDS", "intron", "intron", "CDS"],
            "seq": ["ACGTA", "ACGTA", "NNGTA", "CCCCC", "ACGTA", "GGGGT"],
            "clip_index": [2, 2, 0, 4, 2, 1],
            "window": [2, 2, 2, 2, 2, 2],
        }
    )


def test_experiment_counts(sites: pd.DataFrame) -> None:
    table = an.experiment_counts(sites)
    assert table.loc[("HepG2", "AUH", 1)].tolist() == [4, 2, 2, 0.5]
    assert table.loc[("K562", "AUH", 1), "sites"] == 2


def test_rbp_overview(sites: pd.DataFrame) -> None:
    table = an.rbp_overview(sites)
    assert table.loc["AUH", ("HepG2", 1)] == 4
    assert table.loc["AUH", "All"] == 6


def test_label_distribution(sites: pd.DataFrame) -> None:
    table = an.label_distribution(sites)
    assert table.loc["all", ["sites", "positives", "negatives"]].tolist() == [6, 3, 3]
    assert table.loc["K562", "positive_fraction"] == 0.5


def test_region_distribution(sites: pd.DataFrame) -> None:
    table = an.region_distribution(sites)
    assert table.loc["intron", ["positives", "negatives"]].tolist() == [2, 2]
    assert table["% of positives"].sum() == pytest.approx(100)


def test_nucleotide_composition(sites: pd.DataFrame) -> None:
    table = an.nucleotide_composition(sites)
    assert table.loc["all"].sum() == pytest.approx(1)
    assert table.loc["positives", "N"] == pytest.approx(2 / 15)
    assert table.loc["negatives", "C"] == pytest.approx(6 / 15)
    assert table.loc["all", "other"] == 0


def test_ambiguous_summary(sites: pd.DataFrame) -> None:
    table = an.ambiguous_summary(sites)
    assert table.loc["positives", ["windows with N", "N letters", "N at the site"]].tolist() == [
        1,
        2,
        1,
    ]
    assert table.loc["negatives", "windows with N"] == 0
    assert table["sites"].dtype == "int64"


def test_clip_position_distribution(sites: pd.DataFrame) -> None:
    table = an.clip_position_distribution(sites)
    assert table.loc[0].tolist() == [2, 1]
    assert table.loc[-2, "positives"] == 1 and table.loc[2, "negatives"] == 1


def test_exclusion_summary() -> None:
    summary = pd.DataFrame(
        {
            "cell_line": ["HepG2", "K562"],
            "input rows": [10, 20],
            "rows without sites (removed)": [2, 4],
            "sites": [100, 50],
            "sites without window (removed)": [1, 0],
            "final sites": [99, 50],
        }
    )
    table = an.exclusion_summary(summary)
    assert table.loc["all", ["files", "sites", "final sites"]].tolist() == [2, 150, 149]
    assert table.loc["HepG2", "% sites removed"] == pytest.approx(1)


def test_identical_sequence_summary(sites: pd.DataFrame) -> None:
    summary = an.identical_sequence_summary(sites)
    assert summary.loc[
        "within a source file", ["repeated sequences", "conflicting sequences"]
    ].tolist() == [1, 1]
    assert summary.loc["whole table", "sites in repeats"] == 3
    assert summary.loc["whole table", "conflicting sequences"] == 1
