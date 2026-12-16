"""Step 6: experimental metadata from the source path (`add_experiment_metadata`)."""

from pathlib import Path

import pandas as pd
import pytest

from src.data import (
    METADATA_DTYPES,
    add_binary_label,
    add_experiment_metadata,
    add_windows,
    explode_windows,
    parse_split_path,
)
from tests.helpers import W, make_rows

PATH = "clip_processed/eCLIP_HepG2/AUH/rep2_train.parquet"


@pytest.fixture
def sites() -> pd.DataFrame:
    """Site table after step 5, all sites of RBP AUH."""
    return add_binary_label(explode_windows(add_windows(make_rows(), W)).sites)


def test_adds_path_metadata(sites: pd.DataFrame) -> None:
    out = add_experiment_metadata(sites, PATH)
    assert set(out["cell_line"]) == {"HepG2"}
    assert set(out["replicate"]) == {2}
    assert set(out["split"]) == {"train"}


def test_accepts_parsed_info(sites: pd.DataFrame) -> None:
    from_path = add_experiment_metadata(sites, Path(PATH))
    from_info = add_experiment_metadata(sites, parse_split_path(PATH))
    pd.testing.assert_frame_equal(from_path, from_info)


def test_dtypes(sites: pd.DataFrame) -> None:
    out = add_experiment_metadata(sites, PATH)
    assert {col: str(out[col].dtype) for col in METADATA_DTYPES} == METADATA_DTYPES


def test_no_missing_values(sites: pd.DataFrame) -> None:
    out = add_experiment_metadata(sites, PATH)
    assert not out[list(METADATA_DTYPES)].isna().any().any()


def test_row_count_and_existing_columns_unchanged(sites: pd.DataFrame) -> None:
    before = sites.copy()
    out = add_experiment_metadata(sites, PATH)
    assert len(out) == len(sites)
    assert list(out.columns) == [*sites.columns, "cell_line", "replicate", "split"]
    pd.testing.assert_frame_equal(out[list(sites.columns)], sites)
    pd.testing.assert_frame_equal(sites, before)  # input not modified


def test_empty_site_table(sites: pd.DataFrame) -> None:
    out = add_experiment_metadata(sites.iloc[:0], PATH)
    assert len(out) == 0
    assert list(out.columns)[-3:] == ["cell_line", "replicate", "split"]


def test_rbp_mismatch_raises(sites: pd.DataFrame) -> None:
    with pytest.raises(ValueError, match=r"have RBP \['AUH'\], but the path says 'QKI'"):
        add_experiment_metadata(sites, "clip_processed/eCLIP_HepG2/QKI/rep2_train.parquet")
    mixed = sites.copy()
    mixed.loc[0, "RBP"] = "FUS"
    with pytest.raises(ValueError, match=r"1 sites have RBP \['FUS'\]"):
        add_experiment_metadata(mixed, PATH)


def test_missing_rbp_raises(sites: pd.DataFrame) -> None:
    missing = sites.copy()
    missing.loc[0, "RBP"] = None
    with pytest.raises(ValueError, match="1 sites have no 'RBP' value"):
        add_experiment_metadata(missing, PATH)


def test_invalid_path_raises(sites: pd.DataFrame) -> None:
    with pytest.raises(ValueError, match="split file name"):
        add_experiment_metadata(sites, "clip_processed/eCLIP_HepG2/AUH/train.parquet")


def test_does_not_overwrite_existing_columns(sites: pd.DataFrame) -> None:
    with pytest.raises(ValueError, match=r"already present, not overwritten: \['split'\]"):
        add_experiment_metadata(sites.assign(split="val"), PATH)


def test_true_is_one_false_is_zero() -> None:
    sites = pd.DataFrame({"gene_id": ["a", "b", "c"], "is_crosslinked": [True, False, True]})
    out = add_binary_label(sites)
    assert out["label"].tolist() == [1, 0, 1]
    assert out["label"].dtype == "int64"
    pd.testing.assert_frame_equal(out.drop(columns="label"), sites)
    assert "label" not in sites.columns


@pytest.mark.parametrize("values", [[1, 0, 1], [True, None, False], ["True", "False", "True"]])
def test_rejects_non_boolean(values: list) -> None:
    with pytest.raises(ValueError, match="boolean"):
        add_binary_label(pd.DataFrame({"is_crosslinked": values}))
