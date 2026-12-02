import pandas as pd
import pytest

from src.data import add_binary_label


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
