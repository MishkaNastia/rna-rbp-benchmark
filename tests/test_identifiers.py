"""Step 7: stable site and sequence identifiers (`add_identifiers`) and duplicate reports."""

import hashlib
import json
import os
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

from src.data import (
    SITE_ID_FIELDS,
    SITE_ID_SCHEME,
    add_binary_label,
    add_experiment_metadata,
    add_identifiers,
    add_windows,
    duplicate_summary,
    explode_windows,
    find_duplicate_observations,
    find_identical_windows,
    find_shared_genomic_sites,
    make_site_id,
    site_id_payload,
)
from tests.helpers import W, make_rows

PATH = "clip_processed/eCLIP_HepG2/AUH/rep2_train.parquet"
VALUES = ["ENSG00000116731.23", 55666, "chr1", 13755853, 13755854, "+", "AUH", "HepG2", 1, "train"]
#: site_id of VALUES. Pinned: if this changes, every stored ID changes (bump SITE_ID_SCHEME).
GOLDEN = "a235eee700d049283671e388ab628521018f0144dc03461e1a1f2e0305b72d8e"


def sites_for(radius: int = W) -> pd.DataFrame:
    """Synthetic site table after steps 3-6 for window radius ``radius``."""
    windowed = add_windows(make_rows(), radius)
    return add_experiment_metadata(add_binary_label(explode_windows(windowed).sites), PATH)


@pytest.fixture
def sites() -> pd.DataFrame:
    return sites_for()


# Determinism


def test_site_id_is_sha256_of_documented_payload() -> None:
    payload = json.dumps([SITE_ID_SCHEME, *VALUES], separators=(",", ":"))
    assert site_id_payload(VALUES) == payload
    assert make_site_id(VALUES) == hashlib.sha256(payload.encode()).hexdigest() == GOLDEN


def test_numpy_scalars_give_the_same_id() -> None:
    numpy_values = [np.str_(v) if isinstance(v, str) else np.int64(v) for v in VALUES]
    assert make_site_id(numpy_values) == GOLDEN


def test_same_ids_on_repeated_calls(sites: pd.DataFrame) -> None:
    first, second = add_identifiers(sites), add_identifiers(sites)
    pd.testing.assert_frame_equal(first, second)


@pytest.mark.parametrize("seed", ["0", "1", "4242"])
def test_same_id_in_new_processes_with_any_hash_seed(seed: str) -> None:
    code = f"from src.data import make_site_id; print(make_site_id({VALUES!r}))"
    env = {**os.environ, "PYTHONHASHSEED": seed}
    out = subprocess.run(
        [sys.executable, "-c", code], env=env, capture_output=True, text=True, check=True
    )
    assert out.stdout.strip() == GOLDEN


# Uniqueness


def test_distinct_observations_get_distinct_ids(sites: pd.DataFrame) -> None:
    out = add_identifiers(sites)
    assert not sites.duplicated(list(SITE_ID_FIELDS)).any()
    assert out["site_id"].is_unique
    assert out["site_id"].str.fullmatch(r"[0-9a-f]{64}").all()


def test_no_collisions_on_many_observations() -> None:
    ids = {
        make_site_id(["g", pos, "chr1", 1000 + pos, 1001 + pos, "+", "AUH", "HepG2", 1, "train"])
        for pos in range(20_000)
    }
    assert len(ids) == 20_000


def test_values_that_concatenate_alike_get_distinct_ids() -> None:
    a = ["g1", 12, "chr1", 5, 6, "+", "AUH", "HepG2", 1, "train"]
    b = ["g11", 2, "chr1", 5, 6, "+", "AUH", "HepG2", 1, "train"]
    assert make_site_id(a) != make_site_id(b)


# Independence from row order, index, window size and sequence


def test_independent_of_row_order(sites: pd.DataFrame) -> None:
    out = add_identifiers(sites)
    shuffled = add_identifiers(sites.sample(frac=1, random_state=1))
    pd.testing.assert_series_equal(shuffled["site_id"].sort_index(), out["site_id"])


def test_independent_of_index(sites: pd.DataFrame) -> None:
    out = add_identifiers(sites)
    reindexed = add_identifiers(sites.set_axis(range(500, 500 + len(sites))))
    assert reindexed["site_id"].tolist() == out["site_id"].tolist()


def test_same_site_id_but_new_seq_id_for_another_window_size() -> None:
    small, large = add_identifiers(sites_for(W)), add_identifiers(sites_for(W + 2))
    both = small.merge(large, on=list(SITE_ID_FIELDS), suffixes=("_small", "_large"))
    assert len(both) == len(small) == len(large)
    assert (both["site_id_small"] == both["site_id_large"]).all()
    assert (both["seq_id_small"] != both["seq_id_large"]).all()
    assert both["seq_id_small"].str.endswith(f"_L{2 * W + 1}").all()
    assert both["seq_id_large"].str.endswith(f"_L{2 * W + 5}").all()


def test_columns_outside_the_identity_do_not_change_site_id(sites: pd.DataFrame) -> None:
    changed = sites.assign(
        seq="A" * 7,
        clip_index=0,
        window=99,
        length=199,
        region_col="CDS",
        is_crosslinked=~sites["is_crosslinked"],
        label=1 - sites["label"],
    )
    assert (
        add_identifiers(changed)["site_id"].tolist() == add_identifiers(sites)["site_id"].tolist()
    )


# Distinction between experimental observations


@pytest.mark.parametrize("field", SITE_ID_FIELDS)
def test_every_identity_field_changes_site_id(field: str) -> None:
    other = list(VALUES)
    i = SITE_ID_FIELDS.index(field)
    other[i] = other[i] + 1 if isinstance(other[i], int) else other[i] + "x"
    assert make_site_id(other) != GOLDEN


@pytest.mark.parametrize(
    ("column", "value"), [("replicate", 1), ("split", "val"), ("cell_line", "K562"), ("RBP", "QKI")]
)
def test_same_site_in_another_experiment_gets_another_id(
    sites: pd.DataFrame, column: str, value: object
) -> None:
    ids = set(add_identifiers(sites)["site_id"])
    other = set(add_identifiers(sites.assign(**{column: value}))["site_id"])
    assert not ids & other


# Missing metadata and wrong types


@pytest.mark.parametrize("column", ["cell_line", "replicate", "split", "length"])
def test_missing_column_raises(sites: pd.DataFrame, column: str) -> None:
    with pytest.raises(ValueError, match=rf"Missing columns for identifiers: \['{column}'\]"):
        add_identifiers(sites.drop(columns=column))


def test_missing_values_raise(sites: pd.DataFrame) -> None:
    missing = sites.copy()
    missing.loc[0, "split"] = None
    with pytest.raises(ValueError, match=r"Missing values in identifier columns: \{'split': 1\}"):
        add_identifiers(missing)
    no_replicate = sites.assign(replicate=sites["replicate"].astype("float64"))
    no_replicate.loc[1, "replicate"] = np.nan
    with pytest.raises(ValueError, match=r"\{'replicate': 1\}"):
        add_identifiers(no_replicate)


@pytest.mark.parametrize(
    ("column", "value", "message"),
    [
        ("pos_col", 1.0, "pos_col must be an integer, got float"),
        ("replicate", "2", "replicate must be an integer, got str"),
        ("replicate", True, "replicate must be an integer, got bool"),
        ("cell_line", 3, "cell_line must be a string, got int"),
    ],
)
def test_wrong_types_raise(sites: pd.DataFrame, column: str, value: object, message: str) -> None:
    with pytest.raises(TypeError, match=message):
        add_identifiers(sites.assign(**{column: value}))


def test_does_not_overwrite_existing_ids(sites: pd.DataFrame) -> None:
    with pytest.raises(ValueError, match=r"already present, not overwritten: \['site_id'\]"):
        add_identifiers(sites.assign(site_id="x"))


# Duplicate detection (reported, never removed)


def test_duplicate_observations_are_kept_and_reported(sites: pd.DataFrame) -> None:
    doubled = pd.concat([sites, sites.iloc[[0, 3]]], ignore_index=True)
    out = add_identifiers(doubled)
    assert len(out) == len(doubled)

    duplicates = find_duplicate_observations(out)
    assert len(duplicates) == 4
    assert set(duplicates["n_copies"]) == {2}
    assert duplicates["site_id"].nunique() == 2
    assert duplicates.groupby("site_id")["seq_id"].nunique().eq(1).all()

    summary = duplicate_summary(out)
    assert summary["duplicate observations: rows"] == 4
    assert summary["duplicate observations: site_ids"] == 2
    assert summary["duplicate observations: conflicting labels"] == 0


def test_duplicate_with_conflicting_label_is_reported(sites: pd.DataFrame) -> None:
    copy = sites.iloc[[0]].assign(label=1 - sites["label"].iloc[0])
    out = add_identifiers(pd.concat([sites, copy], ignore_index=True))
    assert duplicate_summary(out)["duplicate observations: conflicting labels"] == 1


def test_shared_genomic_site_in_two_genes_is_reported(sites: pd.DataFrame) -> None:
    other_gene = sites.iloc[[0]].assign(gene_id="g9", pos_col=sites["pos_col"].iloc[0] + 7)
    out = add_identifiers(pd.concat([sites, other_gene], ignore_index=True))

    shared = find_shared_genomic_sites(out)
    assert len(shared) == 2
    assert set(shared["gene_id"]) == {sites["gene_id"].iloc[0], "g9"}
    assert shared["site_id"].nunique() == 2
    assert set(shared["n_genes"]) == {2}
    assert find_duplicate_observations(out).empty

    summary = duplicate_summary(out)
    assert summary["shared genomic sites: sites"] == 1
    assert summary["shared genomic sites: rows"] == 2
    assert summary["shared genomic sites: conflicting labels"] == 0
    assert summary["shared genomic sites: different windows"] == 0


def test_no_duplicates_reported_for_a_clean_table(sites: pd.DataFrame) -> None:
    out = add_identifiers(sites)
    assert find_duplicate_observations(out).empty
    assert find_shared_genomic_sites(out).empty
    summary = duplicate_summary(out)
    assert summary["rows"] == summary["distinct site_id"] == len(sites)


# Row counts and existing columns


def test_row_count_and_existing_columns_unchanged(sites: pd.DataFrame) -> None:
    before = sites.copy()
    out = add_identifiers(sites)
    assert len(out) == len(sites)
    assert list(out.columns) == [*sites.columns, "site_id", "seq_id"]
    pd.testing.assert_frame_equal(out[list(sites.columns)], sites)
    pd.testing.assert_frame_equal(sites, before)
    assert str(out["site_id"].dtype) == str(out["seq_id"].dtype) == "str"


def test_seq_id_is_site_id_and_length(sites: pd.DataFrame) -> None:
    out = add_identifiers(sites)
    assert (out["seq_id"] == out["site_id"] + f"_L{2 * W + 1}").all()


def test_empty_table(sites: pd.DataFrame) -> None:
    out = add_identifiers(sites.iloc[:0])
    assert len(out) == 0
    assert list(out.columns)[-2:] == ["site_id", "seq_id"]


# Review additions: the ID column against the definition, every field in a table


def test_site_id_column_matches_the_documented_definition(sites: pd.DataFrame) -> None:
    ints = {"pos_col", "start_col", "end_col", "replicate"}
    expected = [
        hashlib.sha256(
            json.dumps(
                [SITE_ID_SCHEME, *[int(r[f]) if f in ints else str(r[f]) for f in SITE_ID_FIELDS]],
                separators=(",", ":"),
            ).encode("ascii")
        ).hexdigest()
        for r in sites.to_dict("records")
    ]
    assert add_identifiers(sites)["site_id"].tolist() == expected


@pytest.mark.parametrize("field", SITE_ID_FIELDS)
def test_every_identity_field_changes_the_id_in_a_table(sites: pd.DataFrame, field: str) -> None:
    changed = sites.copy()
    value = changed.at[0, field]
    changed.at[0, field] = (
        value + 1 if field in {"pos_col", "start_col", "end_col", "replicate"} else value + "x"
    )
    before, after = add_identifiers(sites), add_identifiers(changed)
    assert after.at[0, "site_id"] != before.at[0, "site_id"]
    assert after.at[0, "seq_id"] != before.at[0, "seq_id"]
    assert after["site_id"].iloc[1:].tolist() == before["site_id"].iloc[1:].tolist()


def test_exact_duplicates_are_not_shared_genomic_sites(sites: pd.DataFrame) -> None:
    out = add_identifiers(pd.concat([sites, sites.iloc[[0]]], ignore_index=True))
    assert find_shared_genomic_sites(out).empty
    summary = duplicate_summary(out)
    assert summary["duplicate observations: rows"] == 2
    assert summary["shared genomic sites: rows"] == 0


def test_identical_windows(sites: pd.DataFrame) -> None:
    out = add_identifiers(sites)
    identical = find_identical_windows(out)
    # At L=7, g1 sites 0 (positive) and 1 (negative) share seq[0:7]; 19 and 17 share seq[13:20]
    assert len(identical) == 2
    assert identical["conflicting"].all() and (identical["copies"] == 2).all()
    summary = duplicate_summary(out)
    assert summary["identical windows: rows"] == 4
    assert summary["identical windows: conflicting labels"] == 2
    # The same observation twice is a duplicate observation, not an identical window
    doubled = add_identifiers(
        pd.concat([sites, sites.iloc[[1]]], ignore_index=True)
    )  # pos 10: unique window
    assert len(find_identical_windows(doubled)) == 2
    assert len(find_identical_windows(doubled.drop(columns="site_id"))) == 3
