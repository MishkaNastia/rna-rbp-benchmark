"""The step checks pass on correct synthetic data and flag broken data."""

from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from src.data import (
    add_binary_label,
    add_experiment_metadata,
    add_identifiers,
    add_windows,
    arrow_schema,
    check_clean_rows,
    check_experiment_metadata,
    check_files_unchanged,
    check_identifiers,
    check_ids_across_windows,
    check_input_rows,
    check_labels,
    check_processed_files,
    check_same_sites,
    check_sequence_files,
    check_window_sites,
    check_windows,
    clean_gene_rows,
    explode_windows,
    file_fingerprints,
    parse_split_path,
    process_files,
    require_checks,
    write_site_tables,
)
from src.data.sequence_set import rbp_files
from tests.helpers import SEQS, L, W, make_input_rows, write_split_file

DROP = [
    "utr3_coordinates",
    "utr5_coordinates",
    "exon_coordinates",
    "intron_coordinates",
    "full_coordinates",
]


def failed(checks: dict[str, bool]) -> list[str]:
    return [name for name, passed in checks.items() if not passed]


@pytest.fixture
def raw() -> pd.DataFrame:
    return make_input_rows()


@pytest.fixture
def clean(raw: pd.DataFrame) -> pd.DataFrame:
    return clean_gene_rows(raw, DROP)


@pytest.fixture
def windowed(clean: pd.DataFrame) -> pd.DataFrame:
    return add_windows(clean, W)


def with_first_site(rows: pd.DataFrame, **entries: object) -> pd.DataFrame:
    """Copy of ``rows`` with the list entries of the first site of row 0 replaced."""
    edited = rows.copy()
    for col, value in entries.items():
        edited.at[0, col] = [value, *rows.at[0, col][1:]]
    return edited


def test_require_checks() -> None:
    require_checks({"a": True, "b": True})
    with pytest.raises(ValueError, match=r"1 check\(s\) failed: \['b'\]"):
        require_checks({"a": True, "b": False})


def test_check_input_rows(raw: pd.DataFrame) -> None:
    assert failed(check_input_rows(raw)) == []

    broken = raw.copy()
    broken.at[0, "is_crosslinked"] = [True, False, True]
    broken.at[2, "pos_col"] = [99]
    assert failed(check_input_rows(broken)) == [
        "each row all positive, all negative or empty",
        "pos_col inside seq_col",
    ]
    assert failed(check_input_rows(raw.iloc[:5])) == ["two rows per gene"]
    assert failed(check_input_rows(raw.drop(columns="RBP"))) == ["rbpkit columns present"]

    no_id = raw.copy()
    no_id.loc[0, "gene_id"] = None
    assert failed(check_input_rows(no_id)) == ["gene_id never missing", "two rows per gene"]
    no_seq = raw.copy()
    no_seq.loc[raw["gene_id"].eq("g3"), "seq_col"] = ""  # both rows of the gene without sites
    assert failed(check_input_rows(no_seq)) == ["seq_col non-empty in every row"]
    other_seq = raw.copy()
    other_seq.at[1, "seq_col"] = SEQS["g1"][::-1]  # same length: every position still fits
    assert failed(check_input_rows(other_seq)) == ["same seq_col in both rows of a gene"]


def test_check_clean_rows(raw: pd.DataFrame, clean: pd.DataFrame) -> None:
    assert failed(check_clean_rows(raw, clean, DROP)) == []

    changed = clean.copy()
    changed.at[0, "gene_id"] = "other"
    assert failed(check_clean_rows(raw, changed, DROP)) == [
        "other columns, values and dtypes unchanged"
    ]
    # Wrong rows removed, but as many as there are empty rows
    kept_empty = raw[raw["gene_id"] != "g2"].drop(columns=DROP).reset_index(drop=True)
    assert failed(check_clean_rows(raw, kept_empty, DROP)) == [
        "no row with empty pos_col",
        "other columns, values and dtypes unchanged",
    ]
    # Rows without sites kept
    assert failed(check_clean_rows(raw, raw.drop(columns=DROP), DROP)) == [
        "no row with empty pos_col",
        "removed rows = rows with empty pos_col",
        "other columns, values and dtypes unchanged",
    ]
    not_dropped = raw[raw["gene_id"] != "g3"].reset_index(drop=True)
    assert failed(check_clean_rows(raw, not_dropped, DROP)) == [
        "drop_columns removed",
        "other columns, values and dtypes unchanged",
    ]
    # Misaligned site lists passed on instead of rejected
    misaligned = raw.copy()
    misaligned.at[0, "region_col"] = ["intron"]
    passed_on = misaligned[misaligned["gene_id"] != "g3"].drop(columns=DROP).reset_index(drop=True)
    assert failed(check_clean_rows(misaligned, passed_on, DROP)) == [
        "site lists aligned in every row"
    ]
    # Index not reset: visible when the removed rows come first
    empty_first = raw.iloc[::-1].reset_index(drop=True)
    not_reset = empty_first[empty_first["gene_id"] != "g3"].drop(columns=DROP)
    assert failed(check_clean_rows(empty_first, not_reset, DROP)) == [
        "other columns, values and dtypes unchanged",
        "index 0..n-1",
    ]


def test_check_windows(windowed: pd.DataFrame) -> None:
    assert failed(check_windows(windowed, W)) == []

    shifted = windowed.copy()
    shifted.at[0, "clip_index"] = [c + 1 for c in shifted.at[0, "clip_index"]]
    assert failed(check_windows(shifted, W)) == [
        "clip_index in [0, length)",
        "window[clip_index] = seq_col[pos_col]",
        "window = seq_col[pos - clip_index : + length]",
    ]
    # Checked against the wrong radius: lengths and slices no longer match
    assert failed(check_windows(windowed, W + 1)) == [
        "window = W and length = 2W + 1 in every row",
        "every window has the requested length",
        "window = seq_col[pos - clip_index : + length]",
    ]
    # No window for a site of a 20-nt gene
    lost = with_first_site(windowed, seq=None, clip_index=None)
    assert failed(check_windows(lost, W)) == ["None only where the gene is shorter than length"]


def test_check_window_sites(windowed: pd.DataFrame) -> None:
    result = explode_windows(windowed)
    assert failed(check_window_sites(windowed, result)) == []

    swapped = result.sites.copy()
    positive, negative = (
        swapped.index[swapped["is_crosslinked"]][0],
        swapped.index[~swapped["is_crosslinked"]][0],
    )
    swapped.loc[[positive, negative], "is_crosslinked"] = [False, True]
    broken = type(result)(sites=swapped, invalid=result.invalid)
    assert failed(check_window_sites(windowed, broken)) == [
        "every site equals its list entries",
        "labels preserved",
    ]
    lost = type(result)(sites=result.sites.iloc[1:], invalid=result.invalid)
    assert "sites + invalid = sum of pos_col lengths" in failed(check_window_sites(windowed, lost))

    # Sites without a window not recorded
    unrecorded = type(result)(sites=result.sites, invalid=result.invalid.iloc[:0])
    assert failed(check_window_sites(windowed, unrecorded)) == [
        "sites + invalid = sum of pos_col lengths",
        "invalid = sites without a window",
    ]
    # Gene sequence repeated on every site
    assert failed(check_window_sites(windowed, explode_windows(windowed, drop_columns=()))) == [
        "seq_col dropped, other columns kept in order",
        "every site equals its list entries",
        "metadata repeated on every site",
    ]
    other_gene = result.sites.copy()
    other_gene.loc[0, "dataset"] = "B"  # gene-level value of g2 on a site of g1
    broken = type(result)(sites=other_gene, invalid=result.invalid)
    assert failed(check_window_sites(windowed, broken)) == ["metadata repeated on every site"]
    # Object columns, as explode leaves them
    as_object = result.sites.astype({"pos_col": object, "clip_index": object})
    broken = type(result)(sites=as_object, invalid=result.invalid)
    assert failed(check_window_sites(windowed, broken)) == ["dtypes restored"]
    # Short gene first: without reset_index the kept sites keep their exploded index 2..7
    short_first = windowed.iloc[::-1]
    exploded = explode_windows(short_first)
    not_reset = exploded.sites.set_axis(exploded.sites.index + len(exploded.invalid))
    broken = type(result)(sites=not_reset, invalid=exploded.invalid)
    assert failed(check_window_sites(short_first, broken)) == ["index 0..n-1"]


@pytest.mark.parametrize(
    ("entries", "expected"),
    [
        # No window for a site of a 20-nt gene: recorded as invalid
        ({"seq": None, "clip_index": None}, ["invalid only where the gene is shorter than length"]),
        # Window one nucleotide short
        ({"seq": SEQS["g1"][: L - 1]}, ["seq length = length"]),
        # clip_index - length: window[-L] is still the site's base
        ({"clip_index": -L}, ["clip_index in [0, length)"]),
        # Window cut one nucleotide too far right
        ({"seq": SEQS["g1"][1 : L + 1]}, ["seq[clip_index] = seq_col[pos_col]"]),
    ],
)
def test_check_window_sites_rechecks_windows(
    windowed: pd.DataFrame, entries: dict[str, object], expected: list[str]
) -> None:
    """A broken window of the first site (pos 0 of g1), exploded as is, is caught on the sites."""
    rows = with_first_site(windowed, **entries)
    assert failed(check_window_sites(rows, explode_windows(rows))) == expected


def test_check_labels(windowed: pd.DataFrame) -> None:
    sites = add_binary_label(explode_windows(windowed).sites)
    assert failed(check_labels(sites)) == []

    flipped = sites.assign(label=1 - sites["label"])
    assert failed(check_labels(flipped)) == ["label = 1 exactly where is_crosslinked"]
    assert "label is int64" in failed(check_labels(sites.assign(label=sites["label"] * 1.0)))
    signed = sites.assign(label=2 * sites["label"] - 1)  # -1/1 instead of 0/1
    assert failed(check_labels(signed)) == [
        "label only 0 or 1",
        "label = 1 exactly where is_crosslinked",
    ]


def test_check_experiment_metadata(windowed: pd.DataFrame) -> None:
    path = "clip_processed/eCLIP_HepG2/AUH/rep2_train.parquet"
    info = parse_split_path(path)
    before = add_binary_label(explode_windows(windowed).sites)
    after = add_experiment_metadata(before, info)
    assert failed(check_experiment_metadata(before, after, info)) == []

    wrong_split = after.assign(split="val")
    assert failed(check_experiment_metadata(before, wrong_split, info)) == [
        "split = 'train' on every row"
    ]
    changed = after.copy()
    changed.loc[0, "seq"] = "A" * 7
    assert failed(check_experiment_metadata(before, changed, info)) == [
        "existing columns, values and dtypes unchanged"
    ]
    assert failed(check_experiment_metadata(before, after.iloc[1:], info)) == [
        "row count unchanged",
        "existing columns, values and dtypes unchanged",
    ]
    other = parse_split_path("clip_processed/eCLIP_K562/QKI/rep2_train.parquet")
    assert failed(check_experiment_metadata(before, after, other)) == [
        "RBP = protein folder of the path",
        "cell_line = 'K562' on every row",
    ]
    rep1 = parse_split_path("clip_processed/eCLIP_HepG2/AUH/rep1_train.parquet")
    assert failed(check_experiment_metadata(before, after, rep1)) == ["replicate = 1 on every row"]
    missing = after.copy()
    missing.loc[0, "cell_line"] = None
    assert failed(check_experiment_metadata(before, missing, info)) == [
        "no missing values in new columns",
        "cell_line = 'HepG2' on every row",
    ]
    # Replicate kept as text from the file name
    as_text = after.assign(replicate=after["replicate"].astype(str))
    assert failed(check_experiment_metadata(before, as_text, info)) == [
        "new column dtypes (str, int64, str)",
        "replicate = 2 on every row",
    ]
    assert failed(check_experiment_metadata(before, after.drop(columns="split"), info)) == [
        "cell_line, replicate, split appended"
    ]


def site_table(
    clean: pd.DataFrame,
    radius: int,
    path: str = "clip_processed/eCLIP_HepG2/AUH/rep2_train.parquet",
) -> pd.DataFrame:
    """Steps 3-6 on the synthetic rows, as if read from ``path``."""
    sites = add_binary_label(explode_windows(add_windows(clean, radius)).sites)
    return add_experiment_metadata(sites, path)


def test_check_identifiers(clean: pd.DataFrame) -> None:
    before = site_table(clean, W)
    after = add_identifiers(before)
    assert failed(check_identifiers(before, after)) == []

    wrong_seq_id = after.copy()
    wrong_seq_id.loc[0, "seq_id"] = wrong_seq_id.loc[0, "site_id"] + "_L999"
    assert failed(check_identifiers(before, wrong_seq_id)) == ["seq_id = site_id + '_L' + length"]

    collision = after.copy()
    collision.loc[1, ["site_id", "seq_id"]] = collision.loc[0, ["site_id", "seq_id"]].to_numpy()
    assert failed(check_identifiers(before, collision)) == [
        "different observations -> different site_id",
        "site_id = SHA-256 of the identity fields (independent, rows reversed)",
    ]
    short = after.assign(site_id=after["site_id"].str[:16])
    assert "site_id = 64 lowercase hex characters" in failed(check_identifiers(before, short))
    assert failed(check_identifiers(before, after.iloc[1:])) == [
        "row count unchanged",
        "existing columns, values and dtypes unchanged",
        "site_id = SHA-256 of the identity fields (independent, rows reversed)",
    ]
    # A consistent but wrong hash: right format, wrong definition
    wrong_hash = after.assign(site_id=after["site_id"].str[::-1])
    wrong_hash["seq_id"] = wrong_hash["site_id"] + "_L7"
    assert failed(check_identifiers(before, wrong_hash)) == [
        "site_id = SHA-256 of the identity fields (independent, rows reversed)"
    ]
    # The same observation twice with two different IDs
    doubled = pd.concat([before, before.iloc[[0]]], ignore_index=True)
    two_ids = add_identifiers(doubled)
    two_ids.loc[len(doubled) - 1, ["site_id", "seq_id"]] = ["f" * 64, "f" * 64 + "_L7"]
    assert "same observation -> same site_id" in failed(check_identifiers(doubled, two_ids))
    no_id = after.copy()
    no_id.loc[0, "seq_id"] = None
    assert "no missing site_id or seq_id" in failed(check_identifiers(before, no_id))
    as_object = after.assign(site_id=after["site_id"].astype(object))
    assert failed(check_identifiers(before, as_object)) == ["ID dtypes str"]
    ids_first = after[["site_id", "seq_id", *before.columns]]
    assert failed(check_identifiers(before, ids_first)) == ["site_id, seq_id appended"]


def test_check_ids_across_windows(clean: pd.DataFrame) -> None:
    small = add_identifiers(site_table(clean, W))
    large = add_identifiers(site_table(clean, W + 2))
    assert failed(check_ids_across_windows(small, large)) == []
    assert failed(check_ids_across_windows(small, small)) == [
        "window lengths differ",
        "same observation -> different seq_id",
    ]
    renamed = large.assign(site_id=large["site_id"].str[::-1])
    assert failed(check_ids_across_windows(small, renamed)) == [
        "same observation -> same site_id in both"
    ]
    # Another file (replicate 1): no observation in common
    rep1 = add_identifiers(
        site_table(clean, W + 2, "clip_processed/eCLIP_HepG2/AUH/rep1_train.parquet")
    )
    assert failed(check_ids_across_windows(small, rep1)) == [
        "observations in both tables",
        "every observation of the longer window is in the other table",
    ]


@pytest.fixture
def train_files(tmp_path: Path) -> list[Path]:
    """Three synthetic train files: two replicates of AUH in HepG2, AUH in K562."""
    return [
        write_split_file(tmp_path, "eCLIP_HepG2", "AUH", 1, "train"),
        write_split_file(tmp_path, "eCLIP_HepG2", "AUH", 2, "train"),
        write_split_file(tmp_path, "eCLIP_K562", "AUH", 1, "train"),
    ]


def swap_first_labels(sites: pd.DataFrame) -> pd.DataFrame:
    """Copy of ``sites`` with the labels of the first positive and first negative swapped.

    Both are sites of the first file, so the positives per file stay the same.
    """
    swapped = sites.copy()
    positive = sites.index[sites["label"].eq(1)][0]
    negative = sites.index[sites["label"].eq(0)][0]
    swapped.loc[[positive, negative], "label"] = [0, 1]
    return swapped


def test_check_processed_files(train_files: list[Path]) -> None:
    batch = process_files(train_files, W, drop_columns=DROP)
    sites, summary = batch.sites, batch.summary
    assert failed(check_processed_files(sites, summary, W, train_files)) == []

    assert failed(check_processed_files(sites.iloc[1:], summary, W, train_files)) == [
        "combined rows = sum of final sites",
        "rows of each source file = its final sites",
        "positives of each source file = summary",
        "index 0..n-1",
    ]
    duplicated_id = sites.copy()
    duplicated_id.loc[1, "site_id"] = duplicated_id.loc[0, "site_id"]
    assert failed(check_processed_files(duplicated_id, summary, W, train_files)) == [
        "site_id unique across files"
    ]
    assert failed(check_processed_files(sites, summary, W, train_files[::-1])) == [
        "one summary row per input file, in order"
    ]
    assert "window = W, length = 2W + 1, len(seq) = length" in failed(
        check_processed_files(sites, summary, W + 1, train_files)
    )
    assert failed(check_processed_files(batch.sites.iloc[:0], summary.iloc[:0], W, [])) == []

    unvalidated = process_files(train_files, W, drop_columns=DROP, validate=False)
    assert failed(
        check_processed_files(unvalidated.sites, unvalidated.summary, W, train_files)
    ) == ["all step checks passed in every file"]
    one_failed = summary.copy()
    one_failed.loc[0, "checks passed"] -= 1  # a step check failed in the first file
    assert failed(check_processed_files(sites, one_failed, W, train_files)) == [
        "all step checks passed in every file"
    ]
    # Per-file counts that do not add up
    row_lost = summary.assign(**{"rows with sites": summary["rows with sites"] - 1})
    assert failed(check_processed_files(sites, row_lost, W, train_files)) == [
        "per file: input rows = rows removed + rows kept"
    ]
    uncounted = summary.assign(**{"sites without window (removed)": 0})
    assert failed(check_processed_files(sites, uncounted, W, train_files)) == [
        "per file: sites = final sites + sites without window"
    ]
    as_int32 = sites.astype({"replicate": "int32"})  # same values, wrong dtype
    assert failed(check_processed_files(as_int32, summary, W, train_files)) == [
        "combined columns and dtypes = final schema"
    ]
    assert failed(check_processed_files(swap_first_labels(sites), summary, W, train_files)) == [
        "label = is_crosslinked"
    ]
    one_based = sites.assign(clip_index=sites["clip_index"] + 1)  # 1-based: L at the window end
    assert failed(check_processed_files(one_based, summary, W, train_files)) == [
        "clip_index in [0, length)"
    ]


def test_check_same_sites(train_files: list[Path]) -> None:
    sites = process_files(train_files, W, drop_columns=DROP).sites
    shuffled = sites.sample(frac=1, random_state=0)
    assert failed(check_same_sites(sites, shuffled)) == []
    changed = shuffled.copy()
    changed.iloc[0, changed.columns.get_loc("region_col")] = "CDS"
    assert failed(check_same_sites(sites, changed)) == ["identical rows after sorting by site_id"]
    assert failed(check_same_sites(sites, sites.iloc[1:])) == [
        "same number of rows",
        "same site_id values",
        "identical rows after sorting by site_id",
    ]


def test_check_files_unchanged(train_files: list[Path]) -> None:
    before = file_fingerprints(train_files)
    assert failed(check_files_unchanged(before, file_fingerprints(train_files))) == []
    with train_files[0].open("ab") as handle:
        handle.write(b"x")
    assert failed(check_files_unchanged(before, file_fingerprints(train_files))) == [
        "same sizes",
        "same modification times",
        "same SHA-256",
    ]
    assert failed(check_files_unchanged(before, file_fingerprints(train_files[:2]))) == [
        "same files",
        "same sizes",
        "same modification times",
        "same SHA-256",
    ]


def write_rbp_files(tmp_path: Path, train_files: list[Path]) -> tuple[dict, pd.DataFrame]:
    """The RBP files (here only AUH/train.parquet) and summary of ``train_files``."""
    summary = write_site_tables(
        train_files, W, tmp_path / "sites", tmp_path / "x.parquet", drop_columns=DROP
    )
    return rbp_files(tmp_path / "sites", "train"), summary


def test_check_sequence_files(tmp_path: Path, train_files: list[Path]) -> None:
    files, summary = write_rbp_files(tmp_path, train_files)
    assert list(files) == ["AUH"]
    sites_path = files["AUH"]
    length = 2 * W + 1
    assert failed(check_sequence_files(files, summary, length, batch_size=5)) == []

    # Validated against the wrong length: IDs, lengths and window no longer match
    assert failed(check_sequence_files(files, summary, length + 2)) == [
        f"seq_id = site_id + '_L{length + 2}'",
        f"length = {length + 2}",
        f"window = {W + 1}",
        f"every seq has {length + 2} nt",
    ]
    more = summary.assign(**{"final sites": summary["final sites"] + 1})
    assert failed(check_sequence_files(files, more, length)) == [
        "rows = sum of final sites in the summary",
        "rows of each source file = summary",
    ]

    doubled = tmp_path / "doubled.parquet"
    table = pq.read_table(sites_path)
    with pq.ParquetWriter(doubled, table.schema) as writer:
        writer.write_table(table)
        writer.write_table(table)
    assert failed(check_sequence_files({"AUH": doubled}, summary, length)) == [
        "rows = sum of final sites in the summary",
        "rows of each source file = summary",
        "positives of each source file = summary",
        "site_id unique",
    ]

    # The AUH sites under another RBP's name, and an RBP of the summary without a file
    assert failed(check_sequence_files({"QKI": sites_path}, summary, length)) == [
        "one file per RBP of the summary",
        "RBP of every row = the RBP of its file",
    ]
    assert failed(check_sequence_files({}, summary, length)) == [
        "one file per RBP of the summary",
        "rows = sum of final sites in the summary",
        "rows of each source file = summary",
        "positives of each source file = summary",
    ]


def write_sites(sites: pd.DataFrame, path: Path, nullable: bool = False) -> Path:
    """Write ``sites`` with the final Parquet schema; ``nullable`` allows missing values."""
    schema = arrow_schema()
    if nullable:
        schema = pa.schema([field.with_nullable(True) for field in schema])
    pq.write_table(pa.Table.from_pandas(sites, schema=schema, preserve_index=False), path)
    return path


def test_check_sequence_files_flags_broken_values(tmp_path: Path, train_files: list[Path]) -> None:
    """An RBP file written outside the pipeline, with broken values, is flagged."""
    files, summary = write_rbp_files(tmp_path, train_files)
    sites = pd.read_parquet(files["AUH"])

    def check(broken: pd.DataFrame, nullable: bool = False) -> list[str]:
        path = write_sites(broken, tmp_path / "broken.parquet", nullable)
        return failed(check_sequence_files({"AUH": path}, summary, L))

    assert check(sites) == []
    assert check(sites, nullable=True) == ["schema = final schema (no missing values allowed)"]
    # A site without a window: the length and letter checks skip missing values
    no_window = sites.copy()
    no_window.loc[0, "seq"] = None
    assert check(no_window, nullable=True) == [
        "schema = final schema (no missing values allowed)",
        "no missing values",
    ]
    rna = sites.assign(seq=sites["seq"].str.replace("T", "U"))
    assert check(rna) == ["seq letters only A, C, G, T, N"]
    one_based = sites.assign(clip_index=sites["clip_index"] + 1)
    assert check(one_based) == ["clip_index in [0, length)"]
    assert check(swap_first_labels(sites)) == ["label = is_crosslinked (0/1)"]

    one_failed = summary.copy()
    one_failed.loc[0, "checks passed"] -= 1
    assert failed(check_sequence_files(files, one_failed, L)) == [
        "per-file step checks: none failed"
    ]


def test_kept_duplicates_fail_the_uniqueness_checks_loudly(tmp_path: Path) -> None:
    """Step 7 keeps and reports duplicate observations; uniqueness checks then fail (by design)."""
    rows = make_input_rows().drop(columns="dataset")
    first = rows.index[rows["gene_id"].eq("g1")][0]
    for col in [
        "pos_col",
        "chrom_col",
        "start_col",
        "end_col",
        "strand_col",
        "region_col",
        "RBP",
        "is_crosslinked",
    ]:
        rows.at[first, col] = [*rows.at[first, col], rows.at[first, col][0]]
    path = tmp_path / "eCLIP_HepG2" / "AUH" / "rep1_train.parquet"
    path.parent.mkdir(parents=True)
    rows.to_parquet(path)

    batch = process_files([path], W, drop_columns=DROP)
    assert batch.summary.loc[0, "duplicate observations (rows)"] == 2  # reported
    assert len(batch.sites) == 7  # not removed
    assert failed(check_processed_files(batch.sites, batch.summary, W, [path])) == [
        "site_id unique across files",
        "seq_id unique across files",
    ]


def test_check_ids_across_windows_requires_coverage(clean: pd.DataFrame) -> None:
    small = add_identifiers(site_table(clean, W))
    large = add_identifiers(site_table(clean, W + 2))
    assert (
        failed(check_ids_across_windows(small, large.iloc[:1])) == []
    )  # few large windows is fine
    assert failed(check_ids_across_windows(small.iloc[:1], large)) == [
        "every observation of the longer window is in the other table"
    ]
