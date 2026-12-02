"""Step 10: validation of source files, of a sequence set, and across sequence lengths."""

from collections.abc import Iterable
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from src.config import load_config
from src.data import (
    FINAL_DTYPES,
    SITE_LIST_COLS,
    check_across_lengths,
    check_sequence_set,
    check_source_files,
    dataset_dirs,
    discover_split_files,
    load_sequence_set,
    select_files,
)
from src.data.prepare_sequences import prepare_sequences
from tests.helpers import write_split_file

TRAIN = [
    ("eCLIP_HepG2", "AUH", 1, 0),
    ("eCLIP_HepG2", "AUH", 2, 0),
    ("eCLIP_K562", "QKI", 1, 50),
]
LENGTHS = (3, 5, 7)  # g2 (5 nt) has windows at L=3 and L=5 but not at L=7


def failed(checks: dict[str, bool]) -> list[str]:
    return [name for name, passed in checks.items() if not passed]


def write_sources(root: Path) -> list[Path]:
    """Write the TRAIN files of every split under ``root``; the first is HepG2 AUH rep1 train."""
    return [
        write_split_file(root / "clip_processed", dataset, rbp, replicate, split, shift)
        for dataset, rbp, replicate, shift in TRAIN
        for split in ["train", "val", "test"]
    ]


@pytest.fixture(scope="module")
def root(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Synthetic storage root with one sequence set per length in LENGTHS."""
    root = tmp_path_factory.mktemp("storage")
    write_sources(root)
    for length in LENGTHS:
        prepare_sequences(load_config([f"paths.root={root}", f"data.length={length}"]))
    return root


def set_dir(root: Path, length: int) -> Path:
    return root / "sequences" / f"L{length}" / "train"


def train_paths(root: Path) -> list[Path]:
    cfg = load_config([f"paths.root={root}"])
    files = discover_split_files(
        cfg.paths.clip_dir,
        dataset_dirs(cfg.data.protocol, cfg.data.cell_lines),
        cfg.data.splits,
        cfg.data.replicates,
    ).files
    return list(select_files(files, "train")["path"])


def copy_set(root: Path, tmp_path: Path) -> Path:
    """Copy of the L=7 set in ``tmp_path``, to break without changing the shared one."""
    copy = tmp_path / "set"
    copy.mkdir()
    for path in set_dir(root, 7).iterdir():
        (copy / path.name).write_bytes(path.read_bytes())
    return copy


# Source files


def test_check_source_files(root: Path, tmp_path: Path) -> None:
    paths = train_paths(root)
    assert failed(check_source_files(paths)) == []
    assert failed(check_source_files([])) == [
        "at least one source file",
    ]
    assert "every source file exists" in failed(
        check_source_files([*paths, tmp_path / "no.parquet"])
    )

    not_parquet = tmp_path / "eCLIP_HepG2" / "BAD" / "rep1_train.parquet"
    not_parquet.parent.mkdir(parents=True)
    not_parquet.write_text("not a parquet file")
    assert "every source file opens as Parquet" in failed(check_source_files([not_parquet]))

    extra_column = tmp_path / "extra.parquet"
    pd.read_parquet(paths[0]).assign(extra=1).to_parquet(extra_column)
    assert failed(check_source_files([extra_column])) == [
        "every source file has the rbpkit columns"
    ]

    empty = tmp_path / "empty.parquet"
    pd.read_parquet(paths[0]).iloc[:0].to_parquet(empty)
    assert failed(check_source_files([empty])) == ["every source file has rows"]


# One sequence set


def test_check_sequence_set_passes(root: Path) -> None:
    checks = check_sequence_set(set_dir(root, 7), train_paths(root), 7)
    assert failed(checks) == []
    assert any(name.startswith("dataset: ") for name in checks)
    assert any(name.startswith("source files: ") for name in checks)


def test_check_sequence_set_detects_missing_coverage(root: Path, tmp_path: Path) -> None:
    expected = [*train_paths(root), tmp_path / "eCLIP_K562" / "AUH" / "rep9_train.parquet"]
    assert failed(check_sequence_set(set_dir(root, 7), expected, 7, check_sources=False)) == [
        "every expected source file processed"
    ]


def test_check_sequence_set_detects_wrong_length(root: Path) -> None:
    problems = failed(
        check_sequence_set(set_dir(root, 7), train_paths(root), 5, check_sources=False)
    )
    assert "dataset: length = 5" in problems
    assert "config.yaml: data.length = length" in problems


def test_check_sequence_set_detects_file_processed_twice(root: Path, tmp_path: Path) -> None:
    """The first file was processed again at the end: every table has its rows twice.

    A file listed twice does this: sources.csv is fingerprinted from the same list.
    """
    copy = copy_set(root, tmp_path)
    first = pd.read_csv(copy / "summary.csv").iloc[0]
    # both Parquet files hold the rows of each source file in processing order
    for name, n in [
        ("sequences.parquet", first["final sites"]),
        ("excluded.parquet", first["sites without window (removed)"]),
    ]:
        table = pq.read_table(copy / name)
        pq.write_table(pa.concat_tables([table, table.slice(0, int(n))]), copy / name)
    for name in ["summary.csv", "sources.csv"]:
        table = pd.read_csv(copy / name)
        pd.concat([table, table.iloc[:1]]).to_csv(copy / name, index=False)
    assert failed(check_sequence_set(copy, train_paths(root), 7, check_sources=False)) == [
        "every expected source file processed",
        "no source file processed twice",
        "dataset: rows of each source file = summary",
        "dataset: positives of each source file = summary",
        "dataset: site_id unique",
        "excluded sites per file = summary",
    ]


@pytest.mark.parametrize("other", [1, 2], ids=["replicate", "cell line and RBP"])
def test_check_sequence_set_detects_wrong_file_metadata(
    root: Path, tmp_path: Path, other: int
) -> None:
    """The first row of summary.csv and another row have each other's source path.

    Row 0 is HepG2 AUH rep1; row 1 (HepG2 AUH rep2) differs in the replicate, row 2
    (K562 QKI rep1) in cell line and RBP. All three have the same counts.
    """
    copy = copy_set(root, tmp_path)
    summary = pd.read_csv(copy / "summary.csv")
    summary.loc[[0, other], "path"] = summary.loc[[other, 0], "path"].to_numpy()
    summary.to_csv(copy / "summary.csv", index=False)
    assert failed(check_sequence_set(copy, train_paths(root), 7, check_sources=False)) == [
        "summary metadata = metadata of the source path"
    ]


@pytest.mark.parametrize(
    ("column", "expected"),
    [
        (
            "sites without window (removed)",
            [
                "summary: sites = final sites + sites without window (every file)",
                "excluded.parquet rows = sites without window",
                "excluded sites per file = summary",
            ],
        ),
        ("input rows", ["summary: input rows = rows removed + rows kept (every file)"]),
        (
            "negatives",
            [
                "summary: positives + negatives = final sites (every file)",
                "positives = negatives in every file",
            ],
        ),
    ],
)
def test_check_sequence_set_detects_bad_counts(
    root: Path, tmp_path: Path, column: str, expected: list[str]
) -> None:
    """One count of the first file in summary.csv is one too high."""
    copy = copy_set(root, tmp_path)
    summary = pd.read_csv(copy / "summary.csv")
    summary.loc[0, column] += 1
    summary.to_csv(copy / "summary.csv", index=False)
    assert failed(check_sequence_set(copy, train_paths(root), 7, check_sources=False)) == expected


def test_check_sequence_set_detects_unvalidated_set(tmp_path: Path) -> None:
    """A set prepared with preprocessing.validate=false: no file ran its step checks.

    "dataset: per-file step checks: none failed" still passes, since 0 of 0 checks failed.
    """
    write_sources(tmp_path)
    prepare_sequences(
        load_config([f"paths.root={tmp_path}", "data.length=7", "preprocessing.validate=false"])
    )
    assert failed(check_sequence_set(set_dir(tmp_path, 7), train_paths(tmp_path), 7)) == [
        "summary: per-file step checks ran in every file"
    ]


def test_check_sequence_set_detects_unbalanced_labels(tmp_path: Path) -> None:
    """A source file lost one matched negative: every step passes, but the file is unbalanced."""
    path = write_sources(tmp_path)[0]
    rows = pd.read_parquet(path)
    for col in SITE_LIST_COLS:  # row 1 holds the negatives of g1 (tests.helpers.make_rows)
        rows.at[1, col] = rows.at[1, col][:-1]
    rows.to_parquet(path)
    prepare_sequences(load_config([f"paths.root={tmp_path}", "data.length=7"]))
    assert failed(check_sequence_set(set_dir(tmp_path, 7), train_paths(tmp_path), 7)) == [
        "positives = negatives in every file"
    ]


@pytest.mark.parametrize(("column", "value"), [("seq", "ACGTACG"), ("clip_index", 3)])
def test_check_sequence_set_detects_excluded_site_with_window(
    root: Path, tmp_path: Path, column: str, value: object
) -> None:
    """A site in excluded.parquet has a window sequence or a clip_index."""
    copy = copy_set(root, tmp_path)
    excluded = pd.read_parquet(copy / "excluded.parquet")
    excluded.loc[0, column] = value
    excluded.to_parquet(copy / "excluded.parquet", index=False)
    assert failed(check_sequence_set(copy, train_paths(root), 7, check_sources=False)) == [
        "excluded sites have no window"
    ]


def test_check_sequence_set_detects_incomplete_sources(root: Path, tmp_path: Path) -> None:
    """sources.csv misses a processed file, whose fingerprint is then never compared."""
    copy = copy_set(root, tmp_path)
    sources = pd.read_csv(copy / "sources.csv")
    sources.iloc[1:].to_csv(copy / "sources.csv", index=False)
    assert failed(check_sequence_set(copy, train_paths(root), 7)) == [
        "sources.csv lists every processed file"
    ]


def test_check_sequence_set_detects_changed_source_files(root: Path, tmp_path: Path) -> None:
    copy = copy_set(root, tmp_path)
    sources = pd.read_csv(copy / "sources.csv")
    sources.loc[0, "sha256"] = "0" * 64
    sources.to_csv(copy / "sources.csv", index=False)
    assert failed(check_sequence_set(copy, train_paths(root), 7)) == ["source files: same SHA-256"]


def test_load_sequence_set(root: Path, tmp_path: Path) -> None:
    loaded = load_sequence_set(set_dir(root, 7), columns=["site_id", "label"])
    assert list(loaded.sites.columns) == ["site_id", "label"]
    assert len(loaded.summary) == len(TRAIN) == len(loaded.sources)
    assert load_sequence_set(set_dir(root, 7), load_sites=False).sites is None
    with pytest.raises(FileNotFoundError, match="not a complete sequence set"):
        load_sequence_set(tmp_path)


@pytest.mark.parametrize(
    ("columns", "expected"),
    [
        ((), list(FINAL_DTYPES)),
        (None, list(FINAL_DTYPES)),  # raised TypeError before the fix
        (("site_id", "label"), ["site_id", "label"]),
        (pd.Index(["site_id", "label"]), ["site_id", "label"]),
    ],
    ids=["empty", "None", "tuple", "Index"],
)
def test_load_sequence_set_columns(
    root: Path, columns: Iterable[str] | None, expected: list[str]
) -> None:
    """() and None load all 19 columns; any other iterable of names selects those columns."""
    loaded = load_sequence_set(set_dir(root, 7), columns=columns)
    assert list(loaded.sites.columns) == expected


# Across lengths


@pytest.fixture(scope="module")
def sets(root: Path) -> tuple[dict[int, pd.DataFrame], dict[int, pd.DataFrame]]:
    sites = {n: pd.read_parquet(set_dir(root, n) / "sequences.parquet") for n in LENGTHS}
    excluded = {n: pd.read_parquet(set_dir(root, n) / "excluded.parquet") for n in LENGTHS}
    return sites, excluded


def test_across_lengths_passes(sets: tuple) -> None:
    sites, excluded = sets
    checks = check_across_lengths(sites, excluded)
    assert failed(checks) == []
    assert len(checks) == 1 + 2 * 5  # seq_id + 5 checks per pair of lengths
    assert len(sites[3]) == len(sites[5]) > len(sites[7])  # g2 is lost at L=7


@pytest.mark.parametrize(
    ("column", "value"), [("label", 0), ("is_crosslinked", False), ("region_col", "CDS")]
)
def test_across_lengths_label_and_metadata(sets: tuple, column: str, value: object) -> None:
    """The first site of L7, a positive intron site, has another value than at L5."""
    sites, excluded = sets
    changed = sites[7].copy()
    changed.loc[0, column] = value
    assert failed(check_across_lengths({5: sites[5], 7: changed}, excluded)) == [
        "L5 vs L7: same site_id -> same label and metadata"
    ]


def test_across_lengths_nested_windows(sets: tuple) -> None:
    sites, excluded = sets
    changed = sites[7].copy()
    changed.loc[0, "seq"] = changed.loc[0, "seq"][::-1]
    assert failed(check_across_lengths({5: sites[5], 7: changed}, excluded)) == [
        "L5 vs L7: shorter window inside the longer one"
    ]


def test_across_lengths_retention(sets: tuple) -> None:
    sites, excluded = sets
    assert failed(check_across_lengths({5: sites[5].iloc[1:], 7: sites[7]}, excluded)) == [
        "L5 vs L7: every site of L7 is in L5",
        "L5 vs L7: sites lost = sites newly excluded",
    ]


def test_across_lengths_seq_id_and_site_id(sets: tuple) -> None:
    sites, excluded = sets
    reused = sites[7].copy()
    reused.loc[0, "seq_id"] = sites[5].loc[0, "seq_id"]
    assert failed(check_across_lengths({5: sites[5], 7: reused}, excluded)) == [
        "seq_id unique across all lengths"
    ]
    moved = sites[7].copy()
    moved.loc[0, "pos_col"] += 1
    assert failed(check_across_lengths({5: sites[5], 7: moved}, excluded)) == [
        "L5 vs L7: same site_id -> same observation"
    ]
    with pytest.raises(ValueError, match="at least two lengths"):
        check_across_lengths({5: sites[5]})
