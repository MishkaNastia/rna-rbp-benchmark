"""Step 8: steps 1-7 on whole split files (`process_file`, `iter_process_files`, `process_files`)."""

import inspect
import math
import sys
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
    clean_gene_rows,
    discover_split_files,
    explode_windows,
    load_split,
    memory_gb,
    parse_split_path,
    profile,
)
from src.data.discover import select_files
from src.data.pipeline import (
    ProcessedFile,
    file_fingerprints,
    iter_process_files,
    process_file,
    process_files,
    write_site_tables,
)
from src.data.profiling import StepStats
from src.data.schema import FINAL_DTYPES, arrow_schema, empty_site_table, schema_matches
from src.data.sequence_set import rbp_files
from tests.helpers import SEQS, L, W, write_split_file

DROP = [
    "utr3_coordinates",
    "utr5_coordinates",
    "exon_coordinates",
    "intron_coordinates",
    "full_coordinates",
]
SPLITS = ["train", "val", "test"]
DATASETS = ["eCLIP_HepG2", "eCLIP_K562"]
#: dataset, RBP, replicate, coordinate shift (makes the K562 HNRNPU file differ)
FILES = [
    ("eCLIP_HepG2", "AUH", 1, 0),
    ("eCLIP_HepG2", "AUH", 2, 0),
    ("eCLIP_HepG2", "QKI", 1, 0),
    ("eCLIP_K562", "AUH", 1, 0),
    ("eCLIP_K562", "HNRNPU", 1, 100),
]
#: Per synthetic file: 6 rows (2 empty), 8 sites, 2 of them in a gene shorter than a window.
COUNTS = {
    "input rows": 6,
    "rows without sites (removed)": 2,
    "rows with sites": 4,
    "sites": 8,
    "sites without window (removed)": 2,
    "final sites": 6,
    "positives": 3,
    "negatives": 3,
    "shifted windows": 4,
    "duplicate observations (rows)": 0,
    "duplicate observations (site_ids)": 0,
    "shared genomic sites (rows)": 0,
    "shared genomic sites (conflicting labels)": 0,
    "identical windows (rows)": 4,  # windows shifted at both ends of g1 coincide
    "identical windows (conflicting labels)": 2,
}


def run(paths: list[Path], **kwargs: object) -> object:
    return process_files(paths, W, drop_columns=DROP, splits=SPLITS, **kwargs)


@pytest.fixture
def clip_dir(tmp_path: Path) -> Path:
    for dataset, rbp, replicate, shift in FILES:
        for split in SPLITS:
            write_split_file(tmp_path, dataset, rbp, replicate, split, shift)
    return tmp_path


@pytest.fixture
def files(clip_dir: Path) -> pd.DataFrame:
    return discover_split_files(clip_dir, DATASETS, SPLITS, [1, 2]).files


@pytest.fixture
def train_paths(files: pd.DataFrame) -> list[Path]:
    return list(select_files(files, split="train")["path"])


# File discovery and selection


def test_discovers_every_train_file(files: pd.DataFrame, train_paths: list[Path]) -> None:
    assert len(files) == 15
    assert len(train_paths) == 5
    assert all(path.name.endswith("_train.parquet") for path in train_paths)
    found = {(p.parent.parent.name, p.parent.name, int(p.name[3])) for p in train_paths}
    assert found == {(dataset, rbp, replicate) for dataset, rbp, replicate, _ in FILES}


def test_select_files_with_selectors(files: pd.DataFrame) -> None:
    selected = select_files(files, "train", [{"cell_line": "HepG2", "rbp": "AUH"}])
    assert selected["replicate"].tolist() == [1, 2]
    assert list(selected.index) == [0, 1]
    with pytest.raises(ValueError, match="Unknown selector columns"):
        select_files(files, "train", [{"protein": "AUH"}])
    with pytest.raises(ValueError, match="No file matches"):
        select_files(files, "train", [{"rbp": "AUH", "replicate": 3}])


# One file


def test_process_file_equals_the_individual_steps(train_paths: list[Path]) -> None:
    path = train_paths[0]
    info = parse_split_path(path)
    raw = load_split(path.parent.parent, info.rbp, info.replicate, info.split)
    windowed = add_windows(clean_gene_rows(raw, DROP), W)
    expected = add_identifiers(
        add_experiment_metadata(add_binary_label(explode_windows(windowed).sites), info)
    )
    pd.testing.assert_frame_equal(process_file(path, W, drop_columns=DROP).sites, expected)


def test_process_file_accounts_for_exclusions(train_paths: list[Path]) -> None:
    result = process_file(train_paths[0], W, drop_columns=DROP)
    counts = result.counts
    assert counts == COUNTS
    assert (
        counts["input rows"] == counts["rows without sites (removed)"] + counts["rows with sites"]
    )
    assert counts["sites"] == counts["final sites"] + counts["sites without window (removed)"]
    assert result.invalid["gene_id"].tolist() == ["g2", "g2"]
    assert result.invalid["seq"].isna().all()


def test_process_file_schema_and_dtypes(train_paths: list[Path]) -> None:
    sites = process_file(train_paths[0], W, drop_columns=DROP).sites
    assert len(FINAL_DTYPES) == 19
    assert schema_matches(sites)
    assert {col: str(sites[col].dtype) for col in sites} == FINAL_DTYPES
    assert list(sites.index) == list(range(len(sites)))


def test_process_file_preserves_metadata_and_labels(train_paths: list[Path]) -> None:
    for path in train_paths:
        info = parse_split_path(path)
        sites = process_file(path, W, drop_columns=DROP).sites
        assert set(sites["cell_line"]) == {info.cell_line}
        assert set(sites["replicate"]) == {info.replicate}
        assert set(sites["split"]) == {"train"}
        assert set(sites["RBP"]) == {info.rbp}
        assert (sites["label"] == sites["is_crosslinked"].astype(int)).all()


def test_process_file_sequence_lengths_and_clip_index(train_paths: list[Path]) -> None:
    sites = process_file(train_paths[0], W, drop_columns=DROP).sites
    assert (sites["seq"].str.len() == L).all()
    assert (sites["length"] == L).all() and (sites["window"] == W).all()
    assert sites["clip_index"].between(0, L - 1).all()
    for gene, pos, seq, clip in sites[["gene_id", "pos_col", "seq", "clip_index"]].values:
        assert seq[clip] == SEQS[gene][pos]
        assert seq == SEQS[gene][pos - clip : pos - clip + L]


def test_process_file_runs_every_check(train_paths: list[Path]) -> None:
    result = process_file(train_paths[0], W, drop_columns=DROP)
    assert len(result.checks) == 56 and all(result.checks.values())
    steps = {name.split(":")[0] for name in result.checks}
    assert steps == {
        "1 input",
        "2 clean",
        "3 windows",
        "4 explode",
        "5 labels",
        "6 metadata",
        "7 identifiers",
        "8 schema",
    }
    unvalidated = process_file(train_paths[0], W, drop_columns=DROP, validate=False)
    assert unvalidated.checks == {}
    pd.testing.assert_frame_equal(unvalidated.sites, result.sites)


def test_process_file_rejects_bad_files(clip_dir: Path, train_paths: list[Path]) -> None:
    misaligned = pd.read_parquet(train_paths[0])
    misaligned.at[0, "region_col"] = []
    bad = clip_dir / "eCLIP_HepG2" / "BAD" / "rep1_train.parquet"
    bad.parent.mkdir()
    misaligned.assign(RBP=[["BAD"] * len(p) for p in misaligned["pos_col"]]).to_parquet(bad)
    with pytest.raises(ValueError, match="different lengths"):
        process_file(bad, W, drop_columns=DROP)

    wrong_folder = clip_dir / "eCLIP_HepG2" / "QKI" / "rep2_train.parquet"
    wrong_folder.write_bytes(train_paths[0].read_bytes())  # AUH sites under QKI/
    with pytest.raises(ValueError, match="path says 'QKI'"):
        process_file(wrong_folder, W, drop_columns=DROP)


# Several files


def test_combined_row_counts(train_paths: list[Path]) -> None:
    batch = run(train_paths)
    summary = batch.summary
    assert len(summary) == len(train_paths)
    assert len(batch.sites) == summary["final sites"].sum() == 5 * COUNTS["final sites"]
    assert len(batch.invalid) == summary["sites without window (removed)"].sum() == 10
    assert (summary["checks passed"] == summary["checks"]).all()
    assert list(batch.sites.index) == list(range(len(batch.sites)))
    assert schema_matches(batch.sites)


def test_summary_describes_each_source_file(files: pd.DataFrame, train_paths: list[Path]) -> None:
    summary = run(train_paths).summary
    expected = select_files(files, split="train")
    assert summary["path"].tolist() == [str(p) for p in expected["path"]]
    for col in ["cell_line", "rbp", "replicate", "split"]:
        assert summary[col].tolist() == expected[col].tolist(), col
    assert (summary["seconds"] >= 0).all()


def test_identifiers_unique_across_files(train_paths: list[Path]) -> None:
    sites = run(train_paths).sites
    assert sites["site_id"].is_unique
    assert sites["seq_id"].is_unique
    # The same gene and position in two replicates are two observations
    same_site = sites[(sites["gene_id"] == "g1") & (sites["pos_col"] == 10)]
    assert len(same_site) == 5
    assert same_site["site_id"].nunique() == 5


def test_independent_of_file_order(train_paths: list[Path]) -> None:
    forward, backward = run(train_paths), run(train_paths[::-1])

    def by_id(sites: pd.DataFrame) -> pd.DataFrame:
        return sites.sort_values("site_id").reset_index(drop=True)

    pd.testing.assert_frame_equal(by_id(forward.sites), by_id(backward.sites))
    timing = ["seconds", "peak_gb"]
    pd.testing.assert_frame_equal(
        forward.summary.drop(columns=timing).sort_values("path").reset_index(drop=True),
        backward.summary.drop(columns=timing).sort_values("path").reset_index(drop=True),
    )


def test_input_files_are_not_modified(train_paths: list[Path]) -> None:
    before = file_fingerprints(train_paths)
    run(train_paths)
    pd.testing.assert_frame_equal(file_fingerprints(train_paths), before)


def test_files_are_processed_one_at_a_time(train_paths: list[Path]) -> None:
    results = iter_process_files(train_paths, W, drop_columns=DROP)
    assert inspect.isgenerator(results)
    processed, stats = next(results)
    assert isinstance(processed, ProcessedFile) and isinstance(stats, StepStats)
    assert processed.info.path == train_paths[0]
    assert "seq_col" not in processed.sites.columns
    assert sum(1 for _ in results) == len(train_paths) - 1


def test_no_files() -> None:
    batch = run([])
    pd.testing.assert_frame_equal(batch.sites, empty_site_table())
    assert batch.summary.empty and batch.invalid.empty


# Incremental Parquet writing (Step 9)


def test_arrow_schema_matches_the_final_columns() -> None:
    schema = arrow_schema()
    assert schema.names == list(FINAL_DTYPES)
    assert not any(field.nullable for field in schema)


def test_write_site_tables_writes_one_file_per_rbp(tmp_path: Path, train_paths: list[Path]) -> None:
    """<RBP>/train.parquet per RBP, one row group per source file, grouped by RBP.

    Discovery order is HepG2 AUH rep1, HepG2 AUH rep2, HepG2 QKI, K562 AUH, K562 HNRNPU:
    the K562 AUH file comes after QKI and still ends up in AUH/train.parquet.
    """
    sites_dir, excluded_path = tmp_path / "sites", tmp_path / "excluded.parquet"
    summary = write_site_tables(train_paths, W, sites_dir, excluded_path, drop_columns=DROP)
    files = rbp_files(sites_dir, "train")
    assert list(files) == ["AUH", "HNRNPU", "QKI"]
    groups = {rbp: pq.ParquetFile(path).metadata for rbp, path in files.items()}
    assert {rbp: meta.num_row_groups for rbp, meta in groups.items()} == {
        "AUH": 3,
        "HNRNPU": 1,
        "QKI": 1,
    }
    assert all(
        meta.row_group(i).num_rows == COUNTS["final sites"]
        for meta in groups.values()
        for i in range(meta.num_row_groups)
    )

    by_rbp = sorted(train_paths, key=lambda path: path.parent.name)  # stable: keeps the order
    assert summary["path"].tolist() == [str(path) for path in by_rbp]
    combined = run(by_rbp)
    written = pd.concat([pd.read_parquet(path) for path in files.values()], ignore_index=True)
    pd.testing.assert_frame_equal(written, combined.sites)
    timing = ["seconds", "peak_gb"]
    pd.testing.assert_frame_equal(
        summary.drop(columns=timing), combined.summary.drop(columns=timing)
    )

    excluded = pd.read_parquet(excluded_path)
    assert len(excluded) == summary["sites without window (removed)"].sum() == 10
    assert excluded.groupby(["cell_line", "RBP", "replicate", "split"]).size().eq(2).all()


def test_write_site_tables_keeps_splits_apart(tmp_path: Path, clip_dir: Path) -> None:
    """Files of two splits of one RBP go to <RBP>/train.parquet and <RBP>/test.parquet."""
    paths = [clip_dir / "eCLIP_HepG2" / "AUH" / f"rep1_{split}.parquet" for split in SPLITS]
    write_site_tables(paths, W, tmp_path / "sites", tmp_path / "x.parquet", drop_columns=DROP)
    assert sorted(p.name for p in (tmp_path / "sites" / "AUH").iterdir()) == [
        "test.parquet",
        "train.parquet",
        "val.parquet",
    ]
    for split in SPLITS:
        sites = pd.read_parquet(tmp_path / "sites" / "AUH" / f"{split}.parquet")
        assert set(sites["split"]) == {split}


def test_write_site_tables_groups_splits_within_an_rbp(tmp_path: Path, clip_dir: Path) -> None:
    """AUH train, AUH test, AUH train: both train files end up in AUH/train.parquet.

    Reopening AUH/train.parquet for the second train file would truncate it.
    """
    auh = clip_dir / "eCLIP_HepG2" / "AUH"
    paths = [auh / "rep1_train.parquet", auh / "rep1_test.parquet", auh / "rep2_train.parquet"]
    summary = write_site_tables(
        paths, W, tmp_path / "sites", tmp_path / "x.parquet", drop_columns=DROP
    )
    assert summary["split"].tolist() == ["test", "train", "train"]
    train = pq.ParquetFile(tmp_path / "sites" / "AUH" / "train.parquet").metadata
    assert (train.num_row_groups, train.num_rows) == (2, 2 * COUNTS["final sites"])


def test_write_site_tables_logs_every_rbp_file(
    tmp_path: Path, clip_dir: Path, caplog: pytest.LogCaptureFixture
) -> None:
    """One 'wrote' line per RBP file, with the counts of that file only."""
    hepg2 = clip_dir / "eCLIP_HepG2"
    paths = [
        hepg2 / rbp / f"rep{n}_train.parquet" for rbp, n in [("AUH", 1), ("AUH", 2), ("QKI", 1)]
    ]
    with caplog.at_level("INFO", logger="src.data.pipeline"):
        write_site_tables(paths, W, tmp_path / "sites", tmp_path / "x.parquet", drop_columns=DROP)
    assert [m for m in caplog.messages if m.startswith("wrote")] == [
        f"wrote AUH/train.parquet: {2 * COUNTS['final sites']} sites from 2 files",
        f"wrote QKI/train.parquet: {COUNTS['final sites']} sites from 1 files",
    ]


def test_missing_values_cannot_be_written(train_paths: list[Path]) -> None:
    sites = process_file(train_paths[0], W, drop_columns=DROP).sites
    sites.loc[0, "region_col"] = None
    with pytest.raises(ValueError, match="non-nullable"):
        pa.Table.from_pandas(sites, schema=arrow_schema(), preserve_index=False)


def test_profile_returns_result_and_stats() -> None:
    result, stats = profile(sum, [1, 2, 3], start=4)
    assert result == 10
    assert isinstance(stats, StepStats)
    assert stats.seconds >= 0


@pytest.mark.skipif(not sys.platform.startswith("linux"), reason="/proc/self/status is Linux-only")
def test_memory_is_measured_on_linux() -> None:
    assert memory_gb("VmRSS") > 0

    def allocate() -> int:
        block = bytearray(200_000_000)  # 0.2 GB, touched so it is resident
        block[::4096] = b"x" * len(block[::4096])
        return len(block)

    _, stats = profile(allocate)
    assert stats.rss_before_gb > 0 and stats.rss_after_gb > 0
    if not math.isnan(stats.peak_gb):
        assert stats.peak_gb >= stats.rss_before_gb + 0.15


def test_missing_field_is_nan() -> None:
    assert math.isnan(memory_gb("NoSuchField"))
