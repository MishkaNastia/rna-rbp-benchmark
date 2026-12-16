"""Step 10: validation of source files, of a sequence set, and across sequence lengths."""

import os
import shutil
from collections.abc import Iterable
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from omegaconf import DictConfig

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
    rbp_file,
    rbp_files,
    read_report_csv,
    select_files,
)
from src.data import sequence_set as sequence_set_module
from src.data.prepare import prepare_sequences
from tests.helpers import DATA_OVERRIDES, write_split_file

TRAIN = [
    ("eCLIP_HepG2", "AUH", 1, 0),
    ("eCLIP_HepG2", "AUH", 2, 0),
    ("eCLIP_K562", "QKI", 1, 50),
]
LENGTHS = (3, 5, 7)  # g2 (5 nt) has windows at L=3 and L=5 but not at L=7


def failed(checks: dict[str, bool]) -> list[str]:
    return [name for name, passed in checks.items() if not passed]


def config(root: Path, *overrides: str) -> DictConfig:
    return load_config("prepare", [f"paths.root={root}", *DATA_OVERRIDES, *overrides])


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
        prepare_sequences(config(root, f"data.length={length}"))
    return root


def rbp_dir(root: Path, length: int) -> Path:
    return root / "sequences" / f"L{length}"


def report_dir(root: Path, length: int) -> Path:
    return root / "sequences" / "reports" / f"L{length}" / "train"


def check_set(root: Path, length: int, expected: Iterable[Path], **kwargs: object) -> dict:
    """check_sequence_set on the set of ``length`` under ``root`` (a storage root or a copy)."""
    return check_sequence_set(
        rbp_dir(root, length), report_dir(root, length), expected, length, **kwargs
    )


def train_paths(root: Path, split: str = "train") -> list[Path]:
    """The discovered source files of ``split`` (default train) under ``root``."""
    cfg = config(root)
    files = discover_split_files(
        cfg.paths.clip_dir,
        dataset_dirs(cfg.data.protocol, cfg.data.cell_lines),
        cfg.data.splits,
        cfg.data.replicates,
    ).files
    return list(select_files(files, split)["path"])


def copy_set(root: Path, tmp_path: Path) -> Path:
    """Copy of the L=7 set (RBP files and report) under ``tmp_path``, same layout.

    Returns the root of the copy, to break it without changing the shared set.
    """
    copy = tmp_path / "copy"
    shutil.copytree(rbp_dir(root, 7), rbp_dir(copy, 7))
    shutil.copytree(report_dir(root, 7), report_dir(copy, 7))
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


@pytest.mark.parametrize("length", LENGTHS)
def test_check_sequence_set_passes(root: Path, length: int) -> None:
    """Also at L=3 and L=5, where no file has excluded sites."""
    checks = check_set(root, length, train_paths(root))
    assert failed(checks) == []
    assert any(name.startswith("dataset: ") for name in checks)
    assert any(name.startswith("source files: ") for name in checks)


def test_check_sequence_set_passes_on_a_test_set(tmp_path: Path) -> None:
    """The split comes from config.yaml: a valid test set next to a train set passes."""
    write_sources(tmp_path)
    prepare_sequences(config(tmp_path, "data.length=7"))
    test = prepare_sequences(config(tmp_path, "data.length=7", "data.split=test"))
    checks = check_sequence_set(test.rbp_dir, test.report_dir, train_paths(tmp_path, "test"), 7)
    assert failed(checks) == []


def test_check_sequence_set_detects_missing_coverage(root: Path, tmp_path: Path) -> None:
    expected = [*train_paths(root), tmp_path / "eCLIP_K562" / "AUH" / "rep9_train.parquet"]
    assert failed(check_set(root, 7, expected, check_sources=False)) == [
        "every expected source file processed"
    ]


def test_check_sequence_set_detects_wrong_length(root: Path) -> None:
    problems = failed(
        check_sequence_set(
            rbp_dir(root, 7), report_dir(root, 7), train_paths(root), 5, check_sources=False
        )
    )
    assert "dataset: length = 5" in problems
    assert "config.yaml: data.length = length" in problems


def test_check_sequence_set_detects_file_processed_twice(root: Path, tmp_path: Path) -> None:
    """The first file was processed again at the end: every table has its rows twice.

    A file listed twice does this: sources.csv is fingerprinted from the same list.
    """
    copy = copy_set(root, tmp_path)
    report = report_dir(copy, 7)
    first = pd.read_csv(report / "summary.csv").iloc[0]
    # the RBP file and excluded.parquet hold the rows of each source file in processing order
    for path, n in [
        (rbp_file(rbp_dir(copy, 7), first["rbp"], "train"), first["final sites"]),
        (report / "excluded.parquet", first["sites without window (removed)"]),
    ]:
        table = pq.read_table(path)
        pq.write_table(pa.concat_tables([table, table.slice(0, int(n))]), path)
    for name in ["summary.csv", "sources.csv"]:
        table = pd.read_csv(report / name)
        pd.concat([table, table.iloc[:1]]).to_csv(report / name, index=False)
    assert failed(check_set(copy, 7, train_paths(root), check_sources=False)) == [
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
    summary = pd.read_csv(report_dir(copy, 7) / "summary.csv")
    summary.loc[[0, other], "path"] = summary.loc[[other, 0], "path"].to_numpy()
    summary.to_csv(report_dir(copy, 7) / "summary.csv", index=False)
    assert failed(check_set(copy, 7, train_paths(root), check_sources=False)) == [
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
    summary = pd.read_csv(report_dir(copy, 7) / "summary.csv")
    summary.loc[0, column] += 1
    summary.to_csv(report_dir(copy, 7) / "summary.csv", index=False)
    assert failed(check_set(copy, 7, train_paths(root), check_sources=False)) == expected


def test_check_sequence_set_detects_unvalidated_set(tmp_path: Path) -> None:
    """A set prepared with preprocessing.validate=false: no file ran its step checks.

    "dataset: per-file step checks: none failed" still passes, since 0 of 0 checks failed.
    """
    write_sources(tmp_path)
    prepare_sequences(config(tmp_path, "data.length=7", "preprocessing.validate=false"))
    assert failed(check_set(tmp_path, 7, train_paths(tmp_path))) == [
        "summary: per-file step checks ran in every file"
    ]


def test_check_sequence_set_detects_unbalanced_labels(tmp_path: Path) -> None:
    """A source file lost one matched negative: every step passes, but the file is unbalanced."""
    path = write_sources(tmp_path)[0]
    rows = pd.read_parquet(path)
    for col in SITE_LIST_COLS:  # row 1 holds the negatives of g1 (tests.helpers.make_rows)
        rows.at[1, col] = rows.at[1, col][:-1]
    rows.to_parquet(path)
    prepare_sequences(config(tmp_path, "data.length=7"))
    assert failed(check_set(tmp_path, 7, train_paths(tmp_path))) == [
        "positives = negatives in every file"
    ]


@pytest.mark.parametrize(("column", "value"), [("seq", "ACGTACG"), ("clip_index", 3)])
def test_check_sequence_set_detects_excluded_site_with_window(
    root: Path, tmp_path: Path, column: str, value: object
) -> None:
    """A site in excluded.parquet has a window sequence or a clip_index."""
    copy = copy_set(root, tmp_path)
    excluded = pd.read_parquet(report_dir(copy, 7) / "excluded.parquet")
    excluded.loc[0, column] = value
    excluded.to_parquet(report_dir(copy, 7) / "excluded.parquet", index=False)
    assert failed(check_set(copy, 7, train_paths(root), check_sources=False)) == [
        "excluded sites have no window"
    ]


def test_check_sequence_set_detects_incomplete_sources(root: Path, tmp_path: Path) -> None:
    """sources.csv misses a processed file, whose fingerprint is then never compared."""
    copy = copy_set(root, tmp_path)
    sources = pd.read_csv(report_dir(copy, 7) / "sources.csv")
    sources.iloc[1:].to_csv(report_dir(copy, 7) / "sources.csv", index=False)
    assert failed(check_set(copy, 7, train_paths(root))) == [
        "sources.csv lists every processed file"
    ]


def test_check_sequence_set_detects_changed_source_files(root: Path, tmp_path: Path) -> None:
    copy = copy_set(root, tmp_path)
    sources = pd.read_csv(report_dir(copy, 7) / "sources.csv")
    sources.loc[0, "sha256"] = "0" * 64
    sources.to_csv(report_dir(copy, 7) / "sources.csv", index=False)
    assert failed(check_set(copy, 7, train_paths(root))) == ["source files: same SHA-256"]


# The per-RBP layout


def test_check_sequence_set_detects_stray_rbp_file(root: Path, tmp_path: Path) -> None:
    """A train.parquet of an RBP outside the run (e.g. left by an earlier run)."""
    copy = copy_set(root, tmp_path)
    stray = rbp_file(rbp_dir(copy, 7), "FUS", "train")
    stray.parent.mkdir()
    shutil.copyfile(rbp_file(rbp_dir(copy, 7), "QKI", "train"), stray)
    assert failed(check_set(copy, 7, train_paths(root), check_sources=False)) == [
        "no RBP file of this split outside the set"
    ]


def test_check_sequence_set_detects_missing_rbp_file(root: Path, tmp_path: Path) -> None:
    copy = copy_set(root, tmp_path)
    rbp_file(rbp_dir(copy, 7), "QKI", "train").unlink()
    assert failed(check_set(copy, 7, train_paths(root), check_sources=False)) == [
        "no RBP file of this split outside the set",
        "dataset: one file per RBP of the summary",
        "dataset: rows = sum of final sites in the summary",
        "dataset: rows of each source file = summary",
        "dataset: positives of each source file = summary",
    ]


def test_check_sequence_set_detects_rows_in_the_wrong_rbp_file(root: Path, tmp_path: Path) -> None:
    """The QKI sites were written to AUH/train.parquet; QKI/train.parquet has no rows."""
    copy = copy_set(root, tmp_path)
    auh, qki = (rbp_file(rbp_dir(copy, 7), rbp, "train") for rbp in ["AUH", "QKI"])
    both = pa.concat_tables([pq.read_table(auh), pq.read_table(qki)])
    pq.write_table(both, auh)
    pq.write_table(both.slice(0, 0), qki)
    assert failed(check_set(copy, 7, train_paths(root), check_sources=False)) == [
        "dataset: RBP of every row = the RBP of its file"
    ]


def test_check_sequence_set_detects_summary_of_another_split(root: Path, tmp_path: Path) -> None:
    copy = copy_set(root, tmp_path)
    summary = pd.read_csv(report_dir(copy, 7) / "summary.csv")
    summary.loc[0, "split"] = "test"
    summary.to_csv(report_dir(copy, 7) / "summary.csv", index=False)
    problems = failed(check_set(copy, 7, train_paths(root), check_sources=False))
    assert "summary: every file of the split in config.yaml" in problems


def test_load_sequence_set(root: Path, tmp_path: Path) -> None:
    dirs = (rbp_dir(root, 7), report_dir(root, 7))
    loaded = load_sequence_set(*dirs, columns=["site_id", "label"])
    assert list(loaded.sites.columns) == ["site_id", "label"]
    assert len(loaded.summary) == len(TRAIN) == len(loaded.sources)
    assert loaded.split == "train"
    assert loaded.files == {rbp: rbp_file(dirs[0], rbp, "train") for rbp in ["AUH", "QKI"]}
    assert load_sequence_set(*dirs, load_sites=False).sites is None
    assert set(load_sequence_set(*dirs, rbps=["QKI"]).sites["RBP"]) == {"QKI"}
    assert load_sequence_set(*dirs, columns=["RBP"], rbps=[]).sites.columns.tolist() == ["RBP"]
    with pytest.raises(ValueError, match="not in the sequence set"):
        load_sequence_set(*dirs, rbps=["FUS"])
    with pytest.raises(FileNotFoundError, match="not a complete sequence set report"):
        load_sequence_set(dirs[0], tmp_path)
    copy = copy_set(root, tmp_path)
    rbp_file(rbp_dir(copy, 7), "QKI", "train").unlink()
    for load_sites in (True, False):
        with pytest.raises(FileNotFoundError, match="misses its RBP files"):
            load_sequence_set(rbp_dir(copy, 7), report_dir(copy, 7), load_sites=load_sites)


def test_rbp_files_skips_hidden_and_private_folders(tmp_path: Path) -> None:
    """A staging folder or a user's _backup is not an RBP: runs neither count nor delete it."""
    for name in ["AUH", ".train.staging-1", "_backup"]:
        (tmp_path / name).mkdir()
        (tmp_path / name / "train.parquet").write_bytes(b"")
    assert list(rbp_files(tmp_path, "train")) == ["AUH"]


@pytest.mark.parametrize("problem", ["no config.yaml", "two splits"])
def test_load_sequence_set_refuses_an_incomplete_report(
    root: Path, tmp_path: Path, problem: str
) -> None:
    """No config.yaml: a run that stopped while publishing. Two splits in summary.csv: e.g. the
    summaries of two runs put together."""
    report = report_dir(copy_set(root, tmp_path), 7)
    if problem == "no config.yaml":
        (report / "config.yaml").unlink()
        error, message = FileNotFoundError, "missing \\['config.yaml'\\]"
    else:
        summary = pd.read_csv(report / "summary.csv")
        summary.loc[len(summary) - 1, "split"] = "test"
        summary.to_csv(report / "summary.csv", index=False)
        error, message = ValueError, "one split"
    with pytest.raises(error, match=message):
        load_sequence_set(rbp_dir(tmp_path / "copy", 7), report)


def test_load_sequence_set_rbps(root: Path) -> None:
    """Only the given RBPs, each once, sorted by name; the records cover the same RBPs."""
    dirs = (rbp_dir(root, 7), report_dir(root, 7))
    every = load_sequence_set(*dirs)
    again = load_sequence_set(*dirs, rbps=["QKI", "AUH", "AUH"])
    pd.testing.assert_frame_equal(again.sites, every.sites)
    assert list(again.files) == ["AUH", "QKI"]
    qki = load_sequence_set(*dirs, rbps=every.summary["rbp"].iloc[-1:])
    assert set(qki.sites["RBP"]) == set(qki.summary["rbp"]) == set(qki.excluded["RBP"]) == {"QKI"}
    assert list(qki.files) == ["QKI"]
    assert qki.sources["path"].tolist() == qki.summary["path"].tolist()
    assert len(qki.excluded) == qki.summary["sites without window (removed)"].sum()
    with pytest.raises(ValueError, match="not in the sequence set"):
        load_sequence_set(*dirs, load_sites=False, rbps=["FUS"])


def test_load_sequence_set_argument_mistakes(root: Path) -> None:
    dirs = (rbp_dir(root, 7), report_dir(root, 7))
    with pytest.raises(TypeError, match="rbps must be a list of names"):
        load_sequence_set(*dirs, rbps="AUH")
    with pytest.raises(TypeError, match="columns must be a list of names"):
        load_sequence_set(*dirs, columns="seq")
    for rbps in (None, []):
        with pytest.raises(ValueError, match="Columns \\['nope'\\] are not in the site tables"):
            load_sequence_set(*dirs, columns=["nope"], rbps=rbps)
    assert list(load_sequence_set(*dirs, columns=["label", "label"]).sites.columns) == ["label"]


@pytest.mark.parametrize("problem", ["another length", "another RBP", "more rows"])
def test_load_sequence_set_refuses_rbp_files_of_another_run(
    root: Path, tmp_path: Path, problem: str
) -> None:
    """RBP files that do not belong to the report are refused before any site is read.

    The L3 files have as many rows as the L5 files (8 per source file): only their length
    differs. 'another RBP': AUH/train.parquet holds as many rows as before, half of them QKI.
    """
    copy = tmp_path / "copy"
    shutil.copytree(report_dir(root, 5), report_dir(copy, 5))
    shutil.copytree(rbp_dir(root, 3 if problem == "another length" else 5), rbp_dir(copy, 5))
    auh, qki = (rbp_file(rbp_dir(copy, 5), rbp, "train") for rbp in ["AUH", "QKI"])
    if problem == "another RBP":
        table = pq.read_table(auh)
        pq.write_table(pa.concat_tables([pq.read_table(qki), table.slice(0, 8)]), auh)
    if problem == "more rows":
        table = pq.read_table(qki)
        pq.write_table(pa.concat_tables([table, table.slice(0, 1)]), qki)
    expected = {
        "another length": "AUH: length [3], expected 5",
        "another RBP": "AUH: RBP ['AUH', 'QKI'], expected 'AUH'",
        "more rows": "QKI: 9 rows, the summary has 8 final sites",
    }[problem]
    with pytest.raises(ValueError, match="do not match the report") as error:
        load_sequence_set(rbp_dir(copy, 5), report_dir(copy, 5), load_sites=False)
    assert expected in str(error.value)


def test_load_sequence_set_detects_a_new_set_published_while_loading(
    root: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A run publishes the same length and split while the RBP files are read: the new
    config.yaml (a new file) shows that the report read at the start is gone."""
    copy = copy_set(root, tmp_path)
    marker = report_dir(copy, 7) / "config.yaml"
    read_parquet = pd.read_parquet

    def publish_then_read(*args: object, **kwargs: object) -> pd.DataFrame:
        if marker.read_text() == (report_dir(root, 7) / "config.yaml").read_text():
            new = tmp_path / "config.yaml"
            new.write_text(marker.read_text() + "# a new run\n")
            os.replace(new, marker)
        return read_parquet(*args, **kwargs)

    monkeypatch.setattr(pd, "read_parquet", publish_then_read)
    with pytest.raises(RuntimeError, match="was replaced while it was loading"):
        load_sequence_set(rbp_dir(copy, 7), report_dir(copy, 7))
    monkeypatch.undo()
    assert len(load_sequence_set(rbp_dir(copy, 7), report_dir(copy, 7)).sites) == 18


def test_load_sequence_set_turns_a_publish_during_the_footer_check_into_runtime_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The new run (one file: AUH 6 rows instead of 12, no QKI) publishes after the summary
    was read: the old summary and the new files disagree, which is the race, not a broken
    set, so the caller gets the RuntimeError that says to load again."""
    write_sources(tmp_path)
    first = prepare_sequences(config(tmp_path, "data.length=7"))
    check = sequence_set_module._check_rbp_files

    def publish_then_check(*args: object, **kwargs: object) -> list[str]:
        prepare_sequences(
            config(
                tmp_path,
                "data.length=7",
                "preprocessing.overwrite=true",
                "preprocessing.max_files=1",
            )
        )
        return check(*args, **kwargs)

    monkeypatch.setattr(sequence_set_module, "_check_rbp_files", publish_then_check)
    with pytest.raises(RuntimeError, match="was replaced while it was loading") as error:
        load_sequence_set(first.rbp_dir, first.report_dir)
    assert isinstance(error.value.__cause__, (ValueError, OSError))
    monkeypatch.undo()
    assert list(load_sequence_set(first.rbp_dir, first.report_dir).files) == ["AUH"]


@pytest.mark.parametrize("when", ["while the sites are read", "after the footer check"])
def test_load_sequence_set_detects_an_rbp_file_replaced_while_loading(
    root: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, when: str
) -> None:
    """An overwrite whose report goes elsewhere replaces AUH/train.parquet but not this
    config.yaml; the RBP file's own stamp shows it (also without reading sites)."""
    copy = copy_set(root, tmp_path)
    auh = rbp_file(rbp_dir(copy, 7), "AUH", "train")
    done = []

    def replace_auh() -> None:
        if not done:
            table = pq.read_table(auh)
            new = tmp_path / "new.parquet"
            pq.write_table(pa.concat_tables([table, table.slice(0, 1)]), new)
            os.replace(new, auh)
            done.append(auh)

    if when == "while the sites are read":
        read_parquet = pd.read_parquet

        def replace_then_read(*args: object, **kwargs: object) -> pd.DataFrame:
            replace_auh()
            return read_parquet(*args, **kwargs)

        monkeypatch.setattr(pd, "read_parquet", replace_then_read)
    else:
        check = sequence_set_module._check_rbp_files

        def check_then_replace(*args: object, **kwargs: object) -> list[str]:
            problems = check(*args, **kwargs)
            replace_auh()
            return problems

        monkeypatch.setattr(sequence_set_module, "_check_rbp_files", check_then_replace)
    with pytest.raises(RuntimeError, match="was replaced while it was loading"):
        load_sequence_set(
            rbp_dir(copy, 7), report_dir(copy, 7), load_sites=when == "while the sites are read"
        )
    assert done == [auh]


def test_read_report_csv_keeps_names_and_numbers(tmp_path: Path) -> None:
    """An RBP named NA stays a name; an empty peak_gb (memory not measured) is NaN, so the
    column stays numeric."""
    path = tmp_path / "summary.csv"
    pd.DataFrame({"rbp": ["NA", "None"], "peak_gb": [float("nan"), 1.5]}).to_csv(path, index=False)
    table = read_report_csv(path)
    assert table["rbp"].tolist() == ["NA", "None"]
    assert table["peak_gb"].dtype == "float64" and table["peak_gb"].isna().tolist() == [True, False]


def test_rbp_named_like_a_missing_value(tmp_path: Path) -> None:
    """An RBP folder named NA stays the RBP 'NA' in summary.csv, the loader and the check."""
    paths = [
        write_split_file(tmp_path / "clip_processed", "eCLIP_HepG2", rbp, 1, "train")
        for rbp in ["AUH", "NA"]
    ]
    result = prepare_sequences(config(tmp_path, "data.length=7"))
    loaded = load_sequence_set(result.rbp_dir, result.report_dir)
    assert list(loaded.files) == ["AUH", "NA"]
    assert set(loaded.sites["RBP"]) == {"AUH", "NA"}
    assert failed(check_sequence_set(result.rbp_dir, result.report_dir, paths, 7)) == []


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
    loaded = load_sequence_set(rbp_dir(root, 7), report_dir(root, 7), columns=columns)
    assert list(loaded.sites.columns) == expected


# Across lengths


@pytest.fixture(scope="module")
def sets(root: Path) -> tuple[dict[int, pd.DataFrame], dict[int, pd.DataFrame]]:
    loaded = {n: load_sequence_set(rbp_dir(root, n), report_dir(root, n)) for n in LENGTHS}
    return {n: s.sites for n, s in loaded.items()}, {n: s.excluded for n, s in loaded.items()}


def test_across_lengths_on_some_rbps(root: Path) -> None:
    """Sets loaded with rbps= compare like whole sets: their excluded sites match."""
    loaded = {
        n: load_sequence_set(rbp_dir(root, n), report_dir(root, n), rbps=["AUH"]) for n in (5, 7)
    }
    sites = {n: s.sites for n, s in loaded.items()}
    assert failed(check_across_lengths(sites, {n: s.excluded for n, s in loaded.items()})) == []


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
