"""Step 9: `prepare_sequences` and the `python scripts/prepare_sequences.py` entry point."""

import logging
import os
import re
import shutil
import subprocess
import sys
from collections.abc import Iterator
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq
import pytest
from omegaconf import DictConfig

import src
import src.data.prepare as prepare_module
from src.config import load_config
from src.data import discover_split_files, process_files, select_files
from src.data.prepare import prepare_sequences, select_source_files
from src.data.sequence_set import (
    REPORT_FILES,
    REQUIRED_REPORT_FILES,
    load_sequence_set,
    rbp_files,
)
from tests.helpers import DATA_OVERRIDES, make_input_rows, write_split_file

REPO = Path(src.__file__).resolve().parents[1]
#: train files written below (dataset, RBP, replicate, shift); val and test files exist too
TRAIN = [
    ("eCLIP_HepG2", "AUH", 1, 0),
    ("eCLIP_HepG2", "AUH", 2, 0),
    ("eCLIP_K562", "AUH", 1, 0),
    ("eCLIP_K562", "QKI", 1, 50),
]
RBPS = ["AUH", "QKI"]
SITES_PER_FILE = {5: 8, 7: 6}  # g2 (5 nt) has windows at L=5 but not at L=7


@pytest.fixture
def root(tmp_path: Path) -> Path:
    """A storage root with a synthetic clip_processed/ (and an unconfigured iCLIP/)."""
    clip_dir = tmp_path / "clip_processed"
    for dataset, rbp, replicate, shift in TRAIN:
        for split in ["train", "val", "test"]:
            write_split_file(clip_dir, dataset, rbp, replicate, split, shift)
    write_split_file(clip_dir, "iCLIP", "FUS", 1, "train")
    return tmp_path


def config(root: Path, *overrides: str) -> DictConfig:
    return load_config(
        "prepare", [f"paths.root={root}", *DATA_OVERRIDES, "data.length=7", *overrides]
    )


def rbp_dir(root: Path, length: int = 7) -> Path:
    return root / "sequences" / f"L{length}"


def report_dir(root: Path, length: int = 7, split: str = "train") -> Path:
    return root / "sequences" / "reports" / f"L{length}" / split


def snapshot(root: Path) -> dict[Path, bytes]:
    """Every file under ``<root>/sequences`` with its bytes."""
    return {path: path.read_bytes() for path in sorted((root / "sequences").rglob("*.*"))}


def run_python(*args: str) -> subprocess.CompletedProcess:
    """Run ``python *args`` from the repository root.

    REPO goes first on PYTHONPATH, so the child imports the ``src`` of this tree: the
    editable install points to the main checkout, which differs in a worktree or a copy.
    """
    path = os.pathsep.join(filter(None, [str(REPO), os.environ.get("PYTHONPATH")]))
    return subprocess.run(
        [sys.executable, *args],
        cwd=REPO,
        env={**os.environ, "PYTHONPATH": path},
        capture_output=True,
        text=True,
        check=False,
    )


def run_cli(*args: str) -> subprocess.CompletedProcess:
    """Run the entry point with ``args`` followed by DATA_OVERRIDES."""
    return run_python(str(REPO / "scripts" / "prepare_sequences.py"), *args, *DATA_OVERRIDES)


@pytest.fixture
def log_file(tmp_path: Path) -> Iterator[Path]:
    """A log file the ``src`` loggers write to at INFO, as Hydra's for a command-line run.

    It starts with a line of an earlier run, as Hydra's log of a reused run folder does.
    """
    path = tmp_path / "hydra" / "prepare_sequences.log"
    path.parent.mkdir()
    path.write_text("line of an earlier run\n")
    handler = logging.FileHandler(path)
    package = logging.getLogger("src")
    level = package.level
    package.addHandler(handler)
    package.setLevel(logging.INFO)
    try:
        yield path
    finally:
        package.removeHandler(handler)
        package.setLevel(level)
        handler.close()


# The function


def test_writes_validated_outputs(root: Path) -> None:
    result = prepare_sequences(config(root))
    assert (result.rbp_dir, result.report_dir) == (rbp_dir(root), report_dir(root))
    assert result.files == {rbp: rbp_dir(root) / rbp / "train.parquet" for rbp in RBPS}
    files = sorted(p.relative_to(rbp_dir(root)).as_posix() for p in rbp_dir(root).rglob("*.*"))
    assert files == ["AUH/train.parquet", "QKI/train.parquet"]  # only RBP data in L7/
    # no log file given (a notebook run): the report has no log
    assert sorted(p.name for p in report_dir(root).iterdir()) == sorted(REQUIRED_REPORT_FILES)
    assert result.checks and all(result.checks.values())
    assert len(result.summary) == len(TRAIN)
    sites = sum(len(pd.read_parquet(path)) for path in result.files.values())
    assert sites == len(TRAIN) * SITES_PER_FILE[7]
    assert not list((root / "sequences").rglob("*staging*"))


def test_one_file_per_rbp_with_all_its_experiments(root: Path) -> None:
    """AUH/train.parquet holds the AUH sites of both cell lines and replicates, nothing else."""
    result = prepare_sequences(config(root))
    assert result.summary["rbp"].tolist() == ["AUH", "AUH", "AUH", "QKI"]  # grouped by RBP
    auh = pd.read_parquet(result.files["AUH"])
    assert set(auh["RBP"]) == {"AUH"}
    assert sorted(set(zip(auh["cell_line"], auh["replicate"], strict=True))) == [
        ("HepG2", 1),
        ("HepG2", 2),
        ("K562", 1),
    ]
    assert pq.ParquetFile(result.files["AUH"]).num_row_groups == 3  # one per source file
    qki = pd.read_parquet(result.files["QKI"])
    assert set(zip(qki["RBP"], qki["cell_line"], strict=True)) == {("QKI", "K562")}


def test_output_equals_the_notebook_functions(root: Path) -> None:
    cfg = config(root)
    result = prepare_sequences(cfg)
    files = discover_split_files(
        cfg.paths.clip_dir, ["eCLIP_HepG2", "eCLIP_K562"], cfg.data.splits, cfg.data.replicates
    ).files
    paths = select_files(files, "train").sort_values("rbp", kind="stable")["path"]
    expected = process_files(paths, 3, drop_columns=cfg.preprocessing.drop_columns)
    written = [pd.read_parquet(result.files[rbp]) for rbp in RBPS]
    pd.testing.assert_frame_equal(pd.concat(written, ignore_index=True), expected.sites)


def test_summary_and_excluded_sites_are_saved(root: Path) -> None:
    result = prepare_sequences(config(root))
    summary = pd.read_csv(result.report_dir / "summary.csv")
    assert summary["path"].tolist() == result.summary["path"].tolist()
    assert summary["final sites"].tolist() == [SITES_PER_FILE[7]] * len(TRAIN)
    excluded = pd.read_parquet(result.report_dir / "excluded.parquet")
    assert len(excluded) == summary["sites without window (removed)"].sum() == 2 * len(TRAIN)
    assert set(excluded["gene_id"]) == {"g2"}
    assert {"cell_line", "replicate", "split"} <= set(excluded.columns)


def test_resolved_config_is_saved(root: Path) -> None:
    result = prepare_sequences(config(root))
    text = (result.report_dir / "config.yaml").read_text()
    assert "${" not in text
    assert "length: 7" in text
    assert f"rbp_sequences_dir: {rbp_dir(root)}" in text
    assert f"sequence_report_dir: {report_dir(root)}" in text


@pytest.mark.parametrize("length", [6, 0, -7])
def test_invalid_length_writes_nothing(root: Path, length: int) -> None:
    with pytest.raises(ValueError, match="positive odd number"):
        prepare_sequences(config(root, f"data.length={length}"))
    assert not (root / "sequences").exists()


def test_existing_outputs_are_not_overwritten(root: Path) -> None:
    prepare_sequences(config(root))
    with pytest.raises(FileExistsError, match="preprocessing.overwrite=true"):
        prepare_sequences(config(root))
    result = prepare_sequences(config(root, "preprocessing.overwrite=true"))
    assert all(result.checks.values())


def test_rbp_files_without_a_report_still_block_a_run(root: Path) -> None:
    """Every <RBP>/<split>.parquet of the length and split is an existing output."""
    prepare_sequences(config(root))
    shutil.rmtree(report_dir(root))
    with pytest.raises(FileExistsError, match="2 outputs of length 7, split train"):
        prepare_sequences(config(root))


def test_splits_sit_next_to_each_other(root: Path) -> None:
    """A test run after a train run adds <RBP>/test.parquet and its own report."""
    train = prepare_sequences(config(root))
    test = prepare_sequences(config(root, "data.split=test"))
    assert all(train.checks.values()) and all(test.checks.values())
    assert sorted(p.name for p in (rbp_dir(root) / "AUH").iterdir()) == [
        "test.parquet",
        "train.parquet",
    ]
    assert report_dir(root).is_dir() and report_dir(root, split="test").is_dir()
    every_split = pd.read_parquet(rbp_dir(root) / "AUH")  # all files of the RBP folder
    assert set(every_split["split"]) == {"train", "test"}
    assert set(every_split["RBP"]) == {"AUH"}


def test_overwrite_replaces_the_whole_split(root: Path, caplog: pytest.LogCaptureFixture) -> None:
    """An overwrite deletes the split files of RBPs the new run leaves out; other splits stay."""
    prepare_sequences(config(root))
    prepare_sequences(config(root, "data.split=test"))
    old_log = report_dir(root) / "prepare_sequences.log"
    old_log.write_text("log of the earlier train run")
    caplog.set_level(logging.INFO, logger="src")
    result = prepare_sequences(
        config(root, "preprocessing.overwrite=true", "preprocessing.files=[{rbp: AUH}]")
    )
    assert list(result.files) == list(rbp_files(rbp_dir(root), "train")) == ["AUH"]
    assert list(rbp_files(rbp_dir(root), "test")) == RBPS  # the test split is untouched
    assert not old_log.exists()  # the report is replaced as a whole (this run has no log)
    stale = rbp_dir(root) / "QKI" / "train.parquet"
    assert f"deleting {stale}: from an earlier run, RBP not in this run" in caplog.messages
    assert pd.read_csv(report_dir(root) / "summary.csv")["rbp"].unique().tolist() == ["AUH"]


def test_overwrite_keeps_the_other_lengths(root: Path) -> None:
    """Overwriting L7 deletes stale <split>.parquet files of L7 only."""
    prepare_sequences(config(root, "data.length=5"))
    prepare_sequences(config(root))
    prepare_sequences(
        config(root, "preprocessing.overwrite=true", "preprocessing.files=[{rbp: AUH}]")
    )
    assert list(rbp_files(rbp_dir(root), "train")) == ["AUH"]
    assert list(rbp_files(rbp_dir(root, 5), "train")) == RBPS


def test_a_report_alone_blocks_a_run(root: Path) -> None:
    """A report without RBP files is an existing output too (e.g. RBP files sent elsewhere)."""
    first = prepare_sequences(config(root))
    for path in first.files.values():
        path.unlink()
    with pytest.raises(FileExistsError, match="4 outputs of length 7, split train"):
        prepare_sequences(config(root))


def test_a_failed_overwrite_keeps_the_previous_set(
    root: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The old set is only replaced after the new run passed validation."""
    prepare_sequences(config(root))
    before = snapshot(root)
    monkeypatch.setattr("src.data.prepare.check_sequence_files", lambda *a, **k: {"broken": False})
    with pytest.raises(ValueError, match="broken"):
        prepare_sequences(config(root, "preprocessing.overwrite=true"))
    assert snapshot(root) == before


def test_a_failed_log_copy_keeps_the_previous_set(
    root: Path, log_file: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The log is copied into staging before publishing starts, so a failed copy (e.g. the
    quota of the report's file system) leaves the previous set as it was."""
    prepare_sequences(config(root), log_file)
    before = snapshot(root)

    def quota_exceeded(*args: object) -> None:
        raise OSError(122, "Disk quota exceeded")

    monkeypatch.setattr("src.data.prepare._copy_log", quota_exceeded)
    with pytest.raises(OSError, match="quota"):
        prepare_sequences(
            config(root, "preprocessing.overwrite=true", "preprocessing.max_files=2"), log_file
        )
    assert snapshot(root) == before
    assert not list(root.rglob("*staging*"))


@pytest.mark.parametrize(
    ("call", "name"),
    [
        ("unlink", "excluded.parquet"),
        ("replace", "AUH/train.parquet"),
        ("replace", "sources.csv"),
        ("replace", "prepare_sequences.log"),
    ],
    ids=["removing the old report", "moving an RBP file", "moving the report", "moving the log"],
)
def test_a_crash_while_publishing_leaves_no_config_yaml(
    root: Path, log_file: Path, monkeypatch: pytest.MonkeyPatch, call: str, name: str
) -> None:
    """Publishing removes the old config.yaml first, moves the RBP files before the report
    and the new config.yaml last, so a report with config.yaml is always complete."""
    first = prepare_sequences(config(root), log_file)
    replace, unlink = os.replace, Path.unlink

    def failing_replace(source: str | Path, target: str | Path) -> None:
        if call == "replace" and Path(target).as_posix().endswith(name):
            raise OSError("crash")
        replace(source, target)

    def failing_unlink(self: Path, missing_ok: bool = False) -> None:
        if call == "unlink" and self == first.report_dir / name:
            raise OSError("crash")
        unlink(self, missing_ok=missing_ok)

    monkeypatch.setattr("src.data.prepare.os.replace", failing_replace)
    monkeypatch.setattr(Path, "unlink", failing_unlink)
    with pytest.raises(OSError, match="crash"):
        prepare_sequences(
            config(root, "preprocessing.overwrite=true", "preprocessing.max_files=2"), log_file
        )
    monkeypatch.undo()
    assert not (first.report_dir / "config.yaml").exists()
    with pytest.raises(FileNotFoundError, match="not a complete sequence set report"):
        load_sequence_set(first.rbp_dir, first.report_dir)
    assert not list(root.rglob("*staging*"))


@pytest.mark.parametrize(
    "override",
    [
        "preprocessing.overwrite=no",
        "preprocessing.overwrite='false'",
        "preprocessing.overwrite=0",
        "preprocessing.validate=off",
    ],
)
def test_settings_that_are_not_true_or_false_are_refused(root: Path, override: str) -> None:
    """Hydra reads no, off or 'false' as text, which Python counts as true."""
    prepare_sequences(config(root))
    before = snapshot(root)
    with pytest.raises(TypeError, match="must be true or false"):
        prepare_sequences(config(root, override, "preprocessing.files=[{rbp: AUH}]"))
    assert snapshot(root) == before


@pytest.mark.parametrize("value", ["-1", "0", "1.5", "true", "'2'"])
def test_max_files_must_be_a_positive_whole_number(root: Path, value: str) -> None:
    """-1 would take all files but the last (pandas head); an overwrite would then delete the
    RBP files of the files left out."""
    with pytest.raises(ValueError, match="max_files must be a positive whole number or null"):
        prepare_sequences(config(root, f"preprocessing.max_files={value}"))
    assert not (root / "sequences").exists()


@pytest.mark.parametrize("name", ["_old_AUH", ".AUH"])
def test_rbp_folders_that_readers_skip_are_refused_before_processing(
    root: Path, monkeypatch: pytest.MonkeyPatch, name: str
) -> None:
    """rbp_files skips such folders, so their sites could never be published."""
    write_split_file(root / "clip_processed", "eCLIP_HepG2", name, 1, "train")
    monkeypatch.setattr(
        "src.data.prepare.write_site_tables", lambda *a, **k: pytest.fail("processed")
    )
    with pytest.raises(ValueError, match=re.escape(f"RBP folders ['{name}'] start with")):
        prepare_sequences(config(root))


def test_a_bad_source_file_stops_the_run_before_processing(
    root: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The last file in processing order is not Parquet: no file is processed."""
    (root / "clip_processed" / "eCLIP_K562" / "QKI" / "rep1_train.parquet").write_bytes(b"x")
    monkeypatch.setattr(
        "src.data.prepare.write_site_tables", lambda *a, **k: pytest.fail("processed")
    )
    with pytest.raises(ValueError, match="every source file opens as Parquet"):
        prepare_sequences(config(root))


def test_a_source_file_changed_during_the_run_stops_it(
    root: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The source files are fingerprinted again after processing."""
    source = root / "clip_processed" / "eCLIP_HepG2" / "AUH" / "rep1_train.parquet"
    write = prepare_module.write_site_tables

    def write_then_change(*args: object, **kwargs: object) -> pd.DataFrame:
        summary = write(*args, **kwargs)
        with source.open("ab") as handle:
            handle.write(b"x")
        return summary

    monkeypatch.setattr("src.data.prepare.write_site_tables", write_then_change)
    with pytest.raises(ValueError, match="source files: same SHA-256"):
        prepare_sequences(config(root))
    assert rbp_files(rbp_dir(root), "train") == {}


def test_a_source_file_without_final_sites(root: Path) -> None:
    """Every site of K562 QKI is in a gene shorter than L: QKI/train.parquet has no rows."""
    rows = make_input_rows().drop(columns="dataset")
    rows = rows[rows["gene_id"].isin(["g2", "g3"])].reset_index(drop=True)
    rows["RBP"] = [["QKI"] * len(positions) for positions in rows["pos_col"]]
    rows.to_parquet(root / "clip_processed" / "eCLIP_K562" / "QKI" / "rep1_train.parquet")
    result = prepare_sequences(config(root))
    assert all(result.checks.values())
    assert pq.ParquetFile(result.files["QKI"]).metadata.num_rows == 0
    assert len(load_sequence_set(result.rbp_dir, result.report_dir, rbps=["QKI"]).sites) == 0


def test_report_log_holds_this_run_only(root: Path, log_file: Path) -> None:
    """The report's log is the part of the log file written during its run: not the earlier
    line, not the L5 run that wrote to the same file before."""
    prepare_sequences(config(root, "data.length=5"), log_file)
    prepare_sequences(config(root), log_file)
    log = (report_dir(root) / "prepare_sequences.log").read_text()
    assert "sequence length 7 (window radius 3), split train" in log
    assert "wrote AUH/train.parquet: 18 sites from 3 files" in log
    assert "publishing 24 sites of 2 RBPs from 4 files" in log
    assert "sequence length 5" not in log and "earlier run" not in log
    log5 = (report_dir(root, 5) / "prepare_sequences.log").read_text()
    assert "sequence length 5" in log5
    assert "length 7" not in log5 and "earlier run" not in log5


@pytest.mark.parametrize("setup", ["none", "basicConfig"])
def test_a_run_leaves_the_console_logging_alone(root: Path, setup: str) -> None:
    """Outside Hydra a run adds no handler and changes no level. Without any logging setup
    (a fresh notebook kernel) its warnings still reach stderr; with ``basicConfig`` (root at
    WARNING) no INFO line is printed."""
    code = "\n".join(
        [
            "import logging, sys",
            "from src.config import load_config",
            "from src.data.prepare import prepare_sequences",
            "logging.basicConfig()" if setup == "basicConfig" else "",
            "prepare_sequences(load_config('prepare', sys.argv[1:]))",
        ]
    )
    done = run_python("-c", code, f"paths.root={root}", *DATA_OVERRIDES, "data.length=7")
    assert done.returncode == 0, done.stderr
    assert "discovery: unexpected iCLIP" in done.stderr  # the unconfigured iCLIP/ folder
    assert "sequence length 7" not in done.stderr
    assert (report_dir(root) / "config.yaml").exists()


def test_staging_is_removed_when_a_staging_folder_cannot_be_created(
    root: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The RBP staging folder fails (e.g. no write access to rbp_sequences_dir); the report
    staging folder, made just before, is removed too."""
    mkdir = Path.mkdir

    def refuse(self: Path, *args: object, **kwargs: object) -> None:
        if self.parent == rbp_dir(root) and ".staging-" in self.name:
            raise PermissionError(13, "Permission denied", str(self))
        mkdir(self, *args, **kwargs)

    monkeypatch.setattr(Path, "mkdir", refuse)
    with pytest.raises(PermissionError):
        prepare_sequences(config(root))
    monkeypatch.undo()
    assert not list(root.rglob("*staging*"))


def test_file_selection(root: Path) -> None:
    one = prepare_sequences(
        config(root, "preprocessing.files=[{cell_line: HepG2, rbp: AUH, replicate: 1}]")
    )
    assert one.summary["path"].str.endswith("eCLIP_HepG2/AUH/rep1_train.parquet").all()
    assert len(one.summary) == 1
    two = prepare_sequences(config(root, "preprocessing.max_files=2", "data.length=5"))
    assert len(two.summary) == 2
    with pytest.raises(ValueError, match="No file matches"):
        prepare_sequences(config(root, "preprocessing.files=[{rbp: FUS}]", "data.length=3"))


def test_failed_validation_moves_nothing(root: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr("src.data.prepare.check_sequence_files", lambda *a, **k: {"broken": False})
    with pytest.raises(ValueError, match="check\\(s\\) failed: \\['broken'\\]"):
        prepare_sequences(config(root))
    assert rbp_files(rbp_dir(root), "train") == {}
    assert not report_dir(root).exists() or not any(report_dir(root).iterdir())
    assert not list((root / "sequences").rglob(".*staging*"))


def test_outputs_are_staged_next_to_their_destination(
    root: Path, log_file: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Every move stays inside the folder it moves to, so it never crosses file systems.

    The RBP folder and the report can be on different file systems (e.g. scratch and
    research storage), where ``os.replace`` between them fails (EXDEV).
    """
    moves = []
    replace = os.replace

    def record(source: str | Path, target: str | Path) -> None:
        moves.append((Path(source), Path(target)))
        replace(source, target)

    monkeypatch.setattr("src.data.prepare.os.replace", record)
    data, records = root / "data" / "L7", root / "records" / "L7" / "train"
    prepare_sequences(
        config(root, f"paths.rbp_sequences_dir={data}", f"paths.sequence_report_dir={records}"),
        log_file,
    )
    targets = [target for _, target in moves]
    assert sorted(targets) == sorted(
        [data / rbp / "train.parquet" for rbp in RBPS] + [records / name for name in REPORT_FILES]
    )
    for source, target in moves:
        top = data if target.is_relative_to(data) else records.parent
        assert source.is_relative_to(top), (source, target)
    # the RBP files first, the report after them, config.yaml last
    assert targets[: len(RBPS)] == [data / rbp / "train.parquet" for rbp in RBPS]
    assert targets[-1] == records / "config.yaml"
    assert not list(root.rglob("*staging*"))


def test_select_source_files_matches_the_run(root: Path) -> None:
    cfg = config(root, "preprocessing.max_files=3")
    files, issues = select_source_files(cfg)
    assert len(files) == 3 and (files["split"] == "train").all()
    result = prepare_sequences(cfg)
    assert result.summary["path"].tolist() == [str(p) for p in files["path"]]
    assert issues.equals(result.issues)


def test_select_source_files_groups_by_rbp_after_max_files(root: Path) -> None:
    """Grouped by RBP, after max_files took the first files in discovery order.

    Discovery order: HepG2 AUH rep1, HepG2 AUH rep2, HepG2 QKI rep1, K562 AUH rep1,
    K562 QKI rep1.
    """
    write_split_file(root / "clip_processed", "eCLIP_HepG2", "QKI", 1, "train")
    files, _ = select_source_files(config(root))
    assert list(zip(files["cell_line"], files["rbp"], files["replicate"], strict=True)) == [
        ("HepG2", "AUH", 1),
        ("HepG2", "AUH", 2),
        ("K562", "AUH", 1),
        ("HepG2", "QKI", 1),
        ("K562", "QKI", 1),
    ]
    first, _ = select_source_files(config(root, "preprocessing.max_files=3"))
    assert list(zip(first["cell_line"], first["rbp"], first["replicate"], strict=True)) == [
        ("HepG2", "AUH", 1),
        ("HepG2", "AUH", 2),
        ("HepG2", "QKI", 1),
    ]


def test_discovery_issues_are_reported(root: Path) -> None:
    issues = prepare_sequences(config(root)).issues
    assert ("unexpected", "iCLIP") in set(zip(issues["kind"], issues["item"], strict=True))
    missing = issues[issues["kind"] == "missing"]
    assert set(zip(missing["dataset"], missing["rbp"], strict=True)) == {
        ("eCLIP_K562", "AUH"),
        ("eCLIP_K562", "QKI"),
    }


# The command line


def test_cli_single_run(root: Path) -> None:
    run_dir = root / "hydra_run"
    done = run_cli(f"paths.root={root}", "data.length=7", f"hydra.run.dir={run_dir}")
    assert done.returncode == 0, done.stderr
    assert sorted(p.name for p in report_dir(root).iterdir()) == sorted(REPORT_FILES)
    assert list(rbp_files(rbp_dir(root), "train")) == RBPS
    log = (report_dir(root) / "prepare_sequences.log").read_text()
    assert "validation PASS: site_id unique" in log
    assert "[4/4] eCLIP_K562/QKI/rep1_train.parquet" in log
    assert "wrote AUH/train.parquet: 18 sites from 3 files" in log
    assert (run_dir / ".hydra" / "config.yaml").exists()
    assert (run_dir / "prepare_sequences.log").exists()


def test_cli_report_log_holds_only_its_run(root: Path) -> None:
    """Hydra appends to the log of a reused run folder; the report's log has one run."""
    run_dir = root / "hydra_run"
    for length in (5, 7):
        done = run_cli(f"paths.root={root}", f"data.length={length}", f"hydra.run.dir={run_dir}")
        assert done.returncode == 0, done.stderr
    hydra_log = (run_dir / "prepare_sequences.log").read_text()
    assert "sequence length 5" in hydra_log and "sequence length 7" in hydra_log
    log = (report_dir(root) / "prepare_sequences.log").read_text()
    assert "sequence length 7" in log and "sequence length 5" not in log


def test_cli_multirun_one_set_per_length(root: Path) -> None:
    done = run_cli("-m", f"paths.root={root}", "data.length=5,7", f"hydra.sweep.dir={root}/multi")
    assert done.returncode == 0, done.stderr
    ids = {}
    for length in (5, 7):
        files = rbp_files(rbp_dir(root, length), "train")
        sites = pd.concat([pd.read_parquet(path) for path in files.values()])
        assert (sites["length"] == length).all()
        assert len(sites) == len(TRAIN) * SITES_PER_FILE[length]
        ids[length] = set(sites["site_id"])
    assert ids[7] < ids[5]
    assert len(list((root / "multi").glob("*/prepare_sequences.log"))) == 2


def test_cli_rejects_an_even_length(root: Path) -> None:
    done = run_cli(f"paths.root={root}", "data.length=100", f"hydra.run.dir={root}/run")
    assert done.returncode != 0
    assert "positive odd number" in done.stderr
    assert not (root / "sequences").exists()
