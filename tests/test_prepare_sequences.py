"""Step 9: `prepare_sequences` and the `python -m src.data.prepare_sequences` entry point."""

import os
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest
from omegaconf import DictConfig

import src
from src.config import load_config
from src.data import discover_split_files, process_files, select_files
from src.data.prepare_sequences import OUTPUT_FILES, prepare_sequences, select_source_files
from tests.helpers import write_split_file

REPO = Path(src.__file__).resolve().parents[1]
#: train files written below (dataset, RBP, replicate, shift); val and test files exist too
TRAIN = [
    ("eCLIP_HepG2", "AUH", 1, 0),
    ("eCLIP_HepG2", "AUH", 2, 0),
    ("eCLIP_K562", "AUH", 1, 0),
    ("eCLIP_K562", "QKI", 1, 50),
]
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
    return load_config([f"paths.root={root}", "data.length=7", *overrides])


def out_dir(root: Path, length: int = 7) -> Path:
    return root / "sequences" / f"L{length}" / "train"


def run_cli(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, "-m", "src.data.prepare_sequences", *args],
        cwd=REPO,
        env=dict(os.environ),
        capture_output=True,
        text=True,
        check=False,
    )


# The function


def test_writes_validated_outputs(root: Path) -> None:
    result = prepare_sequences(config(root))
    assert result.out_dir == out_dir(root)
    assert sorted(p.name for p in result.out_dir.iterdir()) == sorted(
        name for name in OUTPUT_FILES if name != "prepare_sequences.log"
    )
    assert result.checks and all(result.checks.values())
    assert len(result.summary) == len(TRAIN)
    assert len(pd.read_parquet(result.sequences)) == len(TRAIN) * SITES_PER_FILE[7]
    assert not list(result.out_dir.parent.glob(".*staging*"))


def test_output_equals_the_notebook_functions(root: Path) -> None:
    cfg = config(root)
    result = prepare_sequences(cfg)
    files = discover_split_files(
        cfg.paths.clip_dir, ["eCLIP_HepG2", "eCLIP_K562"], cfg.data.splits, cfg.data.replicates
    ).files
    paths = select_files(files, "train")["path"]
    expected = process_files(paths, 3, drop_columns=cfg.preprocessing.drop_columns)
    pd.testing.assert_frame_equal(pd.read_parquet(result.sequences), expected.sites)


def test_summary_and_excluded_sites_are_saved(root: Path) -> None:
    result = prepare_sequences(config(root))
    summary = pd.read_csv(result.out_dir / "summary.csv")
    assert summary["path"].tolist() == result.summary["path"].tolist()
    assert summary["final sites"].tolist() == [SITES_PER_FILE[7]] * len(TRAIN)
    excluded = pd.read_parquet(result.out_dir / "excluded.parquet")
    assert len(excluded) == summary["sites without window (removed)"].sum() == 2 * len(TRAIN)
    assert set(excluded["gene_id"]) == {"g2"}
    assert {"cell_line", "replicate", "split"} <= set(excluded.columns)


def test_resolved_config_is_saved(root: Path) -> None:
    result = prepare_sequences(config(root))
    text = (result.out_dir / "config.yaml").read_text()
    assert "${" not in text
    assert "length: 7" in text
    assert f"sequence_set_dir: {out_dir(root)}" in text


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
    monkeypatch.setattr(
        "src.data.prepare_sequences.check_sequences_file", lambda *a, **k: {"broken": False}
    )
    with pytest.raises(ValueError, match="check\\(s\\) failed: \\['broken'\\]"):
        prepare_sequences(config(root))
    assert not any(out_dir(root).glob("*")) if out_dir(root).exists() else True
    assert not list((root / "sequences" / "L7").glob(".*staging*"))


def test_select_source_files_matches_the_run(root: Path) -> None:
    cfg = config(root, "preprocessing.max_files=3")
    files, issues = select_source_files(cfg)
    assert len(files) == 3 and (files["split"] == "train").all()
    result = prepare_sequences(cfg)
    assert result.summary["path"].tolist() == [str(p) for p in files["path"]]
    assert issues.equals(result.issues)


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
    outputs = out_dir(root)
    assert sorted(p.name for p in outputs.iterdir()) == sorted(OUTPUT_FILES)
    log = (outputs / "prepare_sequences.log").read_text()
    assert "validation PASS: site_id unique" in log
    assert "[4/4] eCLIP_K562/QKI/rep1_train.parquet" in log
    assert (run_dir / ".hydra" / "config.yaml").exists()
    assert (run_dir / "prepare_sequences.log").exists()


def test_cli_multirun_one_set_per_length(root: Path) -> None:
    done = run_cli("-m", f"paths.root={root}", "data.length=5,7", f"hydra.sweep.dir={root}/multi")
    assert done.returncode == 0, done.stderr
    ids = {}
    for length in (5, 7):
        sites = pd.read_parquet(out_dir(root, length) / "sequences.parquet")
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
