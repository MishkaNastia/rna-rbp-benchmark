from pathlib import Path

import pandas as pd
import pytest

from src.data.discover import (
    cell_line_of,
    dataset_dirs,
    discover_split_files,
    format_tree,
    parse_split_path,
    rbp_overlap,
    summarize_split_files,
)

SPLITS = ["train", "val", "test"]


def touch(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.touch()


@pytest.fixture
def clip_dir(tmp_path: Path) -> Path:
    """HepG2: AUH complete; QKI rep1 without test, no rep2, a stray file. iCLIP not configured."""
    hepg2 = tmp_path / "eCLIP_HepG2"
    for rep in (1, 2):
        for split in SPLITS:
            touch(hepg2 / "AUH" / f"rep{rep}_{split}.parquet")
        touch(hepg2 / "AUH" / f"rep{rep}_report.json")
    touch(hepg2 / "AUH" / "gtfs" / "AUH.gtf")
    touch(hepg2 / "QKI" / "rep1_train.parquet")
    touch(hepg2 / "QKI" / "rep1_val.parquet")
    touch(hepg2 / "QKI" / "rep3_train.parquet")
    touch(hepg2 / "QKI" / "notes.txt")
    touch(tmp_path / "iCLIP" / "FUS" / "rep1_train.parquet")
    return tmp_path


def test_cell_line_of() -> None:
    assert cell_line_of("eCLIP_HepG2") == "HepG2"
    assert cell_line_of("eCLIP_K562") == "K562"
    with pytest.raises(ValueError, match="<protocol>_<cell_line>"):
        cell_line_of("iCLIP")


def test_discover_files(clip_dir: Path) -> None:
    found = discover_split_files(clip_dir, ["eCLIP_HepG2", "eCLIP_K562"], SPLITS, [1, 2])
    files = found.files
    assert len(files) == 8
    assert set(files["cell_line"]) == {"HepG2"}
    assert files.groupby("rbp").size().to_dict() == {"AUH": 6, "QKI": 2}
    assert list(files.loc[files["rbp"] == "AUH", "split"])[:3] == SPLITS
    assert all(Path(p).is_file() for p in files["path"])


def test_discover_issues(clip_dir: Path) -> None:
    found = discover_split_files(clip_dir, ["eCLIP_HepG2", "eCLIP_K562"], SPLITS, [1, 2])
    issues = {(row.kind, row.item) for row in found.issues.itertuples()}
    assert issues == {
        ("unexpected", "iCLIP"),
        ("missing", "eCLIP_K562"),
        ("missing", "rep1_test.parquet"),
        ("missing", "rep2"),
        ("unexpected", "rep3_train.parquet"),
        ("unexpected", "notes.txt"),
    }


def test_discover_missing_clip_dir(tmp_path: Path) -> None:
    with pytest.raises(FileNotFoundError):
        discover_split_files(tmp_path / "nope", ["eCLIP_HepG2"], SPLITS, [1])


def test_format_tree(clip_dir: Path) -> None:
    tree = format_tree(clip_dir, n_rbps=1).splitlines()
    assert tree[0] == f"{clip_dir.name}/"
    assert "├── eCLIP_HepG2/  (2 entries)" in tree
    assert "│   ├── AUH/" in tree
    assert "│   │   ├── gtfs/  (1 files)" in tree
    assert "│   │   ├── rep1_train.parquet" in tree
    assert "│   └── ... 1 more" in tree


def test_summarize_split_files(clip_dir: Path) -> None:
    files = discover_split_files(clip_dir, ["eCLIP_HepG2"], SPLITS, [1, 2]).files
    summary = summarize_split_files(files)
    assert summary.loc["HepG2"].tolist() == [2, 3, 8]
    assert summary.loc["total"].tolist() == [2, 3, 8]


def test_rbp_overlap() -> None:
    files = pd.DataFrame(
        {"cell_line": ["HepG2", "HepG2", "K562", "K562"], "rbp": ["AUH", "QKI", "AUH", "FUS"]}
    )
    assert rbp_overlap(files).to_dict() == {"in all": 1, "only HepG2": 1, "only K562": 1}


@pytest.mark.parametrize(
    ("path", "expected"),
    [
        (
            "clip_processed/eCLIP_HepG2/AUH/rep2_train.parquet",
            ("eCLIP_HepG2", "HepG2", "AUH", 2, "train"),
        ),
        (
            "/data/clip/eCLIP_K562/HNRNPU/rep1_test.parquet",
            ("eCLIP_K562", "K562", "HNRNPU", 1, "test"),
        ),
        ("eCLIP_HepG2/QKI/rep12_val.parquet", ("eCLIP_HepG2", "HepG2", "QKI", 12, "val")),
    ],
)
def test_parse_split_path(path: str, expected: tuple) -> None:
    info = parse_split_path(path)
    assert (info.dataset, info.cell_line, info.rbp, info.replicate, info.split) == expected
    assert info.path == Path(path)
    assert isinstance(info.replicate, int)


@pytest.mark.parametrize(
    ("path", "message"),
    [
        ("clip_processed/eCLIP_HepG2/AUH/rep2_train.csv", "split file name"),
        ("clip_processed/eCLIP_HepG2/AUH/train.parquet", "split file name"),
        ("clip_processed/eCLIP_HepG2/AUH/repX_train.parquet", "split file name"),
        ("clip_processed/eCLIP_HepG2/AUH/rep1_report.json", "split file name"),
        ("rep1_train.parquet", "Expected <dataset>/<RBP>/"),
        ("AUH/rep1_train.parquet", "Expected <dataset>/<RBP>/"),
        ("clip_processed/iCLIP/FUS/rep1_train.parquet", "<protocol>_<cell_line>"),
    ],
)
def test_parse_split_path_rejects_invalid_paths(path: str, message: str) -> None:
    with pytest.raises(ValueError, match=message):
        parse_split_path(path)


def test_parse_split_path_checks_configured_splits() -> None:
    assert parse_split_path("eCLIP_HepG2/AUH/rep1_val.parquet", SPLITS).split == "val"
    with pytest.raises(ValueError, match="Split 'dev' not in"):
        parse_split_path("eCLIP_HepG2/AUH/rep1_dev.parquet", SPLITS)


def test_parse_split_path_agrees_with_discovery(clip_dir: Path) -> None:
    files = discover_split_files(clip_dir, ["eCLIP_HepG2"], SPLITS, [1, 2]).files
    for row in files.itertuples():
        info = parse_split_path(row.path)
        assert (info.cell_line, info.rbp, info.replicate, info.split, info.dataset) == (
            row.cell_line,
            row.rbp,
            row.replicate,
            row.split,
            row.dataset,
        )


def test_dataset_dirs() -> None:
    assert dataset_dirs("eCLIP", ["HepG2", "K562"]) == ["eCLIP_HepG2", "eCLIP_K562"]
    assert dataset_dirs("eCLIP", []) == []
    with pytest.raises(ValueError, match="<protocol>_<cell_line>"):
        dataset_dirs("iCLIP-v2", ["HeLa"])
