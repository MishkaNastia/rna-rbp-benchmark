from pathlib import Path

import pytest

from src.config import load_config

DEFAULT_ROOT = "/storage/research/dbmr_luisierlab/projects/rna_benchmark"


def test_default_config_composes(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv("RNA_BENCHMARK_ROOT", raising=False)
    cfg = load_config()
    assert cfg.paths.root == DEFAULT_ROOT
    assert cfg.model.name == "baseline"
    assert cfg.paths.clip_dir == f"{DEFAULT_ROOT}/clip_processed"
    assert cfg.paths.sequences_dir == f"{DEFAULT_ROOT}/sequences"
    assert cfg.data.dir == f"{DEFAULT_ROOT}/clip_processed/eCLIP_HepG2"
    assert cfg.paths.sequence_set_dir == f"{DEFAULT_ROOT}/sequences/L101/train"


def test_shared_config_groups() -> None:
    cfg = load_config()
    assert {"paths", "data", "preprocessing"} <= set(cfg)
    assert "sequences" not in cfg
    assert (cfg.data.protocol, list(cfg.data.cell_lines)) == ("eCLIP", ["HepG2", "K562"])
    assert (cfg.data.split, cfg.data.length) == ("train", 101)
    assert list(cfg.data.splits) == ["train", "val", "test"]
    assert len(cfg.preprocessing.drop_columns) == 5


def test_length_and_split_choose_the_output_folder() -> None:
    cfg = load_config(["data.length=21", "data.split=val"])
    assert cfg.paths.sequence_set_dir.endswith("/sequences/L21/val")


def test_root_from_env(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    monkeypatch.setenv("RNA_BENCHMARK_ROOT", str(tmp_path))
    cfg = load_config()
    storage_keys = [key for key in cfg.paths if key not in ("root", "output_dir")]
    for key in storage_keys:
        assert Path(cfg.paths[key]).is_relative_to(tmp_path), key


def test_override() -> None:
    cfg = load_config(["data.rbp=FUS", "data.replicate=2"])
    assert (cfg.data.rbp, cfg.data.replicate) == ("FUS", 2)
