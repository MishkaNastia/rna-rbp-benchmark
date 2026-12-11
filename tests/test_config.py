from pathlib import Path

import pytest
from omegaconf import DictConfig

from src.config import load_config
from src.verify.run import GROUPS

DEFAULT_ROOT = "/storage/research/dbmr_luisierlab/projects/rna_benchmark"


def test_prepare_config_composes(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv("RNA_BENCHMARK_ROOT", raising=False)
    cfg = load_config("prepare")
    assert cfg.paths.root == DEFAULT_ROOT
    assert cfg.paths.clip_dir == f"{DEFAULT_ROOT}/clip_processed"
    assert cfg.paths.sequences_dir == f"{DEFAULT_ROOT}/sequences"
    assert cfg.paths.models.coral.repo == f"{DEFAULT_ROOT}/Models/Coral"
    assert cfg.paths.models.coral.checkpoint == (
        f"{DEFAULT_ROOT}/Models/Coral/checkpoints/coral-epoch-9"
    )
    assert cfg.paths.models.coral.rna_encoder == f"{DEFAULT_ROOT}/Models/Coral/DNABERT-2-117M"
    assert cfg.paths.rbp_fasta == (
        f"{DEFAULT_ROOT}/protein_embedding_esm2raw/data/rbp_proteins_esm2_input.fasta"
    )
    assert cfg.paths.coral_protein_states == (
        f"{DEFAULT_ROOT}/CORAL/protein_embedding/coral_finetuned_esm2_states.pt"
    )
    assert cfg.paths.coral_attention_dir == (
        f"{DEFAULT_ROOT}/CORAL/results/eclip_l{cfg.data.length}_{cfg.data.split}_attention_profiles"
    )
    assert cfg.data.dir == f"{DEFAULT_ROOT}/clip_processed/eCLIP_HepG2"
    assert cfg.paths.rbp_sequences_dir == f"{DEFAULT_ROOT}/sequences/L{cfg.data.length}"
    assert cfg.paths.sequence_report_dir == (
        f"{DEFAULT_ROOT}/sequences/reports/L{cfg.data.length}/{cfg.data.split}"
    )


def test_prepare_holds_only_its_settings() -> None:
    assert set(load_config("prepare")) == {"paths", "data", "preprocessing"}


def test_verify_holds_only_its_settings() -> None:
    cfg = load_config("verify")
    assert set(cfg) == {"paths", "data", "verify"}
    assert list(cfg.verify.checks) == list(GROUPS)


def test_prepare_settings() -> None:
    """The defaults are valid; which split, length and replicates they pick is free to change."""
    cfg = load_config("prepare")
    assert (cfg.data.protocol, list(cfg.data.cell_lines)) == ("eCLIP", ["HepG2", "K562"])
    assert list(cfg.data.splits) == ["train", "val", "test"]
    assert cfg.data.split in cfg.data.splits
    assert cfg.data.length > 0 and cfg.data.length % 2 == 1
    assert set(cfg.data.replicates) <= {1, 2}
    assert len(cfg.preprocessing.drop_columns) == 5


def test_length_and_split_choose_the_output_folders() -> None:
    """The length picks the folder of RBP folders; the split picks the report (and file name)."""
    cfg = load_config("prepare", ["data.length=21", "data.split=val"])
    assert cfg.paths.rbp_sequences_dir.endswith("/sequences/L21")
    assert cfg.paths.sequence_report_dir.endswith("/sequences/reports/L21/val")


def storage_paths(paths: DictConfig) -> dict[str, str]:
    """Every storage path in ``cfg.paths`` by dotted key, nested groups (``models``) included."""
    found = {}
    for key in paths:
        if key in ("root", "output_dir"):
            continue
        value = paths[key]
        if isinstance(value, DictConfig):
            found.update({f"{key}.{sub}": path for sub, path in storage_paths(value).items()})
        else:
            found[key] = value
    return found


def test_root_from_env(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    monkeypatch.setenv("RNA_BENCHMARK_ROOT", str(tmp_path))
    cfg = load_config("prepare")
    found = storage_paths(cfg.paths)
    assert "models.coral.checkpoint" in found
    for key, path in found.items():
        assert Path(path).is_relative_to(tmp_path), key


def test_override() -> None:
    cfg = load_config("prepare", ["data.rbp=FUS", "data.replicate=2"])
    assert (cfg.data.rbp, cfg.data.replicate) == ("FUS", 2)
