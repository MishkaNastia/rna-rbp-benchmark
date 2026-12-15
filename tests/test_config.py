from pathlib import Path

import pytest
from omegaconf import DictConfig

from src.config import load_config
from src.coral_pipeline.rna_fm_context_compare import prepared_dir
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


def test_rna_fm_context_shares_the_model_and_the_preprocessing() -> None:
    """The context experiment takes the model from coral_rna_fm.yaml (an override must not
    change it) and repeats the preprocessing of prepare.yaml, which it cannot include."""
    cfg = load_config("coral_rna_fm_context")
    rna_fm, prepare = load_config("coral_rna_fm"), load_config("prepare")
    assert cfg.model == rna_fm.model
    assert cfg.context.checkpoint == rna_fm.evaluate.checkpoint
    for key in ("drop_columns", "validate", "files", "max_files"):
        assert cfg.preprocessing[key] == prepare.preprocessing[key], key
    assert (list(cfg.data.cell_lines), cfg.data.length) == (["HepG2"], 1001)
    assert cfg.context.slice_length < cfg.data.length
    assert cfg.paths.coral_rna_fm_context_dir.endswith(
        "/predictions/coral_rna_fm/eclip_context_l1001_test"
    )
    assert str(prepared_dir(cfg, cfg.context.slice_length)).endswith("/sequences/L201")
    assert cfg.paths.rbp_sequences_dir.endswith("/sequences/L1001")  # unchanged by the helper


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


#: Storage paths deliberately outside ``paths.root``: temporary files on scratch (CLAUDE.md:
#: large intermediate files go there), the lab's reference genome and its GENCODE annotation.
# Shared resources outside paths.root: scratch, and the reference data this repository reads but
# does not produce (the genome and its GENCODE and RepeatMasker annotations, the raw eCLIP
# crosslinks, the RBP motif collection), all under paths.external.
OUTSIDE_ROOT = {
    "external",
    "scratch_dir",
    "coral_hydra_rna_context_work_dir",
    "genome_fasta",
    "gencode_gtf",
    "rmsk_gtf",
    "clip_gff_dir",
    "rbp_motif_meme",
}


def test_root_from_env(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    monkeypatch.setenv("RNA_BENCHMARK_ROOT", str(tmp_path))
    cfg = load_config("prepare")
    found = storage_paths(cfg.paths)
    assert "models.coral.checkpoint" in found
    for key, path in found.items():  # under the root exactly when not listed as outside it
        assert Path(path).is_relative_to(tmp_path) != (key in OUTSIDE_ROOT), key


def test_hydra_rna_context_shares_the_model_and_the_preprocessing() -> None:
    cfg = load_config("coral_hydra_rna_context")
    hydra_rna, prepare = load_config("coral_hydra_rna"), load_config("prepare")
    assert cfg.model == hydra_rna.model
    for key in ("drop_columns", "validate", "files", "max_files"):
        assert cfg.preprocessing[key] == prepare.preprocessing[key], key
    assert (list(cfg.data.cell_lines), cfg.data.length) == (["HepG2", "K562"], 1001)
    assert cfg.paths.coral_hydra_rna_context_work_dir.startswith("/storage/scratch/")
    assert Path(f"{cfg.paths.genome_fasta}.fai").name == "GRCh38.p14.genome.fa.fai"


def test_override() -> None:
    cfg = load_config("prepare", ["data.rbp=FUS", "data.replicate=2"])
    assert (cfg.data.rbp, cfg.data.replicate) == ("FUS", 2)


def test_failure_analysis_holds_only_its_settings() -> None:
    """The unify stage's runs and subsets are consistent, and every arm names its training set.

    The baseline stage compares and draws only runs of its subset.
    """
    from src.failure_analysis.unify import runs, subsets

    cfg = load_config("failure_analysis")
    assert set(cfg) == {
        "paths",
        "data",
        "unify",
        "baseline",
        "similarity",
        "site_features",
        "features",
        "pairs",
    }
    ids = [run.id for run in runs(cfg)]
    assert len(ids) == len(set(ids)) == 8
    assert subsets(cfg)["all_runs"] == ids
    p = cfg.pairs  # P5: stage-8 encoders and the window-length runs are analysed runs
    assert len(p.rna_native) == 2
    assert {p.dnabert2, *p.rna_native, *p.reference, *p.lengths} <= set(ids)
    assert set(p.model.interactions) <= {*p.model.continuous, *p.model.protein, "region"}
    assert {run.arm for run in runs(cfg) if run.length == 1001} == set(cfg.unify.arms)
    for name, arm in cfg.unify.arms.items():
        assert {"split", "fold", "files", "epoch_selection"} <= set(arm.training), name
        assert "{length}" in arm.dir or len(arm.lengths) == 1, name
    assert cfg.paths.failure_analysis_dir.endswith("/results/failure_analysis")
    assert cfg.unify.arms.pretrained_dnabert2.reference_checkpoint == (
        cfg.paths.models.coral.checkpoint
    )
    b = cfg.baseline
    analysed = subsets(cfg)[b.subset]
    assert set(analysed) == set(ids)
    assert set(subsets(cfg)[b.sensitivity_subset]) <= set(analysed)
    for family, pairs in b.comparisons.items():
        for a, c in pairs:
            assert a in analysed and c in analysed and a != c, family
    figure_runs = [*b.figures.encoders, *b.figures.reference, *b.figures.lengths]
    assert set(figure_runs) <= set(analysed)
    assert set(figure_runs) <= set(b.figures.labels)
    assert b.threshold == 0.0  # the original rule; no threshold is tuned on the test sites
