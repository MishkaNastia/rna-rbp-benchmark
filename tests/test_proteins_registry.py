"""Task ``proteins``: against the committed registry, and against the collaborator's original scripts.

The originals are not part of this repository (a colleague's code, not ours to publish), so the
tests that compare with them are skipped where they are absent.
"""

from __future__ import annotations

import filecmp
import importlib.util
import shutil
import sys
from pathlib import Path

import pytest

from src.config import load_config
from src.proteins import registry

ROOT = Path(__file__).resolve().parents[1]
ORIGINALS = ROOT / "scripts" / "originals" / "protein_embedding"
# A colleague's scripts, kept on this machine but never in the repository: the tests that compare
# against them are skipped where they are absent. The committed registry below pins the same
# outputs, so the checks that matter for reproduction still run.
needs_originals = pytest.mark.skipif(
    not ORIGINALS.is_dir(), reason="the collaborator's original scripts are not on this machine"
)
COMMITTED = ROOT / "metadata" / "rbp_registry"
MAX_RESIDUES = 5

MANIFESTS = {
    "hg38_eCLIP_HepG2.yaml": "- name: AARS\n  seq_technique: eCLIP\n  files:\n    - /d/a.gff\n"
    "- name: TDP43\n  seq_technique: eCLIP\n  files:\n    - /d/b.gff\n    - /d/c.gff\n"
    "- name: NOPE\n  files:\n    - /d/n.gff\n- name: TWIN\n  files:\n    - /d/t.gff\n",
    "hg38_iCLIP.yaml": "# comment\n- name: TDP43\n  files:\n    - /d/x-HeLa-1.gff\n"
    "- name: LONELY\n  files:\n    - /d/y-293-2.gff\n",
    "hg19_eCLIP_K562.yaml": "- name: AARS\n  files:\n    - /d/old.gff\n",
}


def record(accession: str, symbol: str, sequence: str, name: str | None = None) -> dict:
    description = {"recommendedName": {"fullName": {"value": name}}} if name else {}
    return {
        "primaryAccession": accession,
        "genes": [{"geneName": {"value": symbol}}],
        "sequence": {"value": sequence},
        "proteinDescription": description,
    }


def fake_uniprot(symbol: str, reviewed_only: bool, *_) -> list[dict]:
    """Reviewed hit, unreviewed-only hit, no hit, and an ambiguous symbol."""
    reviewed = {
        "AARS1": [record("P1", "AARS1", "ACDEFGH", "Alanine tRNA ligase")],
        "TARDBP": [record("P2", "TARDBP", "ACD", "TDP-43")],
        "TWIN": [record("P3", "TWIN", "AC"), record("P4", "TWIN", "AD")],
    }
    unreviewed = {"LONELY": [record("A0", "LONELY", "ACDEF")]}
    return reviewed.get(symbol, []) if reviewed_only else unreviewed.get(symbol, [])


def original(name: str):
    spec = importlib.util.spec_from_file_location(name, ORIGINALS / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def config(output_dir: Path, *overrides: str):
    return load_config("proteins", [f"proteins.output_dir={output_dir}", *overrides])


def assert_same_files(theirs: Path, ours: Path, names: list[str]) -> None:
    match, mismatch, errors = filecmp.cmpfiles(theirs, ours, names, shallow=False)
    assert (match, mismatch, errors) == (names, [], [])


@pytest.fixture
def manifest_dir(tmp_path: Path) -> Path:
    for name, text in MANIFESTS.items():
        (tmp_path / "manifest").mkdir(exist_ok=True)
        (tmp_path / "manifest" / name).write_text(text, encoding="utf-8")
    return tmp_path / "manifest"


@pytest.fixture
def resolved(tmp_path: Path, manifest_dir: Path, monkeypatch) -> tuple[Path, Path]:
    """Step resolve run by the original (``theirs``) and by us (``ours``), no network."""
    theirs, ours = tmp_path / "theirs", tmp_path / "ours"
    if not ORIGINALS.is_dir():
        pytest.skip("the collaborator's original scripts are not on this machine")
    script = original("prepare_rbp_proteins")
    for module in (script, registry):
        monkeypatch.setattr(module, "search_uniprot", fake_uniprot)
        monkeypatch.setattr(module.time, "sleep", lambda _: None)
    monkeypatch.setattr(
        sys,
        "argv",
        ["x", "--manifest-dir", str(manifest_dir), "--output-dir", str(theirs), "--all-manifests"],
    )
    script.main()
    registry.resolve_proteins(config(ours, f"proteins.manifest_dir={manifest_dir}"))
    return theirs, ours


@pytest.mark.parametrize("include_hg19", [False, True])
def test_manifest_rows_have_the_rbpkit_shape(manifest_dir: Path, include_hg19: bool) -> None:
    """One row per RBP and cell line, with hg19 manifests only when asked for."""
    aliases = dict(load_config("proteins").proteins.aliases)
    rows = registry.collect_manifest_rows(manifest_dir, include_hg19, aliases)
    assert len(rows) == (7 if include_hg19 else 6)
    assert {row["cell_line"] for row in rows} >= {"HepG2", "HeLa", "HEK293"}


@needs_originals
@pytest.mark.parametrize("include_hg19", [False, True])
def test_manifest_rows_equal_the_original(manifest_dir: Path, include_hg19: bool) -> None:
    aliases = dict(load_config("proteins").proteins.aliases)
    script = original("prepare_rbp_proteins")
    assert aliases == script.ALIASES
    rows = registry.collect_manifest_rows(manifest_dir, include_hg19, aliases)
    assert rows == script.collect_manifest_rows(manifest_dir, include_hg19)


def test_resolve_writes_the_same_files_as_the_original(resolved) -> None:
    theirs, ours = resolved
    names = [registry.AVAILABILITY, registry.METADATA, registry.FASTA, registry.UNRESOLVED]
    assert_same_files(theirs, ours, names)
    fasta = (ours / registry.FASTA).read_text()
    assert fasta.count(">") == 3  # AARS, LONELY (unreviewed), TDP43; NOPE and TWIN unresolved
    assert ">AARS|gene=AARS1|uniprot=P1\nACDEFGH\n" in fasta


def test_filter_writes_the_same_files_as_the_original(resolved, monkeypatch) -> None:
    theirs, ours = resolved
    arguments = {
        "--fasta": registry.FASTA,
        "--metadata": registry.METADATA,
        "--unresolved": registry.UNRESOLVED,
        "--output-fasta": registry.SELECTED_FASTA,
        "--output-metadata": registry.SELECTED_METADATA,
    }
    argv = [part for flag, name in arguments.items() for part in (flag, str(theirs / name))]
    monkeypatch.setattr(sys, "argv", ["x", *argv, "--max-residues", str(MAX_RESIDUES)])
    original("filter_esm2_inputs").main()
    cfg = config(ours, f"proteins.max_residues={MAX_RESIDUES}")
    registry.filter_proteins(cfg)
    names = [registry.SELECTED_FASTA, registry.SELECTED_METADATA, registry.UNRESOLVED]
    assert_same_files(theirs, ours, names)
    assert (ours / registry.SELECTED_FASTA).read_text().count(">") == 2  # AARS is too long
    assert "AARS" in (ours / registry.UNRESOLVED).read_text()

    registry.filter_proteins(cfg)  # a second run changes nothing
    assert_same_files(theirs, ours, names)


def test_committed_registry_is_valid() -> None:
    cfg = load_config("proteins", [f"proteins.registry_dir={COMMITTED}"])
    registry.validate_registry(cfg)
    if ORIGINALS.is_dir():
        check = original("self_check_registry")
        assert {n: tuple(c) for n, c in cfg.proteins.expected.items()} == check.EXPECTED
        check.validate(COMMITTED)


@pytest.mark.parametrize(
    ("name", "old", "new"),
    [
        (registry.UNRESOLVED, None, None),  # last row dropped: wrong count
        (registry.SELECTED_METADATA, "\nQKI,", "\nNOT_RESOLVED,"),  # selected but not resolved
        (registry.UNRESOLVED, "\nTBRG4,", "\nQKI,"),  # selected and unresolved
    ],
)
def test_broken_registry_is_refused(tmp_path: Path, name, old, new) -> None:
    shutil.copytree(COMMITTED, tmp_path / "registry")
    path = tmp_path / "registry" / name
    text = path.read_text(encoding="utf-8")
    if old is None:
        text = text[: text.rstrip("\n").rindex("\n") + 1]
    else:
        assert old in text
        text = text.replace(old, new, 1)
    path.write_text(text, encoding="utf-8")
    with pytest.raises(ValueError, match="rbp|ESM-2|rows") as ours:
        registry.validate_registry(
            load_config("proteins", [f"proteins.registry_dir={tmp_path / 'registry'}"])
        )
    if ORIGINALS.is_dir():
        with pytest.raises(ValueError, match="rbp|ESM-2|rows") as theirs:
            original("self_check_registry").validate(tmp_path / "registry")
        assert str(ours.value) == str(theirs.value)


def test_steps_run_in_order_and_unknown_steps_are_refused(resolved) -> None:
    _, ours = resolved
    cfg = config(ours, "proteins.steps=[filter]", f"proteins.max_residues={MAX_RESIDUES}")
    registry.prepare_proteins(cfg)
    assert (ours / registry.SELECTED_FASTA).exists()
    with pytest.raises(ValueError, match="Unknown proteins.steps"):
        registry.prepare_proteins(config(ours, "proteins.steps=[embed]"))
