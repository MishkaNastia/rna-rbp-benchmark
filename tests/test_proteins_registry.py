from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from src.config import load_config
from src.proteins import registry

ROOT = Path(__file__).resolve().parents[1]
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


def config(output_dir: Path, *overrides: str):
    return load_config("proteins", [f"proteins.output_dir={output_dir}", *overrides])


@pytest.fixture
def manifest_dir(tmp_path: Path) -> Path:
    for name, text in MANIFESTS.items():
        (tmp_path / "manifest").mkdir(exist_ok=True)
        (tmp_path / "manifest" / name).write_text(text, encoding="utf-8")
    return tmp_path / "manifest"


@pytest.fixture
def resolved(tmp_path, manifest_dir, monkeypatch):
    monkeypatch.setattr(registry, "search_uniprot", fake_uniprot)
    monkeypatch.setattr(registry.time, "sleep", lambda _: None)
    registry.resolve_proteins(config(tmp_path, f"proteins.manifest_dir={manifest_dir}"))
    return tmp_path


@pytest.mark.parametrize("include_hg19", [False, True])
def test_manifest_rows_have_the_rbpkit_shape(manifest_dir: Path, include_hg19: bool) -> None:
    """One row per RBP and cell line, with hg19 manifests only when asked for."""
    aliases = dict(load_config("proteins").proteins.aliases)
    rows = registry.collect_manifest_rows(manifest_dir, include_hg19, aliases)
    assert len(rows) == (7 if include_hg19 else 6)
    assert {row["cell_line"] for row in rows} >= {"HepG2", "HeLa", "HEK293"}


def test_committed_registry_is_valid() -> None:
    cfg = load_config("proteins", [f"proteins.registry_dir={COMMITTED}"])
    registry.validate_registry(cfg)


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
    with pytest.raises(ValueError, match="rbp|ESM-2|rows"):
        registry.validate_registry(
            load_config("proteins", [f"proteins.registry_dir={tmp_path / 'registry'}"])
        )


def test_steps_run_in_order_and_unknown_steps_are_refused(resolved) -> None:
    ours = resolved
    cfg = config(ours, "proteins.steps=[filter]", f"proteins.max_residues={MAX_RESIDUES}")
    registry.prepare_proteins(cfg)
    assert (ours / registry.SELECTED_FASTA).exists()
    with pytest.raises(ValueError, match="Unknown proteins.steps"):
        registry.prepare_proteins(config(ours, "proteins.steps=[embed]"))
