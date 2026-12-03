"""Offline checks for the submitted protein-input provenance scripts."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts" / "misaac" / "protein_embedding"


def load_script(name: str):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / f"{name}.py")
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_committed_registry_is_consistent() -> None:
    checker = load_script("self_check_registry")
    checker.validate(ROOT / "metadata" / "rbp_registry")


def test_manifest_parser_reads_rbpkit_shape(tmp_path: Path) -> None:
    resolver = load_script("prepare_rbp_proteins")
    manifest = tmp_path / "hg38_eCLIP_HepG2.yaml"
    manifest.write_text(
        "- name: AARS\n  seq_technique: eCLIP\n  files:\n    - /data/a.gff\n"
        "- name: TDP43\n  seq_technique: eCLIP\n  files:\n    - /data/b.gff\n    - /data/c.gff\n",
        encoding="utf-8",
    )
    rows = resolver.collect_manifest_rows(tmp_path, include_hg19=False)
    assert rows == [
        {
            "rbp_label": "AARS",
            "gene_symbol": "AARS1",
            "source_manifest": "hg38_eCLIP_HepG2.yaml",
            "genome_build": "hg38",
            "clip_protocol": "eCLIP",
            "cell_line": "HepG2",
            "replicate_count": "1",
        },
        {
            "rbp_label": "TDP43",
            "gene_symbol": "TARDBP",
            "source_manifest": "hg38_eCLIP_HepG2.yaml",
            "genome_build": "hg38",
            "clip_protocol": "eCLIP",
            "cell_line": "HepG2",
            "replicate_count": "2",
        },
    ]


def test_esm2_preflight_excludes_only_over_limit_records(tmp_path: Path, monkeypatch) -> None:
    preflight = load_script("filter_esm2_inputs")
    fasta = tmp_path / "input.fasta"
    fasta.write_text(
        ">SHORT|gene=SHORT\nACDE\n>LIMIT|gene=LIMIT\nAAAAA\n>LONG|gene=LONG\nAAAAAA\n",
        encoding="utf-8",
    )
    metadata = tmp_path / "metadata.csv"
    metadata.write_text(
        "rbp_label,gene_symbol\nSHORT,SHORT\nLIMIT,LIMIT\nLONG,LONG\n", encoding="utf-8"
    )
    unresolved = tmp_path / "unresolved.csv"
    output_fasta = tmp_path / "eligible.fasta"
    output_metadata = tmp_path / "eligible.csv"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "filter_esm2_inputs.py",
            "--fasta",
            str(fasta),
            "--metadata",
            str(metadata),
            "--unresolved",
            str(unresolved),
            "--output-fasta",
            str(output_fasta),
            "--output-metadata",
            str(output_metadata),
            "--max-residues",
            "5",
        ],
    )
    preflight.main()
    assert ">SHORT|gene=SHORT" in output_fasta.read_text(encoding="utf-8")
    assert ">LIMIT|gene=LIMIT" in output_fasta.read_text(encoding="utf-8")
    assert ">LONG|gene=LONG" not in output_fasta.read_text(encoding="utf-8")
    assert "LONG" in unresolved.read_text(encoding="utf-8")


def test_coral_lora_wrapper_builds_canonical_command(tmp_path: Path) -> None:
    wrapper = load_script("cache_coral_lora_states")
    cache_script = tmp_path / "coral" / "scripts" / "cache_finetuned_protein_embeddings.py"
    cache_script.parent.mkdir(parents=True)
    cache_script.write_text("# fixture\n", encoding="utf-8")
    args = wrapper.argparse.Namespace(
        coral_repo=tmp_path / "coral",
        input_fasta=tmp_path / "selected.fasta",
        output=tmp_path / "cache.pt",
        weights="/weights",
        rna_encoder=None,
        protein_encoder=None,
        batch_size=4,
        device="cuda",
    )
    command = wrapper.build_command(args)
    assert command[1] == str(cache_script)
    assert "--input-fasta" in command and "--output" in command
    assert command[-2:] == ["--device", "cuda"]
