"""Task ``proteins``: the protein sequence of every RBP label (``conf/proteins.yaml``).

This is misaac's ``scripts/misaac/protein_embedding/`` as a task of this repository, with the
same logic and byte-identical output files (``tests/test_proteins_registry.py`` runs both):

- ``resolve`` (his ``prepare_rbp_proteins.py``): read the rbpkit manifests, look up one human
  UniProtKB protein per RBP label, write ``rbp_manifest_availability.csv``,
  ``rbp_proteins_metadata.csv``, ``rbp_proteins.fasta`` and ``rbp_proteins_unresolved.csv``.
  Needs the network.
- ``filter`` (his ``filter_esm2_inputs.py``): keep the proteins of at most
  ``proteins.max_residues`` residues in ``rbp_proteins_esm2_input.fasta`` and
  ``rbp_proteins_esm2_input_metadata.csv``; record the others in the unresolved table.
- ``validate`` (his ``self_check_registry.py``): check row counts and the relations between
  the four tables.

Ours: the values come from ``cfg.proteins`` (aliases, UniProt URL, length limit, expected
counts); the file names are fixed inside ``proteins.output_dir``; messages go to the log.
"""

from __future__ import annotations

import csv
import json
import logging
import time
from collections import defaultdict
from pathlib import Path
from typing import TYPE_CHECKING, Any
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen

if TYPE_CHECKING:
    from omegaconf import DictConfig

log = logging.getLogger(__name__)

__all__ = ["filter_proteins", "prepare_proteins", "resolve_proteins", "validate_registry"]

AVAILABILITY = "rbp_manifest_availability.csv"
METADATA = "rbp_proteins_metadata.csv"
FASTA = "rbp_proteins.fasta"
UNRESOLVED = "rbp_proteins_unresolved.csv"
SELECTED_FASTA = "rbp_proteins_esm2_input.fasta"
SELECTED_METADATA = "rbp_proteins_esm2_input_metadata.csv"

PROVENANCE_COLUMNS = ["source_manifests", "genome_builds", "clip_protocols", "cell_lines"]
METADATA_COLUMNS = [
    "rbp_label",
    "gene_symbol",
    "manifest_alias",
    "uniprot_accession",
    "uniprot_review_status",
    "protein_name",
    "sequence_length",
    *PROVENANCE_COLUMNS,
]
UNRESOLVED_COLUMNS = [
    "rbp_label",
    "gene_symbol",
    "manifest_alias",
    *PROVENANCE_COLUMNS,
    "failure_reason",
]
ICLIP_CELL_LINES = (
    ("hela", "HeLa"),
    ("cal51", "CAL-51"),
    ("flpin293", "Flp-In 293"),
    ("293flp", "293 Flp-In"),
    ("-293-", "HEK293"),
)
RETRIES = 3
RETRY_STATUS = {429, 500, 502, 503, 504}


def read_manifest(path: Path) -> list[dict[str, Any]]:
    """Read the narrow YAML shape used by rbpkit's ``configs/manifest/*.yaml``."""
    entries: list[dict[str, Any]] = []
    current: dict[str, Any] | None = None
    reading_files = False
    for raw_line in path.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith("- name:"):
            if current is not None:
                entries.append(current)
            current = {"name": line.partition(":")[2].strip(), "files": []}
            reading_files = False
        elif current is not None and line.startswith("seq_technique:"):
            current["seq_technique"] = line.partition(":")[2].strip()
            reading_files = False
        elif current is not None and line == "files:":
            reading_files = True
        elif current is not None and reading_files and line.startswith("- "):
            current["files"].append(line[2:].strip())
        elif current is not None:
            reading_files = False
    if current is not None:
        entries.append(current)
    return entries


def manifest_context(path: Path, files: list[str]) -> tuple[str, str, str]:
    """Return reference build, protocol, and reported cell line of one manifest."""
    parts = path.stem.split("_", maxsplit=2)
    build, protocol = parts[:2]
    cell_line = parts[2] if len(parts) == len(("build", "protocol", "cell")) else "Not recorded"
    if protocol == "iCLIP":
        file_text = " ".join(files).lower()
        for needle, label in ICLIP_CELL_LINES:
            if needle in file_text:
                return build, protocol, label
    return build, protocol, cell_line


def collect_manifest_rows(
    manifest_dir: Path, include_hg19: bool, aliases: dict[str, str]
) -> list[dict[str, str]]:
    """One row per (manifest, RBP label); hg19 manifests only with ``include_hg19``."""
    rows = []
    for path in sorted(Path(manifest_dir).glob("*.yaml")):
        if not include_hg19 and not path.name.startswith("hg38_"):
            continue
        for entry in read_manifest(path):
            build, protocol, cell_line = manifest_context(path, entry["files"])
            rows.append(
                {
                    "rbp_label": entry["name"],
                    "gene_symbol": aliases.get(entry["name"], entry["name"]),
                    "source_manifest": path.name,
                    "genome_build": build,
                    "clip_protocol": protocol,
                    "cell_line": cell_line,
                    "replicate_count": str(len(entry["files"])),
                }
            )
    return rows


def search_uniprot(symbol: str, reviewed_only: bool, url: str) -> list[dict[str, Any]]:
    """Return exact human gene-symbol matches from UniProtKB."""
    query = f"(gene_exact:{symbol}) AND (organism_id:9606)"
    if reviewed_only:
        query += " AND (reviewed:true)"
    if not url.startswith("https://"):
        raise ValueError(f"proteins.uniprot_url must be an https URL, got {url}")
    request = Request(
        f"{url}?{urlencode({'query': query, 'format': 'json', 'size': 25})}",
        headers={"User-Agent": "rbpkit-protein-embedding/1.0 (academic research)"},
    )
    for attempt in range(RETRIES):
        last = attempt == RETRIES - 1
        try:
            with urlopen(request, timeout=60) as response:
                payload = json.load(response)
            break
        except HTTPError as error:
            if error.code not in RETRY_STATUS or last:
                raise RuntimeError(
                    f"UniProtKB lookup failed for {symbol}: HTTP {error.code}"
                ) from error
        except URLError as error:
            if last:
                raise RuntimeError(
                    f"UniProtKB lookup failed for {symbol}: {error.reason}"
                ) from error
        time.sleep(2**attempt)
    return [
        record
        for record in payload.get("results", [])
        if any(gene.get("geneName", {}).get("value") == symbol for gene in record.get("genes", []))
    ]


def fetch_protein(symbol: str, url: str) -> dict[str, str]:
    """Fetch one canonical human protein, preferring reviewed UniProtKB entries.

    A single exact unreviewed entry is accepted only when there is no reviewed match;
    ambiguous results raise ``RuntimeError``.
    """
    matches, review_status = search_uniprot(symbol, True, url), "reviewed"
    if len(matches) > 1:
        raise RuntimeError(
            f"Expected at most one reviewed human UniProtKB entry for {symbol}, "
            f"found {len(matches)}. Resolve this identity manually before embedding."
        )
    if not matches:
        matches, review_status = search_uniprot(symbol, False, url), "unreviewed"
        if len(matches) != 1:
            raise RuntimeError(
                f"Expected one human UniProtKB entry for {symbol} after no reviewed match, "
                f"found {len(matches)}. Resolve this identity manually before embedding."
            )
    match = matches[0]
    sequence = match.get("sequence", {}).get("value")
    if not sequence:
        raise RuntimeError(f"UniProtKB did not return a sequence for {symbol}")
    return {
        "uniprot_accession": match["primaryAccession"],
        "uniprot_review_status": review_status,
        "protein_name": match.get("proteinDescription", {})
        .get("recommendedName", {})
        .get("fullName", {})
        .get("value", "Not supplied"),
        "sequence": sequence,
    }


def read_csv(path: Path) -> list[dict[str, str]]:
    with Path(path).open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def write_csv(path: Path, rows: list[dict[str, str]], columns: list[str]) -> None:
    """Write the named columns; other fields of the rows (the sequence) are left out."""
    with Path(path).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def read_fasta(path: Path) -> list[tuple[str, str]]:
    """(header, upper-case sequence) of every record."""
    records = [
        (header.strip(), "".join(lines).upper())
        for header, *lines in (
            [line.strip() for line in record.splitlines() if line.strip()]
            for record in Path(path).read_text(encoding="utf-8").split(">")[1:]
        )
    ]
    if not records:
        raise ValueError(f"No FASTA records found in {path}")
    return records


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    Path(path).write_text("".join(f">{header}\n{sequence}\n" for header, sequence in records))


def resolve_proteins(cfg: DictConfig) -> None:
    """Step ``resolve``: manifests -> UniProtKB -> FASTA and tables in ``proteins.output_dir``."""
    output_dir = Path(cfg.proteins.output_dir)
    aliases = dict(cfg.proteins.aliases)
    rows = collect_manifest_rows(cfg.proteins.manifest_dir, cfg.proteins.all_manifests, aliases)
    if not rows:
        raise ValueError(f"No manifest entries found in {cfg.proteins.manifest_dir}")
    output_dir.mkdir(parents=True, exist_ok=True)
    write_csv(output_dir / AVAILABILITY, rows, list(rows[0]))

    by_label: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        by_label[row["rbp_label"]].append(row)
    proteins, unresolved = [], []
    for label in sorted(by_label):
        symbol = by_label[label][0]["gene_symbol"]
        provenance = {
            "rbp_label": label,
            "gene_symbol": symbol,
            "manifest_alias": "yes" if label in aliases else "no",
            **{
                f"{column}s": "; ".join(sorted({row[column] for row in by_label[label]}))
                for column in ("source_manifest", "genome_build", "clip_protocol", "cell_line")
            },
        }
        try:
            protein = fetch_protein(symbol, cfg.proteins.uniprot_url)
        except RuntimeError as error:
            unresolved.append({**provenance, "failure_reason": str(error)})
            log.warning("Skipping %s (%s): %s", label, symbol, error)
            continue
        proteins.append({**protein, **provenance, "sequence_length": str(len(protein["sequence"]))})
        time.sleep(0.1)  # be polite to the public API

    write_csv(output_dir / METADATA, proteins, METADATA_COLUMNS)
    write_fasta(
        output_dir / FASTA,
        [
            (
                f"{p['rbp_label']}|gene={p['gene_symbol']}|uniprot={p['uniprot_accession']}",
                p["sequence"],
            )
            for p in proteins
        ],
    )
    write_csv(output_dir / UNRESOLVED, unresolved, UNRESOLVED_COLUMNS)
    log.info(
        "%d resolved proteins, %d unresolved in %s", len(proteins), len(unresolved), output_dir
    )


def filter_proteins(cfg: DictConfig) -> None:
    """Step ``filter``: select the proteins of at most ``proteins.max_residues`` residues."""
    output_dir, max_residues = Path(cfg.proteins.output_dir), cfg.proteins.max_residues
    if max_residues < 1:
        raise ValueError("proteins.max_residues must be positive")
    records = read_fasta(output_dir / FASTA)
    with (output_dir / METADATA).open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        metadata_columns, metadata_rows = reader.fieldnames, list(reader)
    if not metadata_columns:
        raise ValueError(f"No header in {output_dir / METADATA}")
    metadata = {row["rbp_label"]: row for row in metadata_rows}
    unresolved = read_csv(output_dir / UNRESOLVED) if (output_dir / UNRESOLVED).exists() else []
    known = {row["rbp_label"] for row in unresolved}

    selected = []
    for header, sequence in records:
        label = header.partition("|")[0]
        if label not in metadata:
            raise ValueError(f"FASTA label {label!r} is absent from {output_dir / METADATA}")
        if len(sequence) <= max_residues:
            selected.append((header, sequence))
            continue
        log.info("Excluded %s: %d residues", label, len(sequence))
        if label not in known:
            reason = (
                f"Sequence length {len(sequence)} exceeds the ESM-2 maximum of "
                f"{max_residues} residues; excluded before embedding."
            )
            unresolved.append({**metadata[label], "failure_reason": reason})

    write_fasta(output_dir / SELECTED_FASTA, selected)
    labels = {header.partition("|")[0] for header, _ in selected}
    write_csv(
        output_dir / SELECTED_METADATA,
        [row for row in metadata_rows if row["rbp_label"] in labels],
        metadata_columns,
    )
    write_csv(output_dir / UNRESOLVED, unresolved, UNRESOLVED_COLUMNS)
    log.info("%d proteins examined, %d selected", len(records), len(selected))


def validate_registry(cfg: DictConfig) -> None:
    """Step ``validate``: counts and relations of the tables in ``proteins.registry_dir``.

    Raises
    ------
    ValueError
        At the first count or relation that does not hold.
    """
    registry_dir = Path(cfg.proteins.registry_dir)
    tables = {}
    for name, (expected_rows, expected_labels) in cfg.proteins.expected.items():
        rows = read_csv(registry_dir / name)
        if not rows or "rbp_label" not in rows[0]:
            raise ValueError(f"Registry file is empty or has no rbp_label column: {name}")
        labels = {row["rbp_label"] for row in rows}
        if (len(rows), len(labels)) != (expected_rows, expected_labels):
            raise ValueError(
                f"{name}: expected {expected_rows} rows/{expected_labels} labels, "
                f"found {len(rows)} rows/{len(labels)} labels"
            )
        tables[name] = rows, labels
    selected_rows, selected = tables[SELECTED_METADATA]
    resolved, unresolved = tables[METADATA][1], tables[UNRESOLVED][1]
    if not selected <= resolved:
        raise ValueError("Eligible ESM-2 labels are not all resolved protein records")
    if selected & unresolved:
        raise ValueError("Eligible ESM-2 labels also appear in the unresolved/excluded table")
    if not tables[AVAILABILITY][1] <= resolved | unresolved:
        raise ValueError("A manifest label is absent from both resolved and unresolved records")
    if any(int(row["sequence_length"]) > cfg.proteins.max_residues for row in selected_rows):
        raise ValueError(f"A selected record exceeds {cfg.proteins.max_residues} residues")
    log.info("Registry validation passed: %s", registry_dir)


#: Steps in the order they run.
STEPS = {"resolve": resolve_proteins, "filter": filter_proteins, "validate": validate_registry}


def prepare_proteins(cfg: DictConfig) -> None:
    """Run the steps named in ``proteins.steps``."""
    unknown = set(cfg.proteins.steps) - set(STEPS)
    if unknown:
        raise ValueError(f"Unknown proteins.steps: {sorted(unknown)}; choose from {list(STEPS)}")
    for name, step in STEPS.items():
        if name in cfg.proteins.steps:
            step(cfg)
