#!/usr/bin/env python3
"""Resolve RBPKit manifest labels to reviewed human UniProtKB proteins.

This script uses only the Python standard library. RBPKit manifests are simple
YAML lists, so parsing their small fixed subset keeps this workflow independent
of the RBPKit preparation environment.
"""

from __future__ import annotations

import argparse
import csv
import json
import time
from collections import defaultdict
from pathlib import Path
from typing import Any
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen


# Source-label aliases in the manifests. The left value remains the stable key
# used to join the RBPKit RNA data; the right value is used for UniProt lookup.
ALIASES = {
    # HGNC previous symbols confirmed with the HGNC multi-symbol checker.
    "AARS": "AARS1",
    "CGI99": "NUDT21",
    "CPSF160": "CPSF1",
    "HUR": "ELAVL1",
    "SMB": "SNRPB",
    "TBRG4": "FASTKD4",
    "TDP43": "TARDBP",
    "TROVE2": "RO60",
    "U2AF65": "U2AF2",
}

UNIPROT_URL = "https://rest.uniprot.org/uniprotkb/search"


def read_manifest(path: Path) -> list[dict[str, Any]]:
    """Read the narrow YAML shape used by ``configs/manifest/*.yaml``."""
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
    """Return reference build, protocol, and reported cell line."""
    parts = path.stem.split("_", maxsplit=2)
    build, protocol = parts[:2]
    cell_line = parts[2] if len(parts) == 3 else "Not recorded"
    if protocol != "iCLIP":
        return build, protocol, cell_line

    file_text = " ".join(files).lower()
    for needle, label in (
        ("hela", "HeLa"),
        ("cal51", "CAL-51"),
        ("flpin293", "Flp-In 293"),
        ("293flp", "293 Flp-In"),
        ("-293-", "HEK293"),
    ):
        if needle in file_text:
            return build, protocol, label
    return build, protocol, cell_line


def collect_manifest_rows(manifest_dir: Path, include_hg19: bool) -> list[dict[str, str]]:
    rows = []
    for path in sorted(manifest_dir.glob("*.yaml")):
        if not include_hg19 and not path.name.startswith("hg38_"):
            continue
        for entry in read_manifest(path):
            files = entry["files"]
            build, protocol, cell_line = manifest_context(path, files)
            label = entry["name"]
            rows.append(
                {
                    "rbp_label": label,
                    "gene_symbol": ALIASES.get(label, label),
                    "source_manifest": path.name,
                    "genome_build": build,
                    "clip_protocol": protocol,
                    "cell_line": cell_line,
                    "replicate_count": str(len(files)),
                }
            )
    return rows


def is_exact_gene_match(record: dict[str, Any], symbol: str) -> bool:
    return any(gene.get("geneName", {}).get("value") == symbol for gene in record.get("genes", []))


def search_uniprot(symbol: str, reviewed_only: bool) -> list[dict[str, Any]]:
    """Return exact human gene-symbol matches from UniProtKB."""
    query = f"(gene_exact:{symbol}) AND (organism_id:9606)"
    if reviewed_only:
        query += " AND (reviewed:true)"
    params = {"query": query, "format": "json", "size": 25}
    url = f"{UNIPROT_URL}?{urlencode(params)}"
    for attempt in range(3):
        request = Request(
            url, headers={"User-Agent": "rbpkit-protein-embedding/1.0 (academic research)"}
        )
        try:
            with urlopen(request, timeout=60) as response:  # noqa: S310 (fixed UniProt URL)
                payload = json.load(response)
            break
        except HTTPError as error:
            if error.code not in {429, 500, 502, 503, 504} or attempt == 2:
                raise RuntimeError(
                    f"UniProtKB lookup failed for {symbol}: HTTP {error.code}"
                ) from error
        except URLError as error:
            if attempt == 2:
                raise RuntimeError(
                    f"UniProtKB lookup failed for {symbol}: {error.reason}"
                ) from error
        time.sleep(2**attempt)

    return [record for record in payload.get("results", []) if is_exact_gene_match(record, symbol)]


def fetch_protein(symbol: str) -> dict[str, str]:
    """Fetch one canonical human protein, preferring reviewed UniProtKB entries.

    HGNC approval and UniProtKB review are independent. Some valid human genes
    have no reviewed UniProtKB record, so accept a single exact unreviewed entry
    only when there is no reviewed match. Ambiguous results still fail loudly.
    """
    reviewed_matches = search_uniprot(symbol, reviewed_only=True)
    if len(reviewed_matches) == 1:
        match = reviewed_matches[0]
        review_status = "reviewed"
    elif len(reviewed_matches) > 1:
        raise RuntimeError(
            f"Expected at most one reviewed human UniProtKB entry for {symbol}, "
            f"found {len(reviewed_matches)}. Resolve this identity manually before embedding."
        )
    else:
        unreviewed_matches = search_uniprot(symbol, reviewed_only=False)
        if len(unreviewed_matches) != 1:
            raise RuntimeError(
                f"Expected one human UniProtKB entry for {symbol} after no reviewed match, "
                f"found {len(unreviewed_matches)}. Resolve this identity manually before embedding."
            )
        match = unreviewed_matches[0]
        review_status = "unreviewed"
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


def write_csv(path: Path, rows: list[dict[str, str]], columns: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        # Protein records retain their amino-acid sequence for FASTA output, but
        # the metadata table deliberately omits it. Ignore those extra fields.
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--manifest-dir",
        type=Path,
        default=Path(__file__).resolve().parents[1] / "rbpkit" / "configs" / "manifest",
    )
    parser.add_argument("--output-dir", type=Path, default=Path("data"))
    parser.add_argument(
        "--all-manifests", action="store_true", help="Include redundant hg19 provenance."
    )
    args = parser.parse_args()

    rows = collect_manifest_rows(args.manifest_dir, args.all_manifests)
    if not rows:
        raise SystemExit(f"No manifest entries found in {args.manifest_dir}")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_csv(args.output_dir / "rbp_manifest_availability.csv", rows, list(rows[0]))

    by_label: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        by_label[row["rbp_label"]].append(row)

    proteins = []
    unresolved = []
    for label in sorted(by_label):
        manifest_rows = by_label[label]
        symbol = manifest_rows[0]["gene_symbol"]
        provenance = {
            "rbp_label": label,
            "gene_symbol": symbol,
            "manifest_alias": "yes" if label in ALIASES else "no",
            "source_manifests": "; ".join(sorted({r["source_manifest"] for r in manifest_rows})),
            "genome_builds": "; ".join(sorted({r["genome_build"] for r in manifest_rows})),
            "clip_protocols": "; ".join(sorted({r["clip_protocol"] for r in manifest_rows})),
            "cell_lines": "; ".join(sorted({r["cell_line"] for r in manifest_rows})),
        }
        try:
            protein = fetch_protein(symbol)
        except RuntimeError as error:
            unresolved.append({**provenance, "failure_reason": str(error)})
            print(f"Skipping {label} ({symbol}): {error}")
            continue
        protein.update({**provenance, "sequence_length": str(len(protein["sequence"]))})
        proteins.append(protein)
        time.sleep(0.1)  # be polite to the public API

    metadata_columns = [
        "rbp_label",
        "gene_symbol",
        "manifest_alias",
        "uniprot_accession",
        "uniprot_review_status",
        "protein_name",
        "sequence_length",
        "source_manifests",
        "genome_builds",
        "clip_protocols",
        "cell_lines",
    ]
    write_csv(args.output_dir / "rbp_proteins_metadata.csv", proteins, metadata_columns)
    with (args.output_dir / "rbp_proteins.fasta").open("w", encoding="utf-8") as handle:
        for protein in proteins:
            handle.write(
                f">{protein['rbp_label']}|gene={protein['gene_symbol']}|uniprot={protein['uniprot_accession']}\n"
            )
            handle.write(f"{protein['sequence']}\n")
    unresolved_columns = [
        "rbp_label",
        "gene_symbol",
        "manifest_alias",
        "source_manifests",
        "genome_builds",
        "clip_protocols",
        "cell_lines",
        "failure_reason",
    ]
    write_csv(args.output_dir / "rbp_proteins_unresolved.csv", unresolved, unresolved_columns)
    print(
        f"Wrote {len(proteins)} resolved proteins and {len(unresolved)} unresolved identities "
        f"to {args.output_dir}"
    )


if __name__ == "__main__":
    main()
