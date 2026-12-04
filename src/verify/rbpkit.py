"""What rbpkit recorded about each source file: its reference genome and its regions.

rbpkit writes ``rep<N>_report.json`` next to ``rep<N>_<split>.parquet``. Its
``run.reference.fasta`` is the genome the coordinates refer to, and ``active_regions`` the
region names ``region_col`` can take. Checking each file against its own report needs no
genome path in the config, and stays right if rbpkit is rerun with another reference.
"""

from __future__ import annotations

import json
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from pathlib import Path

from src.verify.common import SPLIT_FILE_RE
from src.verify.genome import chromosome_sizes

__all__ = ["Reference", "read_references", "report_path"]


@dataclass(frozen=True)
class Reference:
    """The reference of one source file.

    Attributes
    ----------
    fasta : Path
        Genome FASTA of the coordinates (``run.reference.fasta``).
    regions : frozenset of str
        Region names of ``region_col`` (``active_regions``).
    chromosomes : mapping of str to int
        Sequence name to length, from ``<fasta>.fai``.
    """

    fasta: Path
    regions: frozenset[str]
    chromosomes: Mapping[str, int]


def report_path(source: str | Path) -> Path | None:
    """The rbpkit report of a split file, ``rep<N>_report.json`` next to it.

    Parameters
    ----------
    source : str or Path
        ``.../rep<N>_<split>.parquet``.

    Returns
    -------
    Path or None
        None if the file name is not ``rep<N>_<split>.parquet``.
    """
    source = Path(source)
    match = SPLIT_FILE_RE.fullmatch(source.name)
    return source.with_name(f"rep{match['replicate']}_report.json") if match else None


def read_references(sources: Iterable[str | Path]) -> tuple[dict[Path, Reference], list[str]]:
    """The reference of every source file, from its rbpkit report.

    Parameters
    ----------
    sources : iterable of str or Path
        Source split files of a set.

    Returns
    -------
    references : dict of Path to Reference
        Source file to its reference, for every file whose report and genome index were read.
    problems : list of str
        One line per file without a usable report: no report, no ``run.reference.fasta`` or
        ``active_regions`` in it, or no ``.fai`` index next to the FASTA.
    """
    references: dict[Path, Reference] = {}
    problems: list[str] = []
    sizes: dict[Path, dict[str, int]] = {}  # each genome index is read once
    for source in map(Path, sources):
        report = report_path(source)
        if report is None or not report.is_file():
            problems.append(f"{source}: no rbpkit report {report}")
            continue
        try:
            data = json.loads(report.read_text())
            fasta = data["run"]["reference"]["fasta"]
            regions = data["active_regions"]
        except (ValueError, KeyError, TypeError) as err:
            problems.append(f"{report}: no run.reference.fasta or active_regions ({err!r})")
            continue
        if not fasta or not regions:
            problems.append(f"{report}: empty run.reference.fasta or active_regions")
            continue
        fasta = Path(fasta)
        if fasta not in sizes:
            if not Path(f"{fasta}.fai").is_file():
                problems.append(f"{source}: genome index {fasta}.fai not found")
                continue
            sizes[fasta] = chromosome_sizes(fasta)
        references[source] = Reference(fasta, frozenset(map(str, regions)), sizes[fasta])
    return references, problems
