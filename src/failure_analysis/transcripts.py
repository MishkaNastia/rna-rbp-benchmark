"""Transcript models of GENCODE, to check whether sites compared with each other share a transcript.

Stage 3 compares a positive only with negatives of its rbpkit cell (same gene, region and centre
base). The cells say nothing about transcripts: two intronic sites of one gene may lie in
introns of different isoforms. :func:`transcript_checks` measures, for the two-site cells and
for every cell, whether its sites lie within one common transcript (its genomic span: the
pre-mRNA) and in the same exon or intron of one common transcript.

Coordinates: GENCODE is 1-based and inclusive; a site's 1-based position is ``end_col`` of the
stage-1 sites (0-based half-open, 1 nt wide).
"""

from __future__ import annotations

import gzip
import re
from collections.abc import Iterable
from pathlib import Path

import numpy as np
import pandas as pd


def read_transcripts(gtf: str | Path, gene_ids: Iterable[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Transcripts and exons of the given genes.

    Parameters
    ----------
    gtf : str or Path
        GENCODE annotation, plain or gzipped.
    gene_ids : iterable of str
        Genes to keep, with version (as in the GTF).

    Returns
    -------
    transcripts, exons : pandas.DataFrame
        ``transcripts``: ``gene_id``, ``transcript_id``, ``start``, ``end`` (1-based,
        inclusive). ``exons``: ``transcript_id``, ``start``, ``end``.
    """
    wanted = set(gene_ids)
    gene_pattern = re.compile(r'gene_id "([^"]+)"')
    transcript_pattern = re.compile(r'transcript_id "([^"]+)"')
    opener = gzip.open if str(gtf).endswith(".gz") else open
    transcripts, exons = [], []
    with opener(gtf, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.split("\t", 8)
            if len(fields) < 9 or fields[2] not in ("transcript", "exon"):
                continue
            gene = gene_pattern.search(fields[8])
            if gene is None or gene.group(1) not in wanted:
                continue
            transcript = transcript_pattern.search(fields[8])
            if transcript is None:
                continue
            row = (transcript.group(1), int(fields[3]), int(fields[4]))
            if fields[2] == "transcript":
                transcripts.append((gene.group(1), *row))
            else:
                exons.append(row)
    return (
        pd.DataFrame(transcripts, columns=["gene_id", "transcript_id", "start", "end"]),
        pd.DataFrame(exons, columns=["transcript_id", "start", "end"]),
    )


def read_cds(gtf: str | Path, gene_ids: Iterable[str]) -> pd.DataFrame:
    """CDS records of every transcript of the given genes.

    Parameters
    ----------
    gtf : str or Path
        GENCODE annotation, plain or gzipped.
    gene_ids : iterable of str
        Genes to keep, with version (as in the GTF).

    Returns
    -------
    pandas.DataFrame
        ``gene_id``, ``start``, ``end`` (1-based, inclusive; the stop codon is not part of the
        CDS in GENCODE), one row per CDS record (isoforms repeat shared CDS).
    """
    wanted = set(gene_ids)
    gene_pattern = re.compile(r'gene_id "([^"]+)"')
    opener = gzip.open if str(gtf).endswith(".gz") else open
    rows = []
    with opener(gtf, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.split("\t", 8)
            if len(fields) < 9 or fields[2] != "CDS":
                continue
            gene = gene_pattern.search(fields[8])
            if gene is None or gene.group(1) not in wanted:
                continue
            rows.append((gene.group(1), int(fields[3]), int(fields[4])))
    return pd.DataFrame(rows, columns=["gene_id", "start", "end"])


def transcript_parts(
    position: np.ndarray, start: int, end: int, exon_starts: np.ndarray, exon_ends: np.ndarray
) -> np.ndarray:
    """Which part of one transcript each position lies in.

    Parameters
    ----------
    position : numpy.ndarray
        1-based positions.
    start, end : int
        The transcript's span.
    exon_starts, exon_ends : numpy.ndarray
        Its exons, sorted by start.

    Returns
    -------
    numpy.ndarray
        ``0`` outside the span, ``2k + 1`` in exon ``k`` (0-based, in genomic order),
        ``2k + 2`` in the intron after exon ``k``.
    """
    k = np.searchsorted(exon_starts, position, side="right") - 1
    in_exon = (k >= 0) & (position <= exon_ends[np.clip(k, 0, len(exon_ends) - 1)])
    code = np.where(in_exon, 2 * k + 1, 2 * k + 2)
    inside = (position >= start) & (position <= end)
    return np.where(inside, code, 0)


def transcript_checks(
    sites: pd.DataFrame, transcripts: pd.DataFrame, exons: pd.DataFrame
) -> pd.DataFrame:
    """Do the sites of a cell lie in one common transcript?

    Parameters
    ----------
    sites : pandas.DataFrame
        ``gene_id``, ``end_col`` (1-based position), ``match_cell``, ``label`` and ``pair``
        (True for the two sites of a two-site cell with both sites present).
    transcripts, exons : pandas.DataFrame
        :func:`read_transcripts`.

    Returns
    -------
    pandas.DataFrame
        One row per check: ``check``, ``units``, ``count`` of units passing, ``share``.
        Two-site cells: both sites in one common transcript span; in the same exon or intron
        of one common transcript. Every cell (and cells weighted by their positives): all its
        sites in one common transcript span, and in the same exon or intron of one. Sites whose
        gene has no transcript: counted.
    """
    exon_groups = {
        tid: (part["start"].to_numpy(), part["end"].to_numpy())
        for tid, part in exons.sort_values(["transcript_id", "start"]).groupby(
            "transcript_id", sort=False
        )
    }
    by_gene = {gene: part for gene, part in transcripts.groupby("gene_id", sort=False)}
    pair_span = pair_part = pairs = 0
    cell_rows = []
    no_transcript = 0
    for gene, part in sites.groupby("gene_id", sort=False):
        models = by_gene.get(gene)
        position = part["end_col"].to_numpy(np.int64)
        if models is None or models.empty:
            no_transcript += len(part)
            continue
        codes = np.zeros((len(part), len(models)), np.int64)
        for t, (tid, start, end) in enumerate(
            zip(models["transcript_id"], models["start"], models["end"], strict=True)
        ):
            starts, ends = exon_groups.get(tid, (np.zeros(0, int), np.zeros(0, int)))
            if len(starts) == 0:
                inside = (position >= start) & (position <= end)
                codes[:, t] = np.where(inside, 2, 0)  # no exons recorded: span only
                continue
            codes[:, t] = transcript_parts(position, int(start), int(end), starts, ends)
        cell = pd.factorize(part["match_cell"])[0]
        n_cells = int(cell.max()) + 1
        inside = codes > 0
        # all sites of a cell inside transcript t: count of sites outside t per cell is 0
        outside = np.zeros((n_cells, len(models)), np.int64)
        np.add.at(outside, cell, (~inside).astype(np.int64))
        common_span = (outside == 0).any(axis=1)
        # same part of t for every site of the cell: min and max code per cell are equal
        low = np.full((n_cells, len(models)), np.iinfo(np.int64).max)
        high = np.full((n_cells, len(models)), -1)
        np.minimum.at(low, cell, codes)
        np.maximum.at(high, cell, codes)
        common_part = ((low == high) & (low > 0)).any(axis=1)
        positives = np.bincount(cell, weights=part["label"].to_numpy() == 1, minlength=n_cells)
        sizes = np.bincount(cell, minlength=n_cells)
        cell_rows.append(
            pd.DataFrame(
                {"span": common_span, "part": common_part, "positives": positives, "size": sizes}
            )
        )
        pair_rows = part["pair"].to_numpy(bool)
        if pair_rows.any():
            pair_cells = np.unique(cell[pair_rows])
            pairs += len(pair_cells)
            pair_span += int(common_span[pair_cells].sum())
            pair_part += int(common_part[pair_cells].sum())
    cells = pd.concat(cell_rows, ignore_index=True) if cell_rows else pd.DataFrame()
    rows = []

    def add(check: str, units: str, count: float, total: float) -> None:
        rows.append(
            {
                "check": check,
                "units": units,
                "total": total,
                "count": count,
                "share": count / total if total else np.nan,
            }
        )

    add("both sites in one common transcript span", "two-site cells", pair_span, pairs)
    add(
        "both sites in the same exon or intron of one transcript",
        "two-site cells",
        pair_part,
        pairs,
    )
    if not cells.empty:
        multi = cells[cells["size"] > 1]
        add(
            "all sites in one common transcript span",
            "cells of 2+ sites",
            multi["span"].sum(),
            len(multi),
        )
        add(
            "all sites in the same exon or intron of one transcript",
            "cells of 2+ sites",
            multi["part"].sum(),
            len(multi),
        )
        add(
            "all sites in one common transcript span",
            "positives of cells of 2+ sites",
            multi.loc[multi["span"], "positives"].sum(),
            multi["positives"].sum(),
        )
        add(
            "all sites in the same exon or intron of one transcript",
            "positives of cells of 2+ sites",
            multi.loc[multi["part"], "positives"].sum(),
            multi["positives"].sum(),
        )
    add("sites whose gene has no GENCODE transcript", "sites", no_transcript, len(sites))
    return pd.DataFrame(rows)
