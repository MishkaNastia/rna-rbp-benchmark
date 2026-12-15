"""Compare a sequence set, or rbpkit's own gene rows, with the reference genome (no pipeline code).

For a row with window length L and site offset c = clip_index:

- ``+`` strand: the window is genome[start_col - c : start_col - c + L];
- ``-`` strand: it is the reverse complement of genome[start_col + c + 1 - L : start_col + c + 1].

The genome is read through its ``.fai`` index, either one whole chromosome at a time
(:meth:`Genome.chromosome`, one sequential read instead of a seek per window) or one slice at a
time (:meth:`Genome.sequence`, for scattered positions). Soft-masked (lowercase) bases count as
their uppercase letter. All rows of the files checked are held in memory at once (``seq`` alone
takes about L bytes per row), so check a whole split in a SLURM job.

:func:`check_gene_sequences` checks the layer before the windows: that rbpkit's own
``pos_col`` indexes ``seq_col`` and that ``seq_col`` runs along the gene's strand
(docs/DATA.md, ``notebooks/01_dataset.ipynb``).
"""

from __future__ import annotations

import logging
from collections import Counter
from collections.abc import Iterable
from pathlib import Path

import numpy as np
import pandas as pd

from src.verify.common import Check, CheckList

log = logging.getLogger(__name__)

__all__ = [
    "Genome",
    "check_gene_sequences",
    "check_genome",
    "chromosome_sizes",
    "oriented",
]

COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
COLUMNS = [
    "gene_id", "pos_col", "chrom_col", "start_col", "end_col",
    "strand_col", "RBP", "seq", "clip_index", "length",
]  # fmt: skip


def _read_fai(fasta: str | Path) -> dict[str, tuple[int, int, int, int]]:
    """The ``.fai`` index next to ``fasta``: name to (length, offset, bases, width) per line."""
    index = {}
    for line in Path(f"{fasta}.fai").read_text().splitlines():
        name, length, offset, bases, width = line.split("\t")[:5]
        index[name] = (int(length), int(offset), int(bases), int(width))
    return index


def oriented(sequence: str, strand: str) -> str:
    """``sequence`` read along ``strand``: unchanged on ``+``, reverse complement on ``-``.

    Parameters
    ----------
    sequence : str
        A ``+`` strand (reference) sequence.
    strand : str
        ``"+"`` or ``"-"``; anything but ``"-"`` leaves the sequence unchanged.

    Returns
    -------
    str
        Case is kept, so a soft-masked base stays lowercase.
    """
    return sequence.translate(COMPLEMENT)[::-1] if strand == "-" else sequence


def chromosome_sizes(fasta: str | Path) -> dict[str, int]:
    """Length of every sequence of a FASTA file, from its ``.fai`` index.

    Parameters
    ----------
    fasta : str or Path
        FASTA file; ``<fasta>.fai`` must exist.

    Returns
    -------
    dict of str to int
        Sequence name (e.g. ``"chr1"``) to its length in bases.
    """
    return {name: entry[0] for name, entry in _read_fai(fasta).items()}


class Genome:
    """A FASTA file read through its ``.fai`` index, one whole sequence at a time.

    Parameters
    ----------
    fasta : str or Path
        FASTA file; ``<fasta>.fai`` must exist.
    """

    def __init__(self, fasta: str | Path) -> None:
        self.path = Path(fasta)
        self.index = _read_fai(fasta)

    def chromosome(self, chrom: str) -> str:
        """The whole sequence ``chrom``, as stored (soft-masked bases stay lowercase).

        Parameters
        ----------
        chrom : str
            Sequence name of the index.

        Returns
        -------
        str

        Raises
        ------
        KeyError
            If ``chrom`` is not in the index.
        ValueError
            If fewer bases were read than the index promises.
        """
        length, offset, bases, width = self.index[chrom]
        lines = -(-length // bases)
        with self.path.open("rb") as handle:
            handle.seek(offset)
            raw = handle.read(lines * width).decode("ascii")
        sequence = raw.replace("\n", "").replace("\r", "")[:length]
        if len(sequence) != length:
            raise ValueError(f"{self.path} {chrom}: read {len(sequence)} of {length} bases")
        return sequence

    def sequence(self, chrom: str, start: int, end: int) -> str:
        """``chrom[start:end]`` on the ``+`` strand, read with one seek.

        For scattered positions; :meth:`chromosome` is cheaper when a whole sequence is
        walked through. The range is clipped to the sequence, so a slice that runs off either
        end comes back shorter than ``end - start``.

        Parameters
        ----------
        chrom : str
            Sequence name of the index.
        start, end : int
            0-based half-open range.

        Returns
        -------
        str
            As stored (soft-masked bases stay lowercase); empty if the range is empty.

        Raises
        ------
        KeyError
            If ``chrom`` is not in the index.
        """
        length, offset, bases, width = self.index[chrom]
        start, end = max(int(start), 0), min(int(end), length)
        if end <= start:
            return ""
        first = offset + start // bases * width + start % bases
        last = offset + end // bases * width + end % bases
        with self.path.open("rb") as handle:
            handle.seek(first)
            raw = handle.read(last - first).decode("ascii")
        return raw.replace("\n", "").replace("\r", "")


def check_genome(files: Iterable[str | Path], fasta: str | Path) -> list[Check]:
    """Compare every window of the given RBP files with the genome.

    Parameters
    ----------
    files : iterable of str or Path
        RBP files of a set (``<RBP>/<split>.parquet``).
    fasta : str or Path
        Reference genome of the coordinates, with its ``.fai`` index.

    Returns
    -------
    list of Check
        Every ``chrom_col`` is a sequence of the genome; window = genome; site base = genome
        base; ``end_col = start_col + 1``. A window that does not fit inside its chromosome
        counts as different from the genome.
    """
    files = [Path(path) for path in files]
    tables = [
        pd.read_parquet(path, columns=COLUMNS).assign(file=f"{path.parent.name}/{path.name}")
        for path in files
    ]
    sites = (
        pd.concat(tables, ignore_index=True) if tables else pd.DataFrame(columns=[*COLUMNS, "file"])
    )
    tally: Counter = Counter()
    bad_files: Counter = Counter()
    examples: list[str] = []
    rows = sites.sort_values("chrom_col", kind="stable")[[*COLUMNS, "file"]].itertuples(
        index=False, name=None
    )
    genome = Genome(fasta)
    chrom_name, chrom_seq = None, None
    for gene, pos, chrom, start, end, strand, rbp, seq, clip, length, file in rows:
        if chrom != chrom_name:
            chrom_name = chrom
            chrom_seq = genome.chromosome(chrom) if chrom in genome.index else None
        tally["rows"] += 1
        tally["end_col = start_col + 1"] += end == start + 1
        if chrom_seq is None:
            tally["chromosome not in the genome"] += 1
            bad_files[file] += 1
            continue
        a = start - clip if strand == "+" else start + clip + 1 - length
        if not 0 <= a <= len(chrom_seq) - length:
            tally["window outside the chromosome"] += 1
            bad_files[file] += 1
            continue
        ref = chrom_seq[a : a + length]
        if strand != "+":
            ref = ref.translate(COMPLEMENT)[::-1]
        tally["genome has lowercase in window"] += ref != ref.upper()
        same = ref.upper() == seq
        # a broken row (clip_index or seq of the wrong size) is a difference, not a crash
        site_same = 0 <= clip < min(length, len(seq)) and ref[clip].upper() == seq[clip]
        tally["window = genome"] += same
        tally["site base = genome base"] += site_same
        tally[f"strand {strand}"] += 1
        tally["windows with N"] += "N" in seq
        if not (same and site_same and end == start + 1):
            bad_files[file] += 1
        if not same and len(examples) < 3:
            pairs = zip(ref.upper(), seq, strict=False)  # seq may have the wrong length
            diff = [i for i, (x, y) in enumerate(pairs) if x != y] + (
                [f"length {len(seq)}"] if len(seq) != length else []
            )
            examples.append(
                f"{file} {rbp} {gene} pos {pos} {chrom}:{start} {strand}: "
                f"{len(diff)} bases differ, first at {diff[:5]}"
            )
    n = tally["rows"]
    log.info(
        "genome: %d RBP files, %d windows; strand + %d, strand - %d; windows with N: %d; "
        "genome lowercase in window: %d; window outside the chromosome: %d",
        len(files), n, tally["strand +"], tally["strand -"], tally["windows with N"],
        tally["genome has lowercase in window"], tally["window outside the chromosome"],
    )  # fmt: skip
    detail = "\n".join([*examples, f"files with differences: {dict(bad_files.most_common(10))}"])
    unknown = tally["chromosome not in the genome"]
    checks = CheckList("genome")
    checks.add(
        f"every chrom_col is a sequence of the genome ({n - unknown} of {n})",
        unknown == 0,
        detail,
    )
    for key in ["window = genome", "site base = genome base", "end_col = start_col + 1"]:
        checks.add(f"{key} ({tally[key]} of {n})", tally[key] == n, detail)
    return checks.checks


#: Columns of an rbpkit split file that :func:`check_gene_sequences` reads.
GENE_COLUMNS = [
    "gene_id", "seq_col", "full_coordinates", "pos_col", "start_col", "chrom_col", "strand_col",
]  # fmt: skip


def check_gene_sequences(
    genes: pd.DataFrame,
    fasta: str | Path,
    n_sites: int = 300,
    n_genes: int = 100,
    seed: int = 0,
) -> list[Check]:
    """Check rbpkit's gene rows against the reference: is ``pos_col`` an index into ``seq_col``?

    The windows of this repository are cut from ``seq_col`` at ``pos_col``, so everything
    downstream rests on two claims (docs/DATA.md): ``pos_col`` is a 0-based index into
    ``seq_col``, and ``seq_col`` is already written along the gene's own strand. Both are
    checked here against the genome, with the rules written out again rather than taken from
    ``src.data``:

    - every site: ``0 <= pos_col < len(seq_col)``, and ``pos_col`` equals rbpkit's formula
      (``start_col - gene_start`` on ``+``, ``(gene_end - 1) - start_col`` on ``-``);
    - ``n_sites`` sampled sites: ``seq_col[pos_col]`` is the genome base at ``start_col`` read
      on the gene's strand, and on ``-`` it is *not* the unoriented (``+`` strand) base;
    - ``n_genes`` sampled genes: ``seq_col`` is ``genome[gene_start:gene_end]``, reverse
      complemented on ``-``. Compared letter by letter, case included.

    Parameters
    ----------
    genes : pandas.DataFrame
        An rbpkit split table as stored (two rows per gene), with :data:`GENE_COLUMNS`.
    fasta : str or Path
        Reference genome of the coordinates, with its ``.fai`` index.
    n_sites : int, default 300
        Sites to compare with the genome (one per sampled row, so at most one per row).
    n_genes : int, default 100
        Distinct genes whose whole sequence is compared with the genome.
    seed : int, default 0
        Seed of the sampling, so a notebook run reports the same numbers twice.

    Returns
    -------
    list of Check
        Six checks, each naming how many of how many held.

    Raises
    ------
    KeyError
        If a column of :data:`GENE_COLUMNS` is missing, or a ``chrom_col`` is not in the
        genome index.
    """
    missing = [column for column in GENE_COLUMNS if column not in genes.columns]
    if missing:
        raise KeyError(f"gene rows are missing {missing}")
    genome = Genome(fasta)
    rng = np.random.default_rng(seed)

    # 1-2. Every site of every row.
    n_total = n_inside = n_formula = 0
    for sequence, span, positions, starts in zip(
        genes["seq_col"], genes["full_coordinates"], genes["pos_col"], genes["start_col"],
        strict=True,
    ):  # fmt: skip
        _, gene_start, gene_end, strand = span.split(":")
        position = np.asarray(positions, dtype="int64")
        start = np.asarray(starts, dtype="int64")
        formula = start - int(gene_start) if strand == "+" else (int(gene_end) - 1) - start
        n_total += int(position.size)
        n_inside += int(((position >= 0) & (position < len(sequence))).sum())
        n_formula += int((position == formula).sum())

    # 3. Sampled site bases, read on the gene's strand.
    with_sites = np.asarray(genes.index[genes["pos_col"].map(len) > 0])
    picked = rng.choice(with_sites, size=min(n_sites, with_sites.size), replace=False)
    checked = matched = n_minus = minus_unoriented = 0
    for row in picked:
        sequence = genes.at[row, "seq_col"]
        chrom, strand = genes.at[row, "chrom_col"][0], genes.at[row, "strand_col"][0]
        k = int(rng.integers(len(genes.at[row, "pos_col"])))
        position = int(genes.at[row, "pos_col"][k])
        start = int(genes.at[row, "start_col"][k])
        base = genome.sequence(chrom, start, start + 1)
        checked += 1
        # a pos_col outside its sequence is a difference, not a crash
        site = sequence[position] if 0 <= position < len(sequence) else ""
        matched += site == oriented(base, strand)
        if strand == "-":
            n_minus += 1
            minus_unoriented += site == base

    # 4. Sampled whole gene sequences.
    distinct = genes.drop_duplicates("gene_id")
    sample = distinct.sample(min(n_genes, len(distinct)), random_state=seed)
    per_strand: dict[str, list[int]] = {"+": [0, 0], "-": [0, 0]}
    for sequence, span in zip(sample["seq_col"], sample["full_coordinates"], strict=True):
        chrom, gene_start, gene_end, strand = span.split(":")
        reference = genome.sequence(chrom, int(gene_start), int(gene_end))
        per_strand[strand][0] += 1
        per_strand[strand][1] += sequence == oriented(reference, strand)

    log.info(
        "gene sequences: %d rows, %d sites; %d sampled site bases, %d sampled genes",
        len(genes), n_total, checked, len(sample),
    )  # fmt: skip
    checks = CheckList("gene sequences")
    checks.add(f"0 <= pos_col < len(seq_col) ({n_inside} of {n_total})", n_inside == n_total)
    checks.add(f"pos_col = rbpkit's formula ({n_formula} of {n_total})", n_formula == n_total)
    checks.add(
        f"seq_col[pos_col] = genome base read on the strand ({matched} of {checked})",
        matched == checked,
    )
    checks.add(
        f"on -, seq_col[pos_col] is not the unoriented base "
        f"({n_minus - minus_unoriented} of {n_minus})",
        minus_unoriented == 0,
    )
    for strand in ("+", "-"):
        total, same = per_strand[strand]
        checks.add(
            f"{strand} strand: seq_col = genome span read on the strand ({same} of {total})",
            same == total,
        )
    return checks.checks
