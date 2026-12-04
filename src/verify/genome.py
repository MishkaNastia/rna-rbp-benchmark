"""Compare every window of a sequence set with the reference genome (no pipeline code).

For a row with window length L and site offset c = clip_index:

- ``+`` strand: the window is genome[start_col - c : start_col - c + L];
- ``-`` strand: it is the reverse complement of genome[start_col + c + 1 - L : start_col + c + 1].

The genome is read through its ``.fai`` index, one whole chromosome at a time (one sequential
read instead of a seek per window). Soft-masked (lowercase) bases count as their uppercase
letter. All rows of the files checked are held in memory at once (``seq`` alone takes about
L bytes per row), so check a whole split in a SLURM job.
"""

from __future__ import annotations

import logging
from collections import Counter
from collections.abc import Iterable
from pathlib import Path

import pandas as pd

from src.verify.common import Check, CheckList

log = logging.getLogger(__name__)

__all__ = ["Genome", "check_genome", "chromosome_sizes"]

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
