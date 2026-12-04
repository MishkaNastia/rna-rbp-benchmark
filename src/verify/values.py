"""Check that every column of every row of a sequence set holds a sensible value.

The rules are written out here, without the pipeline code. Each RBP file is read once, one
at a time; only one 64-bit hash per ``site_id`` and one entry per gene are kept across files.

Per row, with L = length and W = (L - 1) // 2, for the source file the row names
(``cell_line``, ``RBP``, ``replicate``, ``split``) and that file's rbpkit report:

- ``gene_id`` matches ``gene_id_pattern`` in full; ``pos_col`` >= 0;
- ``chrom_col`` is a sequence of the report's genome; 0 <= ``start_col`` < its length;
  ``end_col`` = ``start_col`` + 1 (one-nucleotide sites); ``strand_col`` is ``+`` or ``-``;
- ``region_col`` is one of the report's ``active_regions``;
- ``RBP`` is the folder of its file; ``is_crosslinked`` is true or false; ``label`` is 1
  where it is true and 0 where false;
- ``seq`` has L letters A, C, G, T or N; 0 <= ``clip_index`` < L; ``window`` = W;
  ``length`` = L;
- ``cell_line``, ``replicate`` and ``split`` are those of the set's ``config.yaml``;
- ``site_id`` is 64 lowercase hex characters, unique in the set; ``seq_id`` = ``site_id`` +
  ``"_L<L>"``.

Per gene across the set: one chromosome, one strand and one gene start, where the gene start
is ``start_col - pos_col`` on ``+`` and ``start_col + pos_col`` on ``-`` (``pos_col`` counts
from the gene's 5' end). rbpkit builds every coordinate this way (all 23.4 million sites of
the 2026-11 rbpkit files follow it).
"""

from __future__ import annotations

import logging
from collections import defaultdict
from collections.abc import Mapping, Sequence
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from src.verify.common import OUTPUT_COLUMNS, OUTPUT_TYPES, Check, CheckList, type_ok
from src.verify.rbpkit import Reference

log = logging.getLogger(__name__)

__all__ = ["check_values"]

#: Key of the source file a row comes from.
SOURCE_KEY = ["cell_line", "RBP", "replicate", "split"]
_EXAMPLES = 3


class _Tally:
    """Rows that break each rule, with a few examples, in the order the rules were first seen."""

    def __init__(self) -> None:
        self.bad: dict[str, int] = {}
        self.examples: dict[str, list[str]] = {}

    def add(self, name: str, frame: pd.DataFrame, bad: pd.Series, columns: Sequence[str]) -> None:
        """Count the rows of ``frame`` where ``bad`` is true under rule ``name``."""
        self.bad.setdefault(name, 0)
        examples = self.examples.setdefault(name, [])
        bad = bad.astype("boolean").fillna(True).astype(bool)  # a missing value breaks the rule
        n = int(bad.sum())
        if not n:
            return
        self.bad[name] += n
        for _, row in frame.loc[bad].head(max(_EXAMPLES - len(examples), 0)).iterrows():
            where = f"{row['RBP']} {row['cell_line']} rep{row['replicate']}"
            values = ", ".join(f"{column}={row[column]!r}" for column in columns)
            examples.append(f"{where}, gene {row['gene_id']} pos {row['pos_col']}: {values}")


def _source_rules(
    frame: pd.DataFrame, references: Mapping[tuple, Reference], tally: _Tally
) -> None:
    """Rules that need the row's source file: its genome and its regions."""
    known = pd.Series(False, index=frame.index)
    chrom_ok = pd.Series(True, index=frame.index)
    inside = pd.Series(True, index=frame.index)
    region_ok = pd.Series(True, index=frame.index)
    for key, index in frame.groupby(SOURCE_KEY, sort=False).indices.items():
        reference = references.get(tuple(key))
        if reference is None:
            continue
        rows = frame.iloc[index]
        known.iloc[index] = True
        size = rows["chrom_col"].map(reference.chromosomes)
        chrom_ok.iloc[index] = size.notna().to_numpy()
        inside.iloc[index] = (
            size.isna() | ((rows["start_col"] >= 0) & (rows["start_col"] < size))
        ).to_numpy()
        region_ok.iloc[index] = rows["region_col"].isin(reference.regions).to_numpy()
    tally.add(
        "every row comes from a source file of the set with an rbpkit report",
        frame,
        ~known,
        SOURCE_KEY,
    )
    tally.add(
        "chrom_col is a sequence of the file's reference genome", frame, ~chrom_ok, ["chrom_col"]
    )
    tally.add(
        "0 <= start_col < length of the chromosome", frame, ~inside, ["chrom_col", "start_col"]
    )
    tally.add(
        "region_col is one of the file's rbpkit active_regions", frame, ~region_ok, ["region_col"]
    )


def _row_rules(
    frame: pd.DataFrame,
    rbp: str,
    *,
    length: int,
    split: str,
    cell_lines: Sequence[str],
    replicates: Sequence[int],
    gene_id_pattern: str,
    tally: _Tally,
) -> None:
    """Rules on the values of one RBP file that need only the row and the set's config."""
    w = (length - 1) // 2
    crosslinked = frame["is_crosslinked"]
    if crosslinked.dtype == bool:
        expected_label = crosslinked.astype("int64")
        not_boolean = pd.Series(False, index=frame.index)
    else:
        expected_label = crosslinked.map({True: 1, False: 0})
        not_boolean = ~crosslinked.map(lambda v: isinstance(v, (bool, np.bool_)))
    # letters and length apart: pyarrow's regex engine (RE2) refuses {n} above 1000
    seq_ok = frame["seq"].str.fullmatch("[ACGTN]+", na=False) & (frame["seq"].str.len() == length)
    rules = [
        ("gene_id matches verify.gene_id_pattern", ~frame["gene_id"].str.fullmatch(gene_id_pattern, na=False), ["gene_id"]),
        ("pos_col >= 0", frame["pos_col"] < 0, ["pos_col"]),
        ("end_col = start_col + 1", frame["end_col"] != frame["start_col"] + 1, ["start_col", "end_col"]),
        ("strand_col is + or -", ~frame["strand_col"].isin(["+", "-"]), ["strand_col"]),
        ("RBP = the RBP folder of its file", frame["RBP"] != rbp, ["RBP"]),
        ("is_crosslinked is true or false", not_boolean, ["is_crosslinked"]),
        (f"seq has {length} letters A, C, G, T or N", ~seq_ok, ["seq"]),
        (f"0 <= clip_index < {length}", (frame["clip_index"] < 0) | (frame["clip_index"] >= length), ["clip_index"]),
        (f"window = {w}", frame["window"] != w, ["window"]),
        (f"length = {length}", frame["length"] != length, ["length"]),
        ("label = 1 if is_crosslinked else 0", frame["label"] != expected_label, ["label", "is_crosslinked"]),
        (f"cell_line is one of {list(cell_lines)}", ~frame["cell_line"].isin(list(cell_lines)), ["cell_line"]),
        (f"replicate is one of {list(replicates)}", ~frame["replicate"].isin(list(replicates)), ["replicate"]),
        (f"split = {split}", frame["split"] != split, ["split"]),
        ("site_id is 64 lowercase hex characters", ~frame["site_id"].str.fullmatch("[0-9a-f]{64}", na=False), ["site_id"]),
        (f"seq_id = site_id + '_L{length}'", frame["seq_id"] != frame["site_id"] + f"_L{length}", ["seq_id"]),
    ]  # fmt: skip
    for name, bad, columns in rules:
        tally.add(name, frame, bad, columns)


def check_values(
    files: Mapping[str, str | Path],
    *,
    length: int,
    split: str,
    cell_lines: Sequence[str],
    replicates: Sequence[int],
    gene_id_pattern: str,
    references: Mapping[tuple, Reference] | None,
) -> list[Check]:
    """Check every column of every row of a set's RBP files.

    Parameters
    ----------
    files : mapping of str to str or Path
        RBP name to its ``<RBP>/<split>.parquet``, for every RBP of the set.
    length : int
        Sequence length L of the set (its ``config.yaml``).
    split : str
        Split of the set.
    cell_lines : sequence of str
        ``data.cell_lines`` of the set.
    replicates : sequence of int
        ``data.replicates`` of the set.
    gene_id_pattern : str
        Regular expression every ``gene_id`` matches in full.
    references : mapping of tuple to Reference, or None
        Source key (cell_line, RBP, replicate, split) to the rbpkit reference of that source
        file. None skips the rules that need it (chromosome, coordinates inside it, region).

    Returns
    -------
    list of Check
        Group ``values``: the files and their columns, one check per rule over all rows, and
        the per-gene coordinates.
    """
    checks = CheckList("values")
    tally = _Tally()
    missing = [rbp for rbp, path in files.items() if not Path(path).is_file()]
    checks.add(
        f"every RBP of the set has its file ({len(files) - len(missing)} of {len(files)})",
        not missing,
        f"missing: {missing[:10]}",
    )
    bad_schema: list[str] = []
    nulls: dict[str, int] = defaultdict(int)
    hashes: list[np.ndarray] = []
    places: dict[str, set[tuple[str, str, int]]] = defaultdict(set)
    rows = 0
    for rbp, path in files.items():
        path = Path(path)
        if not path.is_file():
            continue
        table = pq.read_table(path)
        names = table.schema.names
        wrong = [
            f"{field.name}: {field.type}"
            for field in table.schema
            if field.name in OUTPUT_TYPES and not type_ok(field.type, OUTPUT_TYPES[field.name])
        ]
        if names != OUTPUT_COLUMNS or wrong:
            bad_schema.append(f"{rbp}/{path.name}: columns {names}, wrong types {wrong}")
            continue  # the rules below need the 19 columns
        for column in OUTPUT_COLUMNS:
            nulls[column] += table.column(column).null_count
        frame = table.to_pandas(ignore_metadata=True)
        rows += len(frame)
        _row_rules(
            frame,
            rbp,
            length=length,
            split=split,
            cell_lines=cell_lines,
            replicates=replicates,
            gene_id_pattern=gene_id_pattern,
            tally=tally,
        )
        if references is not None:
            _source_rules(frame, references, tally)
        hashes.append(pd.util.hash_pandas_object(frame["site_id"], index=False).to_numpy())
        # pos_col counts from the gene's 5' end: the gene starts at start - pos on +, start + pos on -
        gene_start = np.where(
            frame["strand_col"] == "+",
            frame["start_col"] - frame["pos_col"],
            frame["start_col"] + frame["pos_col"],
        )
        genes = frame[["gene_id", "chrom_col", "strand_col"]].assign(gene_start=gene_start)
        for gene, chrom, strand, gene_start in genes.drop_duplicates().itertuples(index=False):
            places[gene].add((chrom, strand, int(gene_start)))
        log.info("values: %s/%s, %d rows", rbp, path.name, len(frame))

    checks.add(
        "every RBP file has the 19 output columns in order, with the pipeline's types",
        not bad_schema,
        "\n".join(bad_schema[:5]),
    )
    with_nulls = {column: n for column, n in nulls.items() if n}
    checks.add("no missing value in any column", not with_nulls, f"missing values: {with_nulls}")
    for name, bad in tally.bad.items():
        checks.add(
            f"{name} ({rows - bad} of {rows} rows)", not bad, "\n".join(tally.examples[name])
        )
    all_hashes = np.concatenate(hashes) if hashes else np.empty(0, dtype=np.uint64)
    repeated = len(all_hashes) - len(np.unique(all_hashes))
    checks.add(
        f"site_id unique in the set ({rows} rows)",
        repeated == 0,
        f"{repeated} rows repeat a site_id (compared as 64-bit hashes: the chance that two "
        f"different site_ids share one is below {rows**2 / 2**65:.0e})",
    )
    split_genes = {gene: sorted(found) for gene, found in places.items() if len(found) > 1}
    checks.add(
        f"one chromosome, strand and gene start per gene_id across the set ({len(places)} genes)",
        not split_genes,
        "\n".join(f"{gene}: {found[:3]}" for gene, found in list(split_genes.items())[:_EXAMPLES]),
    )
    return checks.checks
