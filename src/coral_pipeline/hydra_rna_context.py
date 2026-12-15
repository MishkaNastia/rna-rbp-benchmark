"""HydraRNA context experiments: what HydraRNA encodes, and which 201 nt are cut from it.

Question: does HydraRNA's encoding of more RNA around an eCLIP site help the trained HydraRNA
CORAL variant (``conf/coral_hydra_rna.yaml``) score the site? Every condition of an experiment
encodes another input and keeps the states of the same nucleotides, the site's prepared
``context.slice_length`` window (:func:`src.data.windows.extract_window`, shifted inwards at
gene ends), which then go through CORAL's cross-attention, pooling and classifier.

An experiment (``context.experiments.<name>``) is a range of gene lengths and its conditions.
A condition is an input length: a window of that many nt around the site, shifted inwards at
gene ends as ``prepare`` shifts its windows, or ``null`` for the whole gene (``seq_col``, the
pre-mRNA span with its introns).

This module (no PyTorch) makes the inputs. For every source file of ``data.cell_lines`` it makes
the ``data.length`` sites as ``prepare`` does (:func:`src.data.pipeline.process_file`), assigns
each site to the experiment by its gene length, and writes to
``<paths.coral_hydra_rna_context_work_dir>/<experiment>/inputs/``:

- ``sites.parquet``: every site, eligible or not: its gene length, region, label, base, the
  slice start in the gene, whether every window condition is centred on it (not shifted at a
  gene end), and the distance to the nearest other positive of its file in the same gene;
- ``genes.csv`` (``gene_id``, ``length``, ``sequence``): the genes of the eligible sites;
- ``slices.csv``: per condition, each input to encode (``gene_id``, ``input_start``,
  ``input_length``) and the slice to cut from it (``slice_start`` in the gene). ``slice_id``
  (``gene:slice_start``) names the nucleotides, ``state_id``
  (``gene:input_start+input_length:slice_start``) the contextual states: states are cached and
  shared by source sequence and coordinates, never by the slice's sequence, so two equal
  201-nt sequences from different surroundings are never merged. CSV because the HydraRNA
  environment has no pyarrow;
- ``slices/<cell_line>_<RBP>_rep<N>.csv``: the same, per source file (one array task each);
- ``coverage.csv`` (per source file) and ``summary.json`` (settings, counts, checks).

With ``positives_per_file`` in the experiment's entry, each file keeps that many positives,
drawn in proportion to region × gene-length bin (``context.subset``), and as many negatives
from the same (gene, region, centre base) groups, so rbpkit's 1:1 matching of each group is
kept (:func:`select_pairs`).

Checked on every site, and stopped on a mismatch: the gene's base at the site is the window's;
the window and the slice equal the prepared ``data.length`` and ``slice_length`` sequences; the
site position agrees with its genomic coordinate and the gene span; every input lies in its
gene, has its condition's length and holds its slice. With ``context.check_genome``, every
eligible gene is compared with the genome (``paths.genome_fasta``, read through its ``.fai``).
"""

from __future__ import annotations

import contextlib
import json
import logging
import time
import zlib
from pathlib import Path
from typing import TYPE_CHECKING, Any, BinaryIO

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from omegaconf import OmegaConf

from src.coral_pipeline.rna_fm_context_compare import prepared_dir
from src.data.checks import require_checks
from src.data.pipeline import process_file
from src.data.prepare import select_source_files
from src.data.windows import extract_window, window_radius

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence

    from omegaconf import DictConfig

log = logging.getLogger(__name__)

COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
#: Columns of ``sites.parquet`` taken from the pipeline's site table.
SITE_COLUMNS = [
    "site_id",
    "cell_line",
    "RBP",
    "replicate",
    "gene_id",
    "region_col",
    "label",
    "pos_col",
    "clip_index",
]
SLICE_COLUMNS = [
    "condition",
    "slice_id",
    "state_id",
    "gene_id",
    "input_start",
    "input_length",
    "slice_start",
]


def experiment_settings(cfg: DictConfig) -> dict[str, Any]:
    """The selected experiment (``context.experiment``), checked.

    Parameters
    ----------
    cfg
        Config of the ``coral_hydra_rna_context`` task.

    Returns
    -------
    dict
        ``name``, ``min_gene_length``, ``max_gene_length`` (``None``: no upper limit),
        ``conditions`` (name to input length, ``None`` for the whole gene) and
        ``positives_per_file`` (``None``: every eligible site, else the subset's size per file).

    Raises
    ------
    ValueError
        If the gene-length range is empty, ``positives_per_file`` is not positive, there is no
        condition, a window length is even,
        shorter than the slice, longer than the shortest eligible gene or than the encoder's
        limit (``rna.max_length``), or a whole-gene condition would get genes above that limit.
    """
    name = cfg.context.experiment
    experiment = OmegaConf.to_container(cfg.context.experiments[name], resolve=True)
    low = int(experiment["min_gene_length"])
    high = experiment["max_gene_length"]
    high = None if high is None else int(high)
    conditions = experiment["conditions"]
    slice_length, limit = int(cfg.context.slice_length), int(cfg.rna.max_length)
    if low <= 0 or (high is not None and high < low):
        raise ValueError(f"experiment {name}: gene lengths {low}-{high} are not a range")
    if not conditions:
        raise ValueError(f"experiment {name} has no condition")
    positives = experiment.get("positives_per_file")
    if positives is not None and int(positives) <= 0:
        raise ValueError(f"experiment {name}: positives_per_file must be positive or null")
    for condition, length in conditions.items():
        if length is None:
            if high is None or high > limit:  # never truncated: whole genes must fit
                raise ValueError(
                    f"{name}.{condition}: whole genes need max_gene_length <= {limit} nt"
                )
            continue
        window_radius(length)  # positive and odd
        if not slice_length <= length <= min(low, limit):
            raise ValueError(
                f"{name}.{condition}: a {length}-nt window must hold the {slice_length}-nt "
                f"slice and fit in the shortest eligible gene ({low} nt) and the encoder "
                f"({limit} nt)"
            )
    return {
        "name": name,
        "min_gene_length": low,
        "max_gene_length": high,
        "conditions": conditions,
        "positives_per_file": None if positives is None else int(positives),
    }


def read_genes(path: str | Path) -> pd.DataFrame:
    """Gene sequences and spans of a split file, one row per gene.

    Parameters
    ----------
    path
        rbpkit split file (two rows per gene with the same gene-level columns).

    Returns
    -------
    pandas.DataFrame
        Indexed by ``gene_id``: ``sequence`` (``seq_col``), ``chrom``, ``start``, ``end``
        (0-based half-open) and ``strand`` (from ``full_coordinates``).

    Raises
    ------
    ValueError
        If the rows of a gene give two sequences or spans.
    """
    table = pq.read_table(path, columns=["gene_id", "seq_col", "full_coordinates"]).to_pandas()
    differing = table.groupby("gene_id")[["seq_col", "full_coordinates"]].nunique().gt(1)
    if differing.any(axis=None):
        raise ValueError(f"{path}: the rows of a gene give two sequences or spans")
    genes = table.drop_duplicates("gene_id").set_index("gene_id")
    span = genes["full_coordinates"].str.rsplit(":", n=3, expand=True)
    return pd.DataFrame(
        {
            "sequence": genes["seq_col"],
            "chrom": span[0],
            "start": span[1].astype("int64"),
            "end": span[2].astype("int64"),
            "strand": span[3],
        },
        index=genes.index,
    )


def condition_input(sequence: str, pos: int, length: int | None) -> tuple[int, int]:
    """Start and length, in the gene, of what a condition encodes for the site at ``pos``.

    Parameters
    ----------
    sequence
        Gene sequence (``seq_col``).
    pos
        Site index in it (``pos_col``).
    length
        Window length (odd), or ``None`` for the whole gene.

    Returns
    -------
    tuple
        ``(start, length)``: the window of :func:`src.data.windows.extract_window`, shifted
        inwards at the gene ends, or ``(0, len(sequence))``.

    Raises
    ------
    ValueError
        If the gene is shorter than the window.
    """
    if length is None:
        return 0, len(sequence)
    window, clip_index = extract_window(sequence, pos, window_radius(length))
    if window is None:
        raise ValueError(f"a gene of {len(sequence)} nt is shorter than a {length}-nt window")
    return pos - clip_index, length


def nearest_positive(genes: Sequence[str], positions: np.ndarray, labels: np.ndarray) -> np.ndarray:
    """Distance from each site to the nearest other positive site of the same gene.

    Only the file's sampled positives are known, so this is an upper bound on the distance to
    the nearest crosslink site (rbpkit kept negatives at least 512 nt from every crosslink).

    Parameters
    ----------
    genes, positions, labels
        Gene, position in the gene and label (1 = positive) of each site of one file.

    Returns
    -------
    numpy.ndarray
        ``float64`` distances in nt; ``nan`` where the gene has no other positive.
    """
    positions, labels = np.asarray(positions, np.int64), np.asarray(labels)
    distance = np.full(len(positions), np.inf)
    codes, _ = pd.factorize(pd.Series(genes))
    for code in np.unique(codes):
        rows = np.flatnonzero(codes == code)
        where, positive = positions[rows], np.sort(positions[rows][labels[rows] == 1])
        if not len(positive):
            continue
        low = np.searchsorted(positive, where, "left")
        high = np.searchsorted(positive, where, "right")
        others_here = high - low - (labels[rows] == 1)  # a positive does not count itself
        before = np.where(low > 0, where - positive[np.maximum(low - 1, 0)], np.inf)
        after = np.where(
            high < len(positive), positive[np.minimum(high, len(positive) - 1)] - where, np.inf
        )
        distance[rows] = np.where(others_here > 0, 0, np.minimum(before, after))
    distance[np.isinf(distance)] = np.nan
    return distance


def select_pairs(
    sites: pd.DataFrame, positives: int, bins: Sequence[int], seed: Sequence[int]
) -> np.ndarray:
    """Draw ``positives`` positives of one file and as many matched negatives.

    Positives are allocated to the strata region × gene-length bin in proportion to the file's
    positives there (largest remainders), and drawn at random within each stratum. Each
    (gene, region, centre base) group then gets as many negatives, drawn at random, as it got
    positives: rbpkit matched every positive with a negative of the same gene, region and
    centre base, so each group stays balanced and the matching survives the subset.

    Parameters
    ----------
    sites
        Candidate sites of one file: ``label``, ``gene_id``, ``region_col``, ``centre_base``
        and ``gene_length``.
    positives
        Positives to keep; all of them if the file has fewer.
    bins
        Inner edges of the gene-length bins (nt), increasing.
    seed
        Seed of the random generator (e.g. the global seed and a hash of the file).

    Returns
    -------
    numpy.ndarray
        Boolean mask over ``sites``.

    Raises
    ------
    ValueError
        If a (gene, region, centre base) group has fewer negatives than positives.
    """
    rng = np.random.default_rng(list(seed))
    groups = ["gene_id", "region_col", "centre_base"]
    label = sites["label"].to_numpy() == 1
    counts = sites.groupby(groups)["label"].agg(["sum", "count"])
    if (counts["sum"] * 2 > counts["count"]).any():
        raise ValueError("a (gene, region, centre base) group has more positives than negatives")
    chosen = np.zeros(len(sites), dtype=bool)
    candidates = np.flatnonzero(label)
    if positives >= len(candidates):
        chosen[candidates] = True
    else:
        length_bin = np.searchsorted(np.asarray(bins), sites["gene_length"].to_numpy(), "right")
        strata = pd.Series(list(zip(sites["region_col"], length_bin, strict=True)))[candidates]
        sizes = strata.value_counts(sort=False).sort_index()
        share = sizes.to_numpy() * positives / len(candidates)
        quota = np.floor(share).astype(int)
        quota[np.argsort(-(share - quota), kind="stable")[: positives - quota.sum()]] += 1
        for stratum, take in zip(sizes.index, quota, strict=True):
            rows = candidates[(strata == stratum).to_numpy()]
            chosen[rng.choice(rows, size=take, replace=False)] = True
    taken = sites.loc[chosen].groupby(groups).size()
    negatives = sites.index[~label]
    for key, frame in sites.loc[negatives].groupby(groups):
        need = int(taken.get(key, 0))
        if need:
            rows = sites.index.get_indexer(frame.index)
            chosen[rng.choice(rows, size=need, replace=False)] = True
    return chosen


def read_fasta_index(path: str | Path) -> dict[str, tuple[int, int, int, int]]:
    """A ``samtools faidx`` index: sequence name to (length, offset, bases and bytes per line)."""
    index = {}
    for line in Path(path).read_text(encoding="ascii").splitlines():
        name, length, offset, line_bases, line_bytes = line.split("\t")[:5]
        index[name] = (int(length), int(offset), int(line_bases), int(line_bytes))
    return index


def genome_sequence(
    handle: BinaryIO,
    index: Mapping[str, tuple[int, int, int, int]],
    chrom: str,
    start: int,
    end: int,
    strand: str,
) -> str:
    """Genome sequence of ``chrom:start-end`` (0-based half-open), uppercase, 5'→3' on ``strand``.

    Parameters
    ----------
    handle
        The FASTA file, opened in binary mode.
    index
        Its :func:`read_fasta_index`.
    chrom, start, end, strand
        Region; on ``-`` the reverse complement is returned.

    Returns
    -------
    str
        ``end - start`` bases.

    Raises
    ------
    ValueError
        If the region is outside the sequence or the file gives another number of bases.
    """
    length, offset, line_bases, line_bytes = index[chrom]
    if not 0 <= start <= end <= length:
        raise ValueError(f"{chrom}:{start}-{end} is outside a sequence of {length} nt")

    def byte(base: int) -> int:
        return offset + base // line_bases * line_bytes + base % line_bases

    handle.seek(byte(start))
    raw = handle.read(byte(end) - byte(start)).decode("ascii")
    sequence = raw.replace("\n", "").replace("\r", "").upper()
    if len(sequence) != end - start:
        raise ValueError(f"{chrom}:{start}-{end}: read {len(sequence)} bases")
    return sequence[::-1].translate(COMPLEMENT) if strand == "-" else sequence


def check_genes_against_genome(genes: pd.DataFrame, fasta: str | Path) -> dict[str, Any]:
    """Compare each gene's sequence with the genome over its span (reverse complement on ``-``).

    Parameters
    ----------
    genes
        Output of :func:`read_genes` (any subset).
    fasta
        Genome FASTA with a ``.fai`` index beside it.

    Returns
    -------
    dict
        ``genes``, ``equal`` and up to 10 ``mismatches`` (gene ids).
    """
    index = read_fasta_index(f"{fasta}.fai")
    mismatches = []
    with open(fasta, "rb") as handle:
        for gene_id, gene in genes.iterrows():
            expected = genome_sequence(
                handle, index, gene["chrom"], gene["start"], gene["end"], gene["strand"]
            )
            if gene["sequence"].upper() != expected:
                mismatches.append(str(gene_id))
    return {
        "genes": len(genes),
        "equal": len(genes) - len(mismatches),
        "mismatches": mismatches[:10],
    }


def _process(cfg: DictConfig, path: str | Path) -> Any:
    """:func:`process_file` at ``data.length``; pandas 2 needs the pandas 3 string dtype."""
    infer = int(pd.__version__.split(".")[0]) < 3  # pandas 2 (the coral-rna-fm env)
    option = pd.option_context("future.infer_string", True) if infer else contextlib.nullcontext()
    with option:
        return process_file(
            path,
            window_radius(cfg.data.length),
            drop_columns=list(cfg.preprocessing.drop_columns),
            splits=list(cfg.data.splits),
            validate=cfg.preprocessing.validate,
        )


def _prepared(cfg: DictConfig, length: int, rbp: str, cell_line: str, replicate: int) -> pd.Series:
    """Prepared windows of ``length`` nt of one source file, by ``site_id``."""
    path = prepared_dir(cfg, length) / rbp / f"{cfg.data.split}.parquet"
    table = pd.read_parquet(path, columns=["site_id", "seq", "cell_line", "replicate"])
    keep = (table["cell_line"] == cell_line) & (table["replicate"] == replicate)
    return table.loc[keep].set_index("site_id")["seq"]


def file_inputs(
    cfg: DictConfig, path: str | Path, experiment: Mapping[str, Any]
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    """Sites, eligible genes and slices of one source file, checked.

    Parameters
    ----------
    cfg
        Config of the ``coral_hydra_rna_context`` task.
    path
        rbpkit split file.
    experiment
        Output of :func:`experiment_settings`.

    Returns
    -------
    sites, genes, slices, coverage
        ``sites``: :data:`SITE_COLUMNS` and ``gene_length``, ``centre_base``, ``slice_start``,
        ``slice_id``, ``centred`` (every window condition centred on the site), ``eligible``,
        ``nearest_positive``. ``genes``: the eligible genes (:func:`read_genes` columns).
        ``slices``: :data:`SLICE_COLUMNS`, one row per distinct slice and condition of the
        eligible sites. ``coverage``: one row of counts.

    Raises
    ------
    ValueError
        If a check fails.
    """
    processed = _process(cfg, path)
    info, sites = processed.info, processed.sites
    genes = read_genes(path)
    length, slice_length = int(cfg.data.length), int(cfg.context.slice_length)
    gene = genes.reindex(sites["gene_id"])
    sequences, positions = gene["sequence"].tolist(), sites["pos_col"].to_numpy()
    window_starts = positions - sites["clip_index"].to_numpy()
    slice_starts = np.array(
        [
            condition_input(s, int(p), slice_length)[0]
            for s, p in zip(sequences, positions, strict=True)
        ],
        dtype=np.int64,
    )
    gene_length = gene["sequence"].str.len().to_numpy()
    forward = (gene["strand"] == "+").to_numpy()
    expected_pos = np.where(
        forward,
        sites["start_col"].to_numpy() - gene["start"].to_numpy(),
        gene["end"].to_numpy() - sites["end_col"].to_numpy(),
    )
    windows = _prepared(cfg, length, info.rbp, info.cell_line, info.replicate)
    pieces = _prepared(cfg, slice_length, info.rbp, info.cell_line, info.replicate)
    cut = [s[a : a + slice_length] for s, a in zip(sequences, slice_starts, strict=True)]
    checks = {
        "every site's gene is in the file": not gene["sequence"].isna().any(),
        "gene spans have the sequence's length": bool(
            ((genes["end"] - genes["start"]) == genes["sequence"].str.len()).all()
        ),
        "gene base at the site is the window's site base": all(
            s[p] == w[c]
            for s, p, w, c in zip(
                sequences, positions, sites["seq"], sites["clip_index"], strict=True
            )
        ),
        f"the {length}-nt window is the gene's at its start": all(
            s[a : a + length] == w
            for s, a, w in zip(sequences, window_starts, sites["seq"], strict=True)
        ),
        "chromosome and strand are the gene's": bool(
            (sites["chrom_col"].to_numpy() == gene["chrom"].to_numpy()).all()
            and (sites["strand_col"].to_numpy() == gene["strand"].to_numpy()).all()
        ),
        "site position agrees with its genomic coordinate": bool((positions == expected_pos).all()),
        f"same sites as the prepared L{length} set": set(windows.index) == set(sites["site_id"]),
        f"windows equal the prepared L{length} set": bool(
            (windows.reindex(sites["site_id"]).to_numpy() == sites["seq"].to_numpy()).all()
        ),
        f"slices equal the prepared L{slice_length} windows": bool(
            (pieces.reindex(sites["site_id"]).to_numpy() == np.array(cut, dtype=object)).all()
        ),
    }
    high = experiment["max_gene_length"]
    eligible = (gene_length >= experiment["min_gene_length"]) & (
        True if high is None else gene_length <= high
    )
    # centred in every window condition: the largest window is not shifted at a gene end
    radius = max(
        [window_radius(n) for n in experiment["conditions"].values() if n is not None],
        default=0,
    )
    table = sites[SITE_COLUMNS].assign(
        gene_length=gene_length,
        centre_base=[s[p] for s, p in zip(sequences, positions, strict=True)],
        slice_start=slice_starts,
        slice_id=sites["gene_id"] + ":" + pd.Series(slice_starts, index=sites.index).astype(str),
        centred=(positions >= radius) & (gene_length - positions - 1 >= radius),
        eligible=eligible,
        nearest_positive=nearest_positive(sites["gene_id"], positions, sites["label"].to_numpy()),
    )
    subset = cfg.context.subset
    sampled = int(eligible.sum())
    if experiment["positives_per_file"] is not None:
        key = zlib.crc32(f"{info.cell_line}/{info.rbp}/{info.replicate}".encode())
        rows = np.flatnonzero(eligible)
        keep = select_pairs(
            table.iloc[rows],
            experiment["positives_per_file"],
            subset.gene_length_bins,
            (int(subset.seed), key),
        )
        eligible = np.zeros(len(table), dtype=bool)
        eligible[rows[keep]] = True
        table["eligible"] = eligible
    rows = []
    for condition, input_length in experiment["conditions"].items():
        for site in np.flatnonzero(eligible):
            start, size = condition_input(sequences[site], int(positions[site]), input_length)
            gene_id = table["gene_id"].iat[site]
            rows.append(
                (
                    condition,
                    table["slice_id"].iat[site],
                    f"{gene_id}:{start}+{size}:{slice_starts[site]}",
                    gene_id,
                    start,
                    size,
                    slice_starts[site],
                )
            )
    slices = pd.DataFrame(rows, columns=SLICE_COLUMNS).drop_duplicates()
    checks["every input lies in its gene, has its length and holds its slice"] = bool(
        (
            (slices["input_start"] >= 0)
            & (slices["input_start"] <= slices["slice_start"])
            & (
                slices["slice_start"] + slice_length
                <= slices["input_start"] + slices["input_length"]
            )
            & (
                slices["input_start"] + slices["input_length"]
                <= slices["gene_id"].map(genes["sequence"].str.len())
            )
        ).all()
    )
    sized = slices["condition"].map(experiment["conditions"])
    checks["every window has its condition's length"] = bool(
        (sized.isna() | (sized == slices["input_length"])).all()
    )
    require_checks(
        {f"{info.cell_line} {info.rbp} rep{info.replicate}: {k}": v for k, v in checks.items()}
    )
    positives = table["label"] == 1
    coverage = {
        "cell_line": info.cell_line,
        "rbp": info.rbp,
        "replicate": info.replicate,
        "sites": len(table),
        "positives": int(positives.sum()),
        "eligible_sites": int(eligible.sum()),
        "eligible_positives": int((eligible & positives).sum()),
        "sites_before_subset": sampled,
        "eligible_genes": int(table.loc[eligible, "gene_id"].nunique()),
        "shorter_gene_sites": int((gene_length < experiment["min_gene_length"]).sum()),
        "longer_gene_sites": 0 if high is None else int((gene_length > high).sum()),
        "few_positives": bool((eligible & positives).sum() < cfg.context.min_positives),
    }
    used = genes.loc[table.loc[eligible, "gene_id"].unique()]
    return table, used, slices, coverage


def inputs_dir(cfg: DictConfig) -> Path:
    """``<paths.coral_hydra_rna_context_work_dir>/<experiment>/inputs``."""
    return Path(cfg.paths.coral_hydra_rna_context_work_dir) / cfg.context.experiment / "inputs"


def states_dir(cfg: DictConfig, unit: str | None) -> Path:
    """Slice stores of one source file (``unit``) or of all files (``None``)."""
    if cfg.context.states_dir:
        return Path(cfg.context.states_dir)
    root = Path(cfg.paths.coral_hydra_rna_context_work_dir) / cfg.context.experiment / "states"
    return root / (unit or "all")


def output_dir(cfg: DictConfig, cell_line: str, rbp: str, replicate: int) -> Path:
    """Prediction folder of one source file."""
    root = Path(cfg.paths.coral_hydra_rna_context_dir) / cfg.context.experiment
    return root / cell_line / rbp / f"rep{replicate}"


def unit_name(row: Mapping[str, Any]) -> str:
    """``<cell_line>_<RBP>_rep<N>``: the name of one source file's slice table."""
    return f"{row['cell_line']}_{row['rbp']}_rep{row['replicate']}"


def prepare_context_inputs(cfg: DictConfig) -> Path:
    """Write the inputs of ``context.experiment`` for every selected source file.

    Parameters
    ----------
    cfg
        Config of the ``coral_hydra_rna_context`` task.

    Returns
    -------
    Path
        ``<paths.coral_hydra_rna_context_work_dir>/<experiment>/inputs``.

    Raises
    ------
    ValueError
        If the folder holds finished inputs and ``context.overwrite`` is false, two
        replicates of a cell line and RBP are selected, two files give one gene two
        sequences, a check fails, or a gene differs from the genome.
    """
    experiment = experiment_settings(cfg)
    out = Path(cfg.paths.coral_hydra_rna_context_work_dir) / experiment["name"] / "inputs"
    if (out / "summary.json").exists() and not cfg.context.overwrite:
        raise ValueError(f"{out} holds finished inputs; set context.overwrite=true to replace them")
    files, _ = select_source_files(cfg)
    if files.duplicated(["cell_line", "rbp"]).any():
        raise ValueError("select one replicate per cell line and RBP (data.replicates)")
    started = time.perf_counter()
    sites, slices, coverage = [], [], []
    genes: dict[str, pd.Series] = {}  # kept once: long genes recur in many files
    for path in files["path"]:
        file_sites, file_genes, file_slices, row = file_inputs(cfg, path, experiment)
        for gene_id, gene in file_genes.iterrows():
            if gene_id not in genes:
                genes[gene_id] = gene
            elif genes[gene_id]["sequence"] != gene["sequence"]:
                raise ValueError(f"two source files give gene {gene_id} two sequences")
        sites.append(file_sites)
        slices.append(file_slices.assign(unit=unit_name(row)))
        coverage.append(row)
        log.info(
            "%s %s: %d of %d sites eligible",
            row["cell_line"],
            row["rbp"],
            row["eligible_sites"],
            row["sites"],
        )
    sites, slices = pd.concat(sites, ignore_index=True), pd.concat(slices, ignore_index=True)
    columns = ["sequence", "chrom", "start", "end", "strand"]
    genes = pd.DataFrame.from_dict(genes, orient="index", columns=columns)
    if sites["site_id"].duplicated().any():
        raise ValueError("a site_id occurs twice")
    per_file = slices
    slices = (
        slices.drop(columns="unit")
        .drop_duplicates()
        .sort_values(["condition", "gene_id", "slice_start"])
    )
    if slices.duplicated(["condition", "slice_id"]).any():
        raise ValueError("a slice gets two inputs in one condition")
    if slices.duplicated(["condition", "state_id"]).any():
        raise ValueError("a state_id names two slices in one condition")
    genome = None
    if cfg.context.check_genome:
        genome = check_genes_against_genome(genes, cfg.paths.genome_fasta)
        if genome["equal"] != genome["genes"]:
            raise ValueError(f"genes differ from the genome: {genome}")

    out.mkdir(parents=True, exist_ok=True)
    (out / "summary.json").unlink(missing_ok=True)  # written last: marks finished inputs
    sites.to_parquet(out / "sites.parquet", index=False)
    lengths = genes["sequence"].str.len()
    genes.assign(length=lengths).rename_axis("gene_id").reset_index()[
        ["gene_id", "length", "sequence"]
    ].to_csv(out / "genes.csv", index=False)
    slices.to_csv(out / "slices.csv", index=False)
    (out / "slices").mkdir(exist_ok=True)
    for stale in (out / "slices").glob("*.csv"):  # of an earlier, overwritten run
        stale.unlink()
    for unit, frame in per_file.groupby("unit", sort=False):
        frame.drop(columns="unit").to_csv(out / "slices" / f"{unit}.csv", index=False)
    pd.DataFrame(coverage).to_csv(out / "coverage.csv", index=False)
    eligible = sites.loc[sites["eligible"]]
    inputs = slices.drop_duplicates(["condition", "gene_id", "input_start", "input_length"])
    summary = {
        "experiment": experiment,
        "data": {
            "cell_lines": list(cfg.data.cell_lines),
            "replicates": list(cfg.data.replicates),
            "split": cfg.data.split,
            "length": cfg.data.length,
            "slice_length": cfg.context.slice_length,
        },
        "subset": OmegaConf.to_container(cfg.context.subset, resolve=True),
        "files": len(coverage),
        "sites": len(sites),
        "eligible_sites": len(eligible),
        "eligible_positives": int(eligible["label"].sum()),
        "eligible_share": round(len(eligible) / len(sites), 6) if len(sites) else None,
        "eligible_genes": len(genes),
        "eligible_gene_nt": int(lengths.sum()),
        "genes_with_n": int(genes["sequence"].str.contains("N").sum()),
        "conditions": {  # what HydraRNA encodes: distinct inputs, their nucleotides, slices cut
            condition: {
                "inputs": int((inputs["condition"] == condition).sum()),
                "input_nt": int(inputs.loc[inputs["condition"] == condition, "input_length"].sum()),
                "slices": int((slices["condition"] == condition).sum()),
            }
            for condition in experiment["conditions"]
        },
        "files_with_few_positives": int(sum(row["few_positives"] for row in coverage)),
        "checks": "all passed (per file, see file_inputs)",
        "genome": genome,
        "seconds": round(time.perf_counter() - started, 1),
    }
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    log.info(
        "inputs written to %s: %s",
        out,
        {k: summary[k] for k in ("sites", "eligible_sites", "eligible_genes")},
    )
    return out
