"""Similarity of the evaluation RBPs and RNAs to CORAL's training sets (stage 5).

Every checkpoint is compared with its own training set (:mod:`src.failure_analysis.training`):
the released model with redundant fold 1596 (train + val), the frozen-encoder heads with
component-wise fold 256 (train). One search per kind serves both sets: the databases hold the
union of the sets' sequences and hits are kept per set by membership.

Proteins (:func:`protein_features`): BLASTP of the 98 evaluation RBPs (``paths.rbp_fasta``)
against the training proteins. Identity follows CORAL's own clustering (MMseqs2, 60 % protein
identity at 60 % coverage, ``Models/Coral/README.md``): a training protein counts as similar at
identity x only if its best alignment covers at least ``protein.coverage`` of both sequences, so
a short, highly identical stretch (one shared domain) does not count as a similar protein. The
closest training protein (best bit score, any coverage) is reported with its coverage.

RNAs: the evaluation genes (the pre-mRNA ``seq_col`` of the rbpkit files, from which the
windows were cut) are searched with BLASTN against the training RNAs, on the plus strand,
with repeats (RepeatMasker, ``paths.rmsk_gtf``) in lower case so that no alignment starts in a
repeat (``-lcase_masking``; alignments may extend through one).
:mod:`src.failure_analysis.similarity_sites` turns the gene-level alignments into features of
each site at three levels (the run's window, a site-centred context and the whole gene).

Coordinates: gene coordinates are 0-based offsets in ``seq_col``; ``full_coordinates`` is
``chrom:start:end:strand`` with ``end - start = len(seq_col)`` (0-based, half-open); a site's
offset is ``pos_col``. BLAST positions (1-based, inclusive) become 0-based half-open.
"""

from __future__ import annotations

import gzip
import hashlib
import itertools
import json
import logging
import re
import shutil
import subprocess
import tempfile
from contextlib import ExitStack
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from omegaconf import DictConfig, OmegaConf

from src.data.clip import split_path
from src.failure_analysis.baseline import baseline_rbps, unify_tables
from src.failure_analysis.training import (
    clean_protein,
    sequence_key,
    training_tables,
    write_fasta,
)

log = logging.getLogger(__name__)

#: BLAST tabular columns read (``-outfmt "6 ..."``).
BLAST_COLUMNS = (
    "qseqid",
    "sseqid",
    "pident",
    "length",
    "mismatch",
    "gapopen",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "nident",
    "qlen",
    "slen",
)
#: Gene-level columns of the rbpkit files kept for the later stages.
GENE_COLUMNS = (
    "gene_id",
    "full_coordinates",
    "exon_coordinates",
    "intron_coordinates",
    "utr3_coordinates",
    "utr5_coordinates",
)


class SimilarityError(RuntimeError):
    """An input is missing or inconsistent, or a search failed."""


# ---------------------------------------------------------------------------------------------
# Paths and helpers
# ---------------------------------------------------------------------------------------------


def similarity_dir(cfg: DictConfig) -> Path:
    """``<paths.failure_analysis_dir>/similarity``."""
    return Path(cfg.paths.failure_analysis_dir) / "similarity"


def work_dir(cfg: DictConfig) -> Path:
    """Large intermediate files (masked gene FASTA): ``<paths.scratch_dir>/failure_analysis``."""
    return Path(cfg.paths.scratch_dir) / "failure_analysis" / "similarity"


def database_prefix(cfg: DictConfig, kind: str) -> Path:
    """BLAST database of the training ``rnas`` or ``proteins``."""
    return similarity_dir(cfg) / "blastdb" / kind


def _settings_hash(settings: dict[str, Any]) -> str:
    return hashlib.sha256(json.dumps(settings, sort_keys=True, default=str).encode()).hexdigest()


def run_command(command: list[str]) -> None:
    """Run a command; raise :class:`SimilarityError` with its stderr if it fails."""
    log.info("running %s", " ".join(command))
    done = subprocess.run(command, capture_output=True, text=True, check=False)
    if done.returncode != 0:
        raise SimilarityError(f"{command[0]} failed ({done.returncode}): {done.stderr.strip()}")


def union_length(starts: np.ndarray, ends: np.ndarray) -> int:
    """Total length of the union of half-open intervals ``[starts, ends)``."""
    if len(starts) == 0:
        return 0
    order = np.argsort(starts, kind="stable")
    s, e = np.asarray(starts)[order], np.asarray(ends)[order]
    reach = np.maximum.accumulate(e)
    first = np.flatnonzero(np.r_[True, s[1:] > reach[:-1]])
    return int((np.maximum.reduceat(e, first) - s[first]).sum())


def merge_intervals(starts: np.ndarray, ends: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Sorted, disjoint union of half-open intervals."""
    if len(starts) == 0:
        return np.zeros(0, np.int64), np.zeros(0, np.int64)
    order = np.argsort(starts, kind="stable")
    s, e = np.asarray(starts, np.int64)[order], np.asarray(ends, np.int64)[order]
    reach = np.maximum.accumulate(e)
    new = np.r_[True, s[1:] > reach[:-1]]
    first = np.flatnonzero(new)
    return s[first], np.maximum.reduceat(e, first)


def covered_before(starts: np.ndarray, ends: np.ndarray, x: np.ndarray) -> np.ndarray:
    """Covered length in ``[0, x)`` of the disjoint sorted intervals, for every ``x``."""
    x = np.asarray(x, np.int64)
    if len(starts) == 0:
        return np.zeros(x.shape, np.int64)
    cumulative = np.r_[0, np.cumsum(ends - starts)]
    i = np.searchsorted(starts, x, side="right") - 1
    inside = np.where(i >= 0, np.minimum(x, ends[np.maximum(i, 0)]) - starts[np.maximum(i, 0)], 0)
    return np.where(i >= 0, cumulative[np.maximum(i, 0)] + np.maximum(inside, 0), 0)


def read_blast_table(path: str | Path) -> pd.DataFrame:
    """BLAST tabular output (:data:`BLAST_COLUMNS`), positions made 0-based half-open.

    ``qs``/``qe`` and ``ss``/``se``: start and end on the query and subject (``ss < se`` also on
    the minus strand, with ``minus`` set).
    """
    table = pd.read_csv(path, sep="\t", names=list(BLAST_COLUMNS), header=None)
    table = table.astype(
        {"qseqid": str, "sseqid": str, "pident": np.float32, "evalue": np.float64}
        | {c: np.int64 for c in ("length", "mismatch", "gapopen", "nident", "qlen", "slen")}
        | {c: np.int64 for c in ("qstart", "qend", "sstart", "send")}
        | {"bitscore": np.float32}
    )
    out = pd.DataFrame(
        {
            "query": table["qseqid"],
            "subject": table["sseqid"],
            "identity": table["pident"],
            "length": table["length"],
            "nident": table["nident"],
            "gaps": table["gapopen"],
            "qs": table[["qstart", "qend"]].min(axis=1) - 1,
            "qe": table[["qstart", "qend"]].max(axis=1),
            "ss": table[["sstart", "send"]].min(axis=1) - 1,
            "se": table[["sstart", "send"]].max(axis=1),
            "minus": table["sstart"] > table["send"],
            "evalue": table["evalue"],
            "bitscore": table["bitscore"],
            "qlen": table["qlen"],
            "slen": table["slen"],
        }
    )
    return out


# ---------------------------------------------------------------------------------------------
# Databases
# ---------------------------------------------------------------------------------------------


def make_databases(cfg: DictConfig) -> dict[str, Path]:
    """BLAST databases of the union training RNAs and proteins (rebuilt if the FASTA changed).

    Returns
    -------
    dict of str to Path
        ``rnas`` and ``proteins``: database prefixes.
    """
    s = cfg.similarity
    ensure_tool(str(s.makeblastdb))
    tables = training_tables(cfg)
    out = {}
    for kind, fasta, dbtype in (
        ("rnas", tables["rna_fasta"], "nucl"),
        ("proteins", tables["protein_fasta"], "prot"),
    ):
        prefix = database_prefix(cfg, kind)
        prefix.parent.mkdir(parents=True, exist_ok=True)
        stamp = prefix.with_suffix(".source.json")
        source = {"fasta": str(fasta), "sha256": hashlib.sha256(fasta.read_bytes()).hexdigest()}
        if not (stamp.is_file() and json.loads(stamp.read_text()) == source):
            run_command(
                [str(s.makeblastdb), "-in", str(fasta), "-dbtype", dbtype, "-out", str(prefix)]
                + ["-parse_seqids"]
            )
            stamp.write_text(json.dumps(source) + "\n")
        out[kind] = prefix
    return out


# ---------------------------------------------------------------------------------------------
# Proteins
# ---------------------------------------------------------------------------------------------


def eval_proteins(cfg: DictConfig) -> pd.DataFrame:
    """The evaluation RBPs' protein sequences (``paths.rbp_fasta``) of the stage-1 RBPs.

    Returns
    -------
    pandas.DataFrame
        ``rbp``, ``gene``, ``uniprot``, ``sequence``, ``key``, ``length``, sorted by ``rbp``.

    Raises
    ------
    SimilarityError
        If a stage-1 RBP has no sequence or a label repeats.
    """
    records: dict[str, dict[str, Any]] = {}
    name = None
    with open(cfg.paths.rbp_fasta, encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                fields = line[1:].split("|")
                name = fields[0]
                if name in records:
                    raise SimilarityError(f"{name} repeats in {cfg.paths.rbp_fasta}")
                extra = dict(f.split("=", 1) for f in fields[1:] if "=" in f)
                records[name] = {
                    "rbp": name,
                    "gene": extra.get("gene", name),
                    "uniprot": extra.get("uniprot", ""),
                    "parts": [],
                }
            elif name is not None:
                records[name]["parts"].append(line)
    wanted = baseline_rbps(cfg)
    missing = [rbp for rbp in wanted if rbp not in records]
    if missing:
        raise SimilarityError(f"no protein sequence for {missing}")
    rows = []
    for rbp in wanted:
        sequence = clean_protein("".join(records[rbp]["parts"]))
        rows.append(
            {k: records[rbp][k] for k in ("rbp", "gene", "uniprot")}
            | {"sequence": sequence, "key": sequence_key(sequence), "length": len(sequence)}
        )
    return pd.DataFrame(rows)


def search_proteins(cfg: DictConfig, proteins: pd.DataFrame, database: Path) -> pd.DataFrame:
    """BLASTP of the evaluation proteins against the training proteins (all HSPs)."""
    s = cfg.similarity.protein
    ensure_tool(str(cfg.similarity.blastp))
    with tempfile.TemporaryDirectory() as tmp:
        query, result = Path(tmp) / "query.fa", Path(tmp) / "hits.tsv"
        write_fasta(query, proteins["rbp"].tolist(), proteins["sequence"].tolist())
        run_command(
            [
                str(cfg.similarity.blastp),
                "-query",
                str(query),
                "-db",
                str(database),
                "-evalue",
                str(s.evalue),
                "-max_target_seqs",
                str(int(s.max_targets)),
                "-num_threads",
                str(int(cfg.similarity.threads)),
                "-outfmt",
                "6 " + " ".join(BLAST_COLUMNS),
                "-out",
                str(result),
            ]
        )
        hits = read_blast_table(result) if result.stat().st_size else read_blast_table_empty()
    return hits


def read_blast_table_empty() -> pd.DataFrame:
    """An empty :func:`read_blast_table` frame."""
    columns = ["query", "subject", "identity", "length", "nident", "gaps", "qs", "qe", "ss"]
    columns += ["se", "minus", "evalue", "bitscore", "qlen", "slen"]
    return pd.DataFrame({c: pd.Series(dtype=float) for c in columns})


def pair_alignments(hits: pd.DataFrame) -> pd.DataFrame:
    """One row per query and subject: the best HSP (bit score) and the union coverages.

    Returns
    -------
    pandas.DataFrame
        ``query``, ``subject``, ``bitscore``, ``evalue``, ``identity`` (percent, best HSP),
        ``length`` (its alignment length), ``qcov``/``scov`` (its coverage of the query and
        subject), ``qcov_all``/``scov_all`` (union coverage of all HSPs of the pair).
    """
    if hits.empty:
        cols = ["query", "subject", "bitscore", "evalue", "identity", "length"]
        cols += ["qcov", "scov", "qcov_all", "scov_all"]
        return pd.DataFrame({c: pd.Series(dtype=float) for c in cols})
    ordered = hits.sort_values(["query", "subject", "bitscore"], ascending=[True, True, False])
    best = ordered.drop_duplicates(["query", "subject"]).copy()
    best["qcov"] = (best["qe"] - best["qs"]) / best["qlen"]
    best["scov"] = (best["se"] - best["ss"]) / best["slen"]
    unions = []
    for (q, sbj), part in ordered.groupby(["query", "subject"], sort=False):
        unions.append(
            (
                q,
                sbj,
                union_length(part["qs"].to_numpy(), part["qe"].to_numpy()) / part["qlen"].iloc[0],
                union_length(part["ss"].to_numpy(), part["se"].to_numpy()) / part["slen"].iloc[0],
            )
        )
    union = pd.DataFrame(unions, columns=["query", "subject", "qcov_all", "scov_all"])
    keep = ["query", "subject", "bitscore", "evalue", "identity", "length", "qcov", "scov"]
    return best[keep].merge(union, on=["query", "subject"]).reset_index(drop=True)


def identity_group(identity: float, exact: bool, bounds: list[float]) -> str:
    """``exact`` or the bin of ``identity`` (percent) among ``bounds`` (e.g. 30, 60, 80, 95)."""
    if exact:
        return "exact"
    edges = [0.0, *bounds, 100.0]
    for low, high in itertools.pairwise(edges):
        if identity < high or high == 100.0:
            return f"<{high:g}" if low == 0.0 else f"{low:g}-{high:g}"
    return f"{edges[-2]:g}-100"


def _base_accession(identifier: str) -> str:
    return str(identifier).split("-")[0].split(".")[0].upper()


def protein_features(
    cfg: DictConfig,
    proteins: pd.DataFrame,
    alignments: pd.DataFrame,
    pairs: pd.DataFrame,
    counts: pd.DataFrame,
    training_proteins: pd.DataFrame,
) -> pd.DataFrame:
    """Similarity of every evaluation RBP to the proteins of every training set.

    Parameters
    ----------
    cfg : DictConfig
        Config of the ``failure_analysis`` task (``similarity.protein``).
    proteins : pandas.DataFrame
        :func:`eval_proteins`.
    alignments : pandas.DataFrame
        :func:`pair_alignments` of the BLASTP hits (query: RBP, subject: training key).
    pairs, counts, training_proteins : pandas.DataFrame
        ``pairs.parquet``, ``protein_counts.parquet`` and ``proteins.parquet`` of
        :func:`src.failure_analysis.training.write_training`.

    Returns
    -------
    pandas.DataFrame
        One row per RBP and training set; see ``docs/FAILURE_ANALYSIS.md`` (stage 5).
    """
    s = cfg.similarity.protein
    coverage, familiar = float(s.coverage), float(s.familiar_identity)
    bounds = [float(v) for v in s.identity_bins]
    ids = training_proteins.set_index("key")["ids"].str.split(";")
    rows = []
    for training, members in counts.groupby("training", sort=False):
        member = members.set_index("key")
        accession_keys: dict[str, list[str]] = {}
        for key in member.index:
            for ident in ids.get(key, []):
                accession_keys.setdefault(_base_accession(ident), []).append(key)
        here = alignments[alignments["subject"].isin(member.index)]
        by_query = {q: part for q, part in here.groupby("query")}
        for protein in proteins.itertuples(index=False):
            part = by_query.get(protein.rbp, here.iloc[0:0])
            exact = protein.key in member.index
            cluster = part[(part["qcov"] >= coverage) & (part["scov"] >= coverage)]
            max_identity = 100.0 if exact else float(cluster["identity"].max() or 0.0)
            if not np.isfinite(max_identity):
                max_identity = 0.0
            best = part.sort_values("bitscore", ascending=False).head(1)
            family = set(cluster.loc[cluster["identity"] >= familiar, "subject"])
            if exact:
                family.add(protein.key)
            fam = member.loc[sorted(family)] if family else member.iloc[0:0]
            same = accession_keys.get(_base_accession(protein.uniprot), [])
            acc = member.loc[sorted(set(same))] if same else member.iloc[0:0]
            exact_row = member.loc[protein.key] if exact else None
            row = {
                "rbp": protein.rbp,
                "training": training,
                "uniprot": protein.uniprot,
                "length": protein.length,
                "exact_sequence": exact,
                "same_accession": bool(len(acc)),
                "max_identity": max_identity,
                "identity_group": identity_group(max_identity, exact, bounds),
                "familiar": exact or max_identity >= familiar,
                "n_similar_30": len(
                    set(cluster.loc[cluster["identity"] >= 30, "subject"])
                    | ({protein.key} if exact else set())
                ),
                "n_similar_familiar": len(family),
                "closest_key": best["subject"].iloc[0] if len(best) else None,
                "closest_ids": ";".join(ids.get(best["subject"].iloc[0], []))
                if len(best)
                else None,
                "closest_identity": float(best["identity"].iloc[0]) if len(best) else 0.0,
                "closest_qcov": float(best["qcov"].iloc[0]) if len(best) else 0.0,
                "closest_scov": float(best["scov"].iloc[0]) if len(best) else 0.0,
                "closest_length": int(best["length"].iloc[0]) if len(best) else 0,
                "closest_bitscore": float(best["bitscore"].iloc[0]) if len(best) else 0.0,
                "any_hit_max_identity": float(part["identity"].max()) if len(part) else 0.0,
                "exact_n_pos": int(exact_row["n_pos"]) if exact_row is not None else 0,
                "exact_n_neg": int(exact_row["n_neg"]) if exact_row is not None else 0,
                "accession_n_pos": int(acc["n_pos"].sum()),
                "accession_n_neg": int(acc["n_neg"].sum()),
                "family_n_pos": int(fam["n_pos"].sum()),
                "family_n_neg": int(fam["n_neg"].sum()),
            }
            for prefix in ("exact", "accession", "family"):
                n_pos, n_neg = row[f"{prefix}_n_pos"], row[f"{prefix}_n_neg"]
                row[f"{prefix}_pos_fraction"] = n_pos / (n_pos + n_neg) if n_pos + n_neg else np.nan
            rows.append(row)
    return pd.DataFrame(rows)


def protein_domains(cfg: DictConfig, proteins: pd.DataFrame) -> pd.DataFrame:
    """Pfam domains of the evaluation RBPs found in CORAL's own Pfam scan.

    CORAL scanned its 4,222 proteins with HMMER (``paths.coral_rbd_dir/scanned_proteins.*``);
    an evaluation RBP is annotated if its accession or exact sequence is among them, and is
    left unannotated otherwise (no Pfam library is installed to scan the rest).

    Returns
    -------
    pandas.DataFrame
        ``rbp``, ``annotated``, ``pfam`` (sorted families, ``;``-joined), ``rbd`` (those in
        CORAL's RBD list), ``n_rbd_domains`` (RBD domain hits with domain E-value below
        ``similarity.protein.domain_evalue``).
    """
    root = Path(cfg.paths.coral_rbd_dir)
    rbd = set(json.loads((root / "semiconservative_rbd2pfam.json").read_text()))
    scanned: dict[str, str] = {}
    name = None
    parts: list[str] = []
    with open(root / "scanned_proteins.fa", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    scanned[name] = clean_protein("".join(parts))
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        scanned[name] = clean_protein("".join(parts))
    by_sequence = {seq: acc for acc, seq in scanned.items()}
    threshold = float(cfg.similarity.protein.domain_evalue)
    hits: dict[str, list[tuple[str, float]]] = {}
    with open(root / "scanned_proteins.domtbl", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            f = line.split()
            hits.setdefault(f[3], []).append((f[0], float(f[12])))
    rows = []
    for protein in proteins.itertuples(index=False):
        acc = protein.uniprot if protein.uniprot in scanned else by_sequence.get(protein.sequence)
        found = [(fam, e) for fam, e in hits.get(acc, [])] if acc else []
        good = [fam for fam, e in found if e < threshold]
        rows.append(
            {
                "rbp": protein.rbp,
                "annotated": acc is not None,
                "scanned_accession": acc,
                "pfam": ";".join(sorted(set(good))),
                "rbd": ";".join(sorted(set(good) & rbd)),
                "n_rbd_domains": sum(fam in rbd for fam in good),
            }
        )
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------------------------
# Evaluation genes
# ---------------------------------------------------------------------------------------------


def clip_files(cfg: DictConfig) -> list[Path]:
    """The rbpkit files of the stage-1 RBPs (every cell line and replicate of ``data``)."""
    files = []
    for cell_line in cfg.data.cell_lines:
        folder = Path(cfg.paths.clip_dir) / f"{cfg.data.protocol}_{cell_line}"
        for rbp in baseline_rbps(cfg):
            for replicate in cfg.data.replicates:
                path = split_path(folder, rbp, int(replicate), str(cfg.data.split))
                if path.is_file():
                    files.append(path)
    return files


def parse_coordinates(text: str) -> tuple[str, int, int, str]:
    """``chrom:start:end:strand`` (0-based, half-open) as a tuple."""
    chrom, start, end, strand = str(text).split(":")
    return chrom, int(start), int(end), strand


def collect_genes(cfg: DictConfig, gene_ids: set[str]) -> tuple[pd.DataFrame, dict[str, str]]:
    """Gene rows and pre-mRNA sequences of the stage-1 genes, from the rbpkit files.

    A gene in several files must have the same coordinates and sequence length in each (its
    sequence is read from the first file).

    Returns
    -------
    genes : pandas.DataFrame
        :data:`GENE_COLUMNS` plus ``chrom``, ``start``, ``end``, ``strand``, ``length``,
        ``sha1`` (of the sequence) and ``files`` (rbpkit files holding the gene).
    sequences : dict of str to str
        Gene to upper-case sequence.

    Raises
    ------
    SimilarityError
        If a gene's coordinates or length differ between files, a sequence length does not
        match its coordinates, or a stage-1 gene is in no file.
    """
    rows: dict[str, dict[str, Any]] = {}
    sequences: dict[str, str] = {}
    seen_in: dict[str, int] = {}
    for path in clip_files(cfg):
        light = pq.read_table(path, columns=["gene_id", "full_coordinates"]).to_pandas()
        light = light.drop_duplicates("gene_id")
        light = light[light["gene_id"].isin(gene_ids)]
        for gene, coords in zip(light["gene_id"], light["full_coordinates"], strict=True):
            seen_in[gene] = seen_in.get(gene, 0) + 1
            if gene in rows and rows[gene]["full_coordinates"] != coords:
                raise SimilarityError(f"{gene}: coordinates differ between rbpkit files")
        new = light.loc[~light["gene_id"].isin(rows.keys()), "gene_id"]
        if new.empty:
            continue
        table = pq.read_table(path, columns=["seq_col", *GENE_COLUMNS]).to_pandas()
        table = table.drop_duplicates("gene_id")
        table = table[table["gene_id"].isin(set(new))]
        for record in table.to_dict("records"):
            sequence = str(record.pop("seq_col")).upper()
            chrom, start, end, strand = parse_coordinates(record["full_coordinates"])
            if end - start != len(sequence):
                raise SimilarityError(
                    f"{record['gene_id']}: sequence of {len(sequence)} nt for {end - start} nt"
                )
            record |= {
                "chrom": chrom,
                "start": start,
                "end": end,
                "strand": strand,
                "length": len(sequence),
                "sha1": hashlib.sha1(sequence.encode()).hexdigest(),
            }
            for column in ("exon_coordinates", "intron_coordinates"):
                record[column] = [list(map(int, pair)) for pair in record[column]]
            for column in ("utr3_coordinates", "utr5_coordinates"):
                record[column] = [str(v) for v in record[column]]
            rows[record["gene_id"]] = record
            sequences[record["gene_id"]] = sequence
    missing = sorted(gene_ids - rows.keys())
    if missing:
        raise SimilarityError(f"{len(missing)} stage-1 genes are in no rbpkit file: {missing[:5]}")
    genes = pd.DataFrame(list(rows.values()))
    genes["files"] = genes["gene_id"].map(seen_in).astype(np.int64)
    return genes.sort_values("gene_id").reset_index(drop=True), sequences


def read_repeats(path: str | Path, keep_unmasked: str | None) -> pd.DataFrame:
    """RepeatMasker elements of a UCSC GTF, 0-based half-open (``chrom``, ``start``, ``end``,
    ``name``), without the names matching ``keep_unmasked`` (regular expression)."""
    rows = []
    pattern = re.compile(r'gene_id "([^"]+)"')
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            f = line.split("\t")
            if len(f) < 9:
                continue
            name = pattern.search(f[8])
            rows.append((f[0], int(f[3]) - 1, int(f[4]), name.group(1) if name else ""))
    repeats = pd.DataFrame(rows, columns=["chrom", "start", "end", "name"])
    if keep_unmasked:
        repeats = repeats[~repeats["name"].str.match(keep_unmasked)]
    return repeats.sort_values(["chrom", "start"]).reset_index(drop=True)


def gene_repeats(genes: pd.DataFrame, repeats: pd.DataFrame) -> pd.DataFrame:
    """Repeats overlapping each gene, in gene coordinates (clipped, 0-based half-open).

    Returns
    -------
    pandas.DataFrame
        ``gene_id``, ``start``, ``end``, ``name``.
    """
    out = []
    by_chrom = {c: part for c, part in repeats.groupby("chrom", sort=False)}
    for chrom, part in genes.groupby("chrom", sort=False):
        rep = by_chrom.get(chrom)
        if rep is None:
            continue
        r_start, r_end = rep["start"].to_numpy(), rep["end"].to_numpy()
        names = rep["name"].to_numpy()
        longest = int((r_end - r_start).max())
        for gene in part.itertuples(index=False):
            lo = np.searchsorted(r_start, gene.start - longest, side="left")
            hi = np.searchsorted(r_start, gene.end, side="left")
            idx = np.arange(lo, hi)
            idx = idx[r_end[idx] > gene.start]
            if not len(idx):
                continue
            a = np.maximum(r_start[idx], gene.start)
            b = np.minimum(r_end[idx], gene.end)
            if gene.strand == "-":
                rel_start, rel_end = gene.end - b, gene.end - a
            else:
                rel_start, rel_end = a - gene.start, b - gene.start
            out.append(
                pd.DataFrame(
                    {
                        "gene_id": gene.gene_id,
                        "start": rel_start.astype(np.int64),
                        "end": rel_end.astype(np.int64),
                        "name": names[idx],
                    }
                )
            )
    if not out:
        return pd.DataFrame({"gene_id": [], "start": [], "end": [], "name": []})
    return pd.concat(out, ignore_index=True)


def soft_mask(sequence: str, starts: np.ndarray, ends: np.ndarray) -> str:
    """``sequence`` with ``[starts, ends)`` in lower case."""
    array = np.frombuffer(sequence.encode("ascii"), np.uint8).copy()
    mask = np.zeros(len(array) + 1, np.int64)
    np.add.at(mask, np.clip(starts, 0, len(array)), 1)
    np.add.at(mask, np.clip(ends, 0, len(array)), -1)
    inside = np.cumsum(mask)[:-1] > 0
    upper = (array >= 65) & (array <= 90)
    array[inside & upper] += 32
    return array.tobytes().decode("ascii")


def assign_chunks(lengths: np.ndarray, n_chunks: int) -> np.ndarray:
    """Chunk of every item, longest first to the lightest chunk (balanced total length)."""
    chunk = np.zeros(len(lengths), np.int64)
    totals = np.zeros(n_chunks, np.int64)
    for i in np.argsort(-np.asarray(lengths), kind="stable"):
        k = int(np.argmin(totals))
        chunk[i] = k
        totals[k] += lengths[i]
    return chunk


def gene_tables(cfg: DictConfig) -> dict[str, Path]:
    """Paths of :func:`prepare_genes`' outputs."""
    out = similarity_dir(cfg) / "genes"
    return {
        "genes": out / "genes.parquet",
        "repeats": out / "repeats.parquet",
        "manifest": out / "manifest.json",
        "chunks": work_dir(cfg) / "genes",
    }


def chunk_fasta(cfg: DictConfig, index: int) -> Path:
    """Masked FASTA of one chunk of the evaluation genes."""
    return gene_tables(cfg)["chunks"] / f"chunk_{index:03d}.fa"


def prepare_genes(cfg: DictConfig, overwrite: bool = False) -> dict[str, Path]:
    """The evaluation genes, their repeats and the masked FASTA chunks of the RNA search.

    Writes ``genes/genes.parquet`` (one row per stage-1 gene: coordinates, length, sequence
    SHA-1, structure columns of rbpkit, repeat-masked fraction, chunk), ``genes/repeats.parquet``
    (repeats in gene coordinates) and ``similarity.rna.chunks`` FASTA files (repeats in lower
    case) under :func:`work_dir`. Skipped if the manifest matches, unless ``overwrite``.
    """
    s = cfg.similarity
    tables = gene_tables(cfg)
    n_chunks = int(s.rna.chunks)
    settings = {
        "sites": str(unify_tables(cfg)["sites"]),
        "sites_mtime": unify_tables(cfg)["sites"].stat().st_mtime,
        "rmsk": str(cfg.paths.rmsk_gtf),
        "keep_unmasked": s.rna.keep_unmasked,
        "chunks": n_chunks,
    }
    if tables["manifest"].is_file() and not overwrite:
        old = json.loads(tables["manifest"].read_text())
        done = all(chunk_fasta(cfg, k).is_file() for k in range(n_chunks))
        if old.get("settings") == settings and done:
            return tables
    sites = pd.read_parquet(unify_tables(cfg)["sites"], columns=["gene_id"])
    gene_ids = set(sites["gene_id"].astype(str).unique())
    genes, sequences = collect_genes(cfg, gene_ids)
    repeats = gene_repeats(genes, read_repeats(cfg.paths.rmsk_gtf, s.rna.keep_unmasked))
    genes["chunk"] = assign_chunks(genes["length"].to_numpy(), n_chunks)
    by_gene = {g: part for g, part in repeats.groupby("gene_id", sort=False)}
    masked_fraction = []
    tables["chunks"].mkdir(parents=True, exist_ok=True)
    with ExitStack() as stack:
        handles = [
            stack.enter_context(open(chunk_fasta(cfg, k), "w", encoding="ascii"))
            for k in range(n_chunks)
        ]
        for gene in genes.itertuples(index=False):
            part = by_gene.get(gene.gene_id)
            starts = part["start"].to_numpy() if part is not None else np.zeros(0, np.int64)
            ends = part["end"].to_numpy() if part is not None else np.zeros(0, np.int64)
            masked_fraction.append(union_length(starts, ends) / gene.length)
            sequence = soft_mask(sequences[gene.gene_id], starts, ends)
            handle = handles[gene.chunk]
            handle.write(f">{gene.gene_id}\n")
            handle.writelines(
                sequence[start : start + 80] + "\n" for start in range(0, len(sequence), 80)
            )
    genes["repeat_fraction"] = masked_fraction
    tables["genes"].parent.mkdir(parents=True, exist_ok=True)
    genes.to_parquet(tables["genes"], index=False)
    repeats.to_parquet(tables["repeats"], index=False)
    manifest = {
        "settings": settings,
        "genes": len(genes),
        "total_nt": int(genes["length"].sum()),
        "masked_nt": int((genes["repeat_fraction"] * genes["length"]).sum()),
        "chunk_nt": genes.groupby("chunk")["length"].sum().astype(int).tolist(),
    }
    tables["manifest"].write_text(json.dumps(manifest, indent=2) + "\n")
    return tables


# ---------------------------------------------------------------------------------------------
# RNA search
# ---------------------------------------------------------------------------------------------


def rna_hits_file(cfg: DictConfig, index: int) -> Path:
    """Alignments of one gene chunk (``similarity/rna_hits/chunk_<index>.parquet``)."""
    return similarity_dir(cfg) / "rna_hits" / f"chunk_{index:03d}.parquet"


def blastn_command(cfg: DictConfig, query: Path, database: Path, out: Path) -> list[str]:
    """The BLASTN command of the RNA search (``similarity.rna``)."""
    s = cfg.similarity
    return [
        str(s.blastn),
        "-task",
        str(s.rna.task),
        "-query",
        str(query),
        "-db",
        str(database),
        "-strand",
        str(s.rna.strand),
        "-lcase_masking",
        "-dust",
        "yes",
        "-evalue",
        str(s.rna.evalue),
        "-max_target_seqs",
        str(int(s.rna.max_targets)),
        "-num_threads",
        str(int(s.threads)),
        "-outfmt",
        "6 " + " ".join(BLAST_COLUMNS),
        "-out",
        str(out),
    ]


def search_rna_chunk(cfg: DictConfig, index: int, overwrite: bool = False) -> Path:
    """BLASTN of one chunk of masked evaluation genes against the training RNAs.

    Writes :func:`rna_hits_file` (every HSP, :func:`read_blast_table` columns) and a sidecar
    ``.json`` with the command settings; skipped if they match, unless ``overwrite``.
    """
    out = rna_hits_file(cfg, index)
    query = chunk_fasta(cfg, index)
    database = database_prefix(cfg, "rnas")
    settings = {
        "command": blastn_command(cfg, Path("QUERY"), database, Path("OUT"))[1:],
        "query_bytes": query.stat().st_size,
        "database": json.loads(database.with_suffix(".source.json").read_text()),
    }
    settings["command"] = [c for c in settings["command"] if c != str(int(cfg.similarity.threads))]
    sidecar = out.with_suffix(".json")
    if (
        out.is_file()
        and sidecar.is_file()
        and not overwrite
        and json.loads(sidecar.read_text()).get("settings") == settings
    ):
        return out
    out.parent.mkdir(parents=True, exist_ok=True)
    ensure_tool(str(cfg.similarity.blastn))
    with tempfile.TemporaryDirectory() as tmp:
        result = Path(tmp) / "hits.tsv"
        run_command(blastn_command(cfg, query, database, result))
        hits = read_blast_table(result) if result.stat().st_size else read_blast_table_empty()
    capped = hits.groupby("query")["subject"].nunique()
    capped = int((capped >= int(cfg.similarity.rna.max_targets)).sum())
    hits.to_parquet(out, index=False)
    sidecar.write_text(
        json.dumps({"settings": settings, "hsps": len(hits), "capped_genes": capped}) + "\n"
    )
    return out


def prepare_training(cfg: DictConfig, overwrite: bool = False) -> dict[str, Path]:
    """Training tables (:func:`src.failure_analysis.training.write_training`) and databases."""
    from src.failure_analysis.training import write_training

    tables = write_training(cfg, overwrite=overwrite)
    tables |= {f"db_{k}": v for k, v in make_databases(cfg).items()}
    return tables


def protein_step(cfg: DictConfig) -> dict[str, Path]:
    """Protein search and features; writes ``similarity/proteins/*.parquet``."""
    tables = training_tables(cfg)
    out = similarity_dir(cfg) / "proteins"
    out.mkdir(parents=True, exist_ok=True)
    proteins = eval_proteins(cfg)
    hits = search_proteins(cfg, proteins, database_prefix(cfg, "proteins"))
    alignments = pair_alignments(hits)
    features = protein_features(
        cfg,
        proteins,
        alignments,
        pd.read_parquet(tables["pairs"]),
        pd.read_parquet(tables["protein_counts"]),
        pd.read_parquet(tables["proteins"]),
    )
    domains = protein_domains(cfg, proteins)
    paths = {
        "eval_proteins": out / "eval_proteins.parquet",
        "hits": out / "hits.parquet",
        "alignments": out / "alignments.parquet",
        "features": out / "features.parquet",
        "domains": out / "domains.parquet",
    }
    proteins.to_parquet(paths["eval_proteins"], index=False)
    hits.to_parquet(paths["hits"], index=False)
    alignments.to_parquet(paths["alignments"], index=False)
    features.to_parquet(paths["features"], index=False)
    domains.to_parquet(paths["domains"], index=False)
    return paths


def ensure_tool(name: str) -> None:
    """Raise :class:`SimilarityError` if the executable ``name`` is not on the PATH."""
    if shutil.which(name) is None:
        raise SimilarityError(f"{name} not found: load BLAST+ first (scripts/slurm/*similarity*)")


def settings_summary(cfg: DictConfig) -> dict[str, Any]:
    """The ``similarity`` settings, resolved, for manifests."""
    return OmegaConf.to_container(cfg.similarity, resolve=True)  # type: ignore[return-value]


# ---------------------------------------------------------------------------------------------
# Steps
# ---------------------------------------------------------------------------------------------


def similarity(cfg: DictConfig) -> Path:
    """Run ``similarity.step`` (``prepare``, ``search``, ``sites`` or ``combine``).

    Parameters
    ----------
    cfg : DictConfig
        Config of the ``failure_analysis`` task.

    Returns
    -------
    Path
        The folder or file written.

    Raises
    ------
    ValueError
        If the step is unknown.
    IndexError
        If ``chunk_index`` or ``rbp_index`` is out of range.
    """
    s = cfg.similarity
    step, overwrite = str(s.step), bool(s.overwrite)
    if step == "prepare":
        prepare_training(cfg, overwrite)
        protein_step(cfg)
        prepare_genes(cfg, overwrite)
        return similarity_dir(cfg)
    if step == "search":
        n_chunks = int(s.rna.chunks)
        if s.chunk_index is not None:
            if not 0 <= int(s.chunk_index) < n_chunks:
                raise IndexError(f"similarity.chunk_index={s.chunk_index}: {n_chunks} chunks")
            return search_rna_chunk(cfg, int(s.chunk_index), overwrite)
        for index in range(n_chunks):
            search_rna_chunk(cfg, index, overwrite)
        return similarity_dir(cfg) / "rna_hits"
    if step == "sites":
        from src.failure_analysis.similarity_sites import similarity_sites

        return similarity_sites(cfg)
    if step == "combine":
        from src.failure_analysis.similarity_combine import combine_similarity

        return combine_similarity(cfg)
    raise ValueError(f"similarity.step={step}: use prepare, search, sites or combine")
