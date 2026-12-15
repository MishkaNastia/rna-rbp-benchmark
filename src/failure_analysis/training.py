"""CORAL's supervised training sets, one per checkpoint (stages 5 and 7.1 of the failure analysis).

Each arm's checkpoint was trained on the pairs of one fold: ``unify.arms.<arm>.training`` names
the split, the fold and the files under ``paths.models.coral.datasets/<split>/fold_<fold>/``.
Arms that share a training set share its search results. :func:`write_training` reads every
set once and writes, under ``<paths.failure_analysis_dir>/similarity/training/``:

- ``pairs.parquet``: one row per training pair and set (``training``, ``file``, ``rna_id``,
  ``protein_id``, ``label``, ``rna_key``, ``protein_key``).
- ``rnas.parquet`` and ``proteins.parquet``: one row per distinct sequence of any set (``key``,
  ``sequence``, ``length``, the identifiers it carries and, for RNAs, the ``source`` read from
  the identifier).
- ``rna_counts.parquet`` and ``protein_counts.parquet``: per set and sequence, its pairs,
  positives, negatives and distinct partners.
- ``rnas.fa`` and ``proteins.fa``: the union of the sets, named by key: one database serves
  every set, and hits are kept per set by membership.
- ``manifest.json``: the sets, their arms, the SHA-256 of every CSV and the counts.

A sequence's key is the first 16 hex digits of the SHA-1 of its cleaned sequence (RNA:
upper case, U as T, other letters as N; protein: upper case, no ``*`` or white space), so
identical sequences under different identifiers are one sequence.
"""

from __future__ import annotations

import hashlib
import json
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from omegaconf import DictConfig

#: Columns of CORAL's fold CSVs.
CSV_COLUMNS = ("RNA_id", "Protein_id", "labels", "RNA_seqs", "Prot_seqs")
#: Source of a training RNA, from the start of its identifier (first match wins).
RNA_SOURCES = (
    ("human transcript", r"^ENST\d"),
    ("mouse transcript", r"^ENSMUST\d"),
    ("rat transcript", r"^ENSRNOT\d"),
    ("chicken transcript", r"^ENSGALT\d"),
    ("fly transcript", r"^FBtr\d"),  # matched ignoring case (FBTR in the fold CSVs)
    ("mature miRNA", r"^MIMAT\d"),
    ("miRNA precursor", r"^MI\d"),
    ("structure chain", r"^\d[0-9A-Za-z]{3}[-_]"),
)


class TrainingError(RuntimeError):
    """A training set is missing, malformed or ambiguous."""


@dataclass
class TrainingSet:
    """One supervised training set: the pairs of the listed files of one fold.

    Attributes
    ----------
    name : str
        ``fold<fold>_<file stems>``, e.g. ``fold256_train``.
    split, fold : str, int
        CORAL split folder and fold seed.
    files : list of Path
        The CSVs read.
    arms : list of str
        Arms whose checkpoint was trained on this set.
    """

    name: str
    split: str
    fold: int
    files: list[Path]
    arms: list[str] = field(default_factory=list)


def training_sets(cfg: DictConfig) -> dict[str, TrainingSet]:
    """The distinct training sets of the arms, by name, in arm order.

    Parameters
    ----------
    cfg : DictConfig
        Config of the ``failure_analysis`` task.

    Returns
    -------
    dict of str to TrainingSet

    Raises
    ------
    TrainingError
        If an arm has no ``training`` block or two different sets get one name.
    """
    root = Path(cfg.paths.models.coral.datasets)
    sets: dict[str, TrainingSet] = {}
    for arm, spec in cfg.unify.arms.items():
        training = spec.get("training")
        if training is None:
            raise TrainingError(f"arm {arm} has no training block")
        split, fold = str(training.split), int(training.fold)
        files = [root / split / f"fold_{fold}" / str(f) for f in training.files]
        name = f"fold{fold}_" + "_".join(Path(str(f)).stem for f in training.files)
        if name in sets:
            if sets[name].split != split or sets[name].files != files:
                raise TrainingError(f"two training sets are both named {name}")
        else:
            sets[name] = TrainingSet(name=name, split=split, fold=fold, files=files)
        sets[name].arms.append(str(arm))
    return sets


def arm_training(cfg: DictConfig) -> dict[str, str]:
    """Training set name of every arm."""
    return {arm: ts.name for ts in training_sets(cfg).values() for arm in ts.arms}


def clean_rna(sequence: str) -> str:
    """Upper case, U as T, every letter other than A, C, G, T as N, white space removed."""
    s = re.sub(r"\s+", "", str(sequence)).upper().replace("U", "T")
    return re.sub(r"[^ACGT]", "N", s)


def clean_protein(sequence: str) -> str:
    """Upper case, without white space and stop symbols (``*``)."""
    return re.sub(r"[\s*]+", "", str(sequence)).upper()


def sequence_key(sequence: str) -> str:
    """First 16 hex digits of the SHA-1 of a cleaned sequence."""
    return hashlib.sha1(sequence.encode("ascii")).hexdigest()[:16]


def rna_source(identifier: str) -> str:
    """Kind of a training RNA, read from its identifier (:data:`RNA_SOURCES`; else ``other``)."""
    for name, pattern in RNA_SOURCES:
        if re.match(pattern, str(identifier), re.IGNORECASE):
            return name
    return "other"


def file_sha256(path: str | Path) -> str:
    """SHA-256 of a file."""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def read_training_set(ts: TrainingSet) -> pd.DataFrame:
    """The pairs of one training set, with cleaned sequences and their keys.

    Parameters
    ----------
    ts : TrainingSet

    Returns
    -------
    pandas.DataFrame
        ``training``, ``file``, ``rna_id``, ``protein_id``, ``label`` (0/1), ``rna_sequence``,
        ``protein_sequence``, ``rna_key``, ``protein_key``.

    Raises
    ------
    TrainingError
        If a file is missing, lacks a column, has a label other than 0/1 or an empty sequence.
    """
    parts = []
    for path in ts.files:
        if not path.is_file():
            raise TrainingError(f"{ts.name}: {path} not found")
        table = pd.read_csv(path, dtype={"RNA_id": str, "Protein_id": str})
        missing = [c for c in CSV_COLUMNS if c not in table.columns]
        if missing:
            raise TrainingError(f"{path}: missing columns {missing}")
        labels = pd.to_numeric(table["labels"], errors="coerce")
        if not labels.isin([0, 1]).all():
            raise TrainingError(f"{path}: labels other than 0 and 1")
        rna = table["RNA_seqs"].map(clean_rna)
        protein = table["Prot_seqs"].map(clean_protein)
        if (rna.str.len() == 0).any() or (protein.str.len() == 0).any():
            raise TrainingError(f"{path}: an empty sequence")
        parts.append(
            pd.DataFrame(
                {
                    "training": ts.name,
                    "file": path.name,
                    "rna_id": table["RNA_id"].astype(str),
                    "protein_id": table["Protein_id"].astype(str),
                    "label": labels.astype(np.int8),
                    "rna_sequence": rna,
                    "protein_sequence": protein,
                }
            )
        )
    pairs = pd.concat(parts, ignore_index=True)
    pairs["rna_key"] = pairs["rna_sequence"].map(sequence_key)
    pairs["protein_key"] = pairs["protein_sequence"].map(sequence_key)
    return pairs


def sequence_table(pairs: pd.DataFrame, kind: str) -> pd.DataFrame:
    """One row per distinct sequence of ``kind`` (``rna`` or ``protein``) in ``pairs``.

    Returns
    -------
    pandas.DataFrame
        ``key``, ``sequence``, ``length``, ``ids`` (sorted distinct identifiers, joined by
        ``;``), ``n_ids`` and, for RNAs, ``source`` (of the first identifier in sort order,
        :func:`rna_source`).

    Raises
    ------
    TrainingError
        If two different sequences share a key.
    """
    seq, key, ident = f"{kind}_sequence", f"{kind}_key", f"{kind}_id"
    distinct = pairs[[key, seq]].drop_duplicates()
    if distinct[key].duplicated().any():
        raise TrainingError(f"two {kind} sequences share a key")
    ids = pairs.groupby(key)[ident].agg(lambda v: sorted(set(v)))
    out = distinct.rename(columns={key: "key", seq: "sequence"}).set_index("key")
    out["length"] = out["sequence"].str.len()
    out["ids"] = ids.map(";".join)
    out["n_ids"] = ids.map(len)
    if kind == "rna":
        out["source"] = ids.map(lambda v: rna_source(v[0]))
    return out.reset_index().sort_values("key").reset_index(drop=True)


def component_counts(pairs: pd.DataFrame, kind: str) -> pd.DataFrame:
    """Per training set and sequence of ``kind``: its pairs, positives, negatives and partners.

    Returns
    -------
    pandas.DataFrame
        ``training``, ``key``, ``n_pairs``, ``n_pos``, ``n_neg``, ``pos_fraction``,
        ``n_partners`` (distinct partner sequences), ``n_pos_partners``, ``n_neg_partners``.
    """
    key = f"{kind}_key"
    partner = "protein_key" if kind == "rna" else "rna_key"
    grouped = pairs.groupby(["training", key])
    out = grouped.agg(
        n_pairs=("label", "size"),
        n_pos=("label", "sum"),
        n_partners=(partner, "nunique"),
    ).reset_index()
    out["n_pos"] = out["n_pos"].astype(np.int64)
    out["n_neg"] = out["n_pairs"] - out["n_pos"]
    out["pos_fraction"] = out["n_pos"] / out["n_pairs"]
    for label, name in ((1, "n_pos_partners"), (0, "n_neg_partners")):
        sub = pairs[pairs["label"] == label].groupby(["training", key])[partner].nunique()
        out[name] = (
            out.set_index(["training", key]).index.map(sub).fillna(0).astype(np.int64).to_numpy()
        )
    return out.rename(columns={key: "key"})


def write_fasta(path: Path, names: list[str], sequences: list[str], width: int = 80) -> None:
    """Write sequences as FASTA, wrapped at ``width`` letters."""
    with open(path, "w", encoding="ascii") as handle:
        for name, sequence in zip(names, sequences, strict=True):
            handle.write(f">{name}\n")
            handle.writelines(
                sequence[start : start + width] + "\n" for start in range(0, len(sequence), width)
            )


def training_dir(cfg: DictConfig) -> Path:
    """``<paths.failure_analysis_dir>/similarity/training``."""
    return Path(cfg.paths.failure_analysis_dir) / "similarity" / "training"


def training_tables(cfg: DictConfig) -> dict[str, Path]:
    """Paths of the files :func:`write_training` writes."""
    out = training_dir(cfg)
    names = ("pairs", "rnas", "proteins", "rna_counts", "protein_counts")
    tables = {name: out / f"{name}.parquet" for name in names}
    tables |= {"rna_fasta": out / "rnas.fa", "protein_fasta": out / "proteins.fa"}
    tables["manifest"] = out / "manifest.json"
    return tables


def write_training(cfg: DictConfig, overwrite: bool = False) -> dict[str, Path]:
    """Read every training set and write the tables and FASTA files (module docstring).

    Skipped if the manifest lists the same sets, CSV checksums and :data:`RNA_SOURCES`, unless
    ``overwrite``.

    Parameters
    ----------
    cfg : DictConfig
        Config of the ``failure_analysis`` task.
    overwrite : bool
        Rewrite even if the manifest matches.

    Returns
    -------
    dict of str to Path
        :func:`training_tables`.
    """
    tables = training_tables(cfg)
    sets = training_sets(cfg)
    checksums = {ts.name: {str(p): file_sha256(p) for p in ts.files} for ts in sets.values()}
    if tables["manifest"].is_file() and not overwrite:
        old = json.loads(tables["manifest"].read_text())
        if (
            old.get("checksums") == checksums
            and old.get("rna_sources") == [list(s) for s in RNA_SOURCES]
            and all(p.is_file() for p in tables.values())
        ):
            return tables
    tables["pairs"].parent.mkdir(parents=True, exist_ok=True)
    pairs = pd.concat([read_training_set(ts) for ts in sets.values()], ignore_index=True)
    rnas = sequence_table(pairs, "rna")
    proteins = sequence_table(pairs, "protein")
    pairs.drop(columns=["rna_sequence", "protein_sequence"]).to_parquet(
        tables["pairs"], index=False
    )
    rnas.to_parquet(tables["rnas"], index=False)
    proteins.to_parquet(tables["proteins"], index=False)
    component_counts(pairs, "rna").to_parquet(tables["rna_counts"], index=False)
    component_counts(pairs, "protein").to_parquet(tables["protein_counts"], index=False)
    write_fasta(tables["rna_fasta"], rnas["key"].tolist(), rnas["sequence"].tolist())
    write_fasta(tables["protein_fasta"], proteins["key"].tolist(), proteins["sequence"].tolist())
    counts: dict[str, Any] = {}
    for name, part in pairs.groupby("training", sort=False):
        counts[str(name)] = {
            "pairs": len(part),
            "positives": int(part["label"].sum()),
            "negatives": int((part["label"] == 0).sum()),
            "rnas": int(part["rna_key"].nunique()),
            "proteins": int(part["protein_key"].nunique()),
            "rna_ids": int(part["rna_id"].nunique()),
            "protein_ids": int(part["protein_id"].nunique()),
        }
    manifest = {
        "sets": {
            ts.name: {
                "split": ts.split,
                "fold": ts.fold,
                "files": [str(p) for p in ts.files],
                "arms": ts.arms,
            }
            for ts in sets.values()
        },
        "checksums": checksums,
        "rna_sources": [list(s) for s in RNA_SOURCES],
        "counts": counts,
        "union": {"rnas": len(rnas), "proteins": len(proteins)},
    }
    tables["manifest"].write_text(json.dumps(manifest, indent=2) + "\n")
    return tables
