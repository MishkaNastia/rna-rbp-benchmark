"""Per-residue ProtT5-XL-UniRef50 embeddings of the RBP proteins, in MuSIC's format.

Run from the repository root (GPU; ``conf/embedding/prott5.yaml`` is not in the defaults
list, hence the leading ``+``)::

    python -m src.embedding.prott5 +embedding=prott5
    python -m src.embedding.prott5 +embedding=prott5 device=cpu --cfg job

Reproduces ``RBP_embedding.py`` of MuSIC (github.com/GALE1228/MuSIC_pretrain): each RBP
becomes an ``(L_P, 1024)`` float32 matrix, one row per residue, written as one ``.npz`` per
protein next to the ``p_id``/``protein`` table MuSIC reads. The protein list comes from
``paths.protein_data_dir`` and is used as is: the run stops if the FASTA and the metadata
disagree, so the set stays the one the ESM-2 and CORAL embeddings were built on.

``torch`` and ``transformers`` are imported inside :func:`embed_proteins`, so this module
stays importable (and testable) on a machine without them.
"""

from __future__ import annotations

import csv
import json
import logging
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:  # pragma: no cover - typing only
    from omegaconf import DictConfig

log = logging.getLogger(__name__)

#: Amino acids ProtT5 does not model, mapped to X as in MuSIC and the ProtTrans examples.
RARE_AMINO_ACIDS = re.compile(r"[UZOB]")


def read_fasta(path: Path) -> dict[str, str]:
    """Read a protein FASTA into a mapping of RBP label to sequence.

    The label is the part of the header before the first ``|``, so
    ``>AARS|gene=AARS1|uniprot=P49588`` yields the key ``AARS``.

    Parameters
    ----------
    path : Path
        FASTA file to read.

    Returns
    -------
    dict[str, str]
        One upper-case sequence per label, in file order.

    Raises
    ------
    ValueError
        If the file holds no record, or a label appears twice.
    """
    sequences: dict[str, list[str]] = {}
    label: str | None = None
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            label = line[1:].split("|")[0]
            if label in sequences:
                raise ValueError(f"Duplicate label {label!r} in {path}")
            sequences[label] = []
        elif label is None:
            raise ValueError(f"Sequence before the first header in {path}")
        else:
            sequences[label].append(line.upper())
    if not sequences:
        raise ValueError(f"No FASTA record in {path}")
    return {label: "".join(parts) for label, parts in sequences.items()}


def load_protein_list(metadata_path: Path, fasta_path: Path) -> list[dict[str, str]]:
    """Pair every protein of the metadata file with its sequence.

    The metadata file is the reference list: the result holds exactly its rows, in its
    order. The FASTA is only there to supply sequences, so a disagreement between the two
    is an error rather than a silently shorter run.

    Parameters
    ----------
    metadata_path : Path
        CSV with at least the columns ``rbp_label`` and ``sequence_length``.
    fasta_path : Path
        FASTA whose labels match ``rbp_label``.

    Returns
    -------
    list[dict[str, str]]
        The metadata rows, each with an extra ``sequence`` key.

    Raises
    ------
    ValueError
        If the two files list different proteins, or a sequence length disagrees.
    """
    with metadata_path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        raise ValueError(f"No protein in {metadata_path}")

    sequences = read_fasta(fasta_path)
    labels = {row["rbp_label"] for row in rows}
    if labels != set(sequences):
        raise ValueError(
            f"{metadata_path.name} and {fasta_path.name} list different proteins: "
            f"only in metadata {sorted(labels - set(sequences))}, "
            f"only in FASTA {sorted(set(sequences) - labels)}"
        )

    proteins = []
    for row in rows:
        sequence = sequences[row["rbp_label"]]
        expected = row.get("sequence_length")
        if expected and int(expected) != len(sequence):
            raise ValueError(
                f"{row['rbp_label']}: metadata says {expected} residues, FASTA has {len(sequence)}"
            )
        proteins.append({**row, "sequence": sequence})
    return proteins


def write_music_table(proteins: list[dict[str, str]], path: Path, species_prefix: str) -> None:
    """Write the ``p_id``/``protein`` TSV that MuSIC reads.

    Parameters
    ----------
    proteins : list[dict[str, str]]
        Rows from :func:`load_protein_list`.
    path : Path
        TSV file to write.
    species_prefix : str
        Prefix of ``p_id``, e.g. ``HUMAN`` for ``HUMAN_FUS``.
    """
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["p_id", "protein"])
        for row in proteins:
            writer.writerow([f"{species_prefix}_{row['rbp_label']}", row["sequence"]])


def embed_proteins(cfg: DictConfig) -> Path:
    """Embed every RBP of the configured list and save one ``.npz`` per protein.

    Parameters
    ----------
    cfg : DictConfig
        Full run config. Reads the ``embedding`` group: ``fasta``, ``metadata``,
        ``model_dir``, ``output_dir``, ``device``, ``dim``, ``species_prefix``, ``resume``.

    Returns
    -------
    Path
        Directory holding the ``.npz`` files.

    Raises
    ------
    ValueError
        If a protein's embedding does not have shape ``(len(sequence), cfg.embedding.dim)``.
    """
    import numpy as np
    import torch
    from transformers import T5EncoderModel, T5Tokenizer

    emb_cfg = cfg.embedding
    proteins = load_protein_list(Path(emb_cfg.metadata), Path(emb_cfg.fasta))

    output_dir = Path(emb_cfg.output_dir)
    npz_dir = output_dir / "embeddings"
    npz_dir.mkdir(parents=True, exist_ok=True)
    write_music_table(proteins, output_dir / "rbp_sequences.tsv", emb_cfg.species_prefix)

    device = torch.device(emb_cfg.device)
    log.info("Loading %s on %s", emb_cfg.model_dir, device)
    tokenizer = T5Tokenizer.from_pretrained(
        str(emb_cfg.model_dir), do_lower_case=False, legacy=False
    )
    model = T5EncoderModel.from_pretrained(str(emb_cfg.model_dir)).to(device).eval()

    rows = []
    for index, protein in enumerate(proteins, start=1):
        p_id = f"{emb_cfg.species_prefix}_{protein['rbp_label']}"
        npz_path = npz_dir / f"{p_id}_protein_features.npz"
        if emb_cfg.resume and npz_path.exists():
            log.info("[%d/%d] %s already embedded", index, len(proteins), p_id)
        else:
            spaced = " ".join(RARE_AMINO_ACIDS.sub("X", protein["sequence"]))
            # MuSIC calls tokenizer.batch_encode_plus, removed in transformers 5; __call__
            # is its documented replacement and gives the same ids on 4.x and 5.x.
            encoded = tokenizer(
                [spaced], add_special_tokens=True, padding="longest", return_tensors="pt"
            )
            input_ids = encoded["input_ids"].to(device)
            attention_mask = encoded["attention_mask"].to(device)
            with torch.no_grad():
                hidden = model(input_ids=input_ids, attention_mask=attention_mask).last_hidden_state
            n_tokens = int(attention_mask[0].sum())
            embedding = hidden[0, : n_tokens - 1].float().cpu().numpy()  # drop the </s> token
            expected = (len(protein["sequence"]), int(emb_cfg.dim))
            if embedding.shape != expected:
                raise ValueError(f"{p_id}: got shape {embedding.shape}, expected {expected}")
            np.savez(npz_path, **{p_id: embedding})
            log.info("[%d/%d] %s %s", index, len(proteins), p_id, embedding.shape)
        rows.append(
            {
                **{k: v for k, v in protein.items() if k != "sequence"},
                "p_id": p_id,
                "embedding_file": npz_path.name,
            }
        )

    with (output_dir / "embedding_metadata.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    run = {
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "model": str(emb_cfg.model_dir),
        "method": "MuSIC RBP_embedding.py: per-residue, float32, </s> dropped",
        "device": str(device),
        "n_proteins": len(proteins),
        "embedding_dimension": int(emb_cfg.dim),
        "fasta": str(emb_cfg.fasta),
        "metadata": str(emb_cfg.metadata),
    }
    (output_dir / "run.json").write_text(json.dumps(run, indent=2) + "\n", encoding="utf-8")
    log.info("Wrote %d embeddings to %s", len(proteins), npz_dir)
    return npz_dir


def main() -> None:
    """Hydra entry point: ``python -m src.embedding.prott5 +embedding=prott5 [overrides]``."""
    import hydra

    from src.config import CONF_DIR

    @hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="config")
    def run(cfg: DictConfig) -> None:
        if "embedding" not in cfg:
            raise SystemExit("No embedding group: run with '+embedding=prott5'.")
        embed_proteins(cfg)

    run()


if __name__ == "__main__":
    main()
