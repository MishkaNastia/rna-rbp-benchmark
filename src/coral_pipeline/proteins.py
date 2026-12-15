"""Saved protein encoder states for CORAL inference.

The states file (``paths.coral_protein_states``) was written by a collaborator's
``cache_protein_embeddings.py``: for each RBP the output of CORAL's
fine-tuned ESM-2 encoder, not projected, with the token IDs it was computed from.

Origin of the code below:

- FASTA reading: CORAL's ``read_fasta`` (``coral/data.py:67``), reused.
- Checks and tokenizer call: the collaborator's ``predict_window_attention_profiles.py`` (lines 194-219),
  where they are inline in ``main``.
- Sequence hash check and the function itself: ours.
- ``save_protein_states``: ``main`` of the ``cache_finetuned_protein_embeddings.py`` that
  the collaborator added to his CORAL copy (not in upstream), writing the same file layout. Ours: the
  values come from ``cfg``, the model from :func:`src.coral_pipeline.loading.load_model`, and
  an existing output file is never overwritten.
"""

from __future__ import annotations

import hashlib
import json
import logging
import random
from pathlib import Path
from typing import TYPE_CHECKING

import torch
from coral.data import read_fasta
from transformers import AutoTokenizer

from src.coral_pipeline.loading import load_model
from src.proteins.registry import read_fasta as read_fasta_records

if TYPE_CHECKING:
    from omegaconf import DictConfig
    from transformers import PreTrainedTokenizerBase

log = logging.getLogger(__name__)

STATE_DIMENSIONS = 2  # [tokens, hidden]
SCHEMA_VERSION = 1
# ESM-2's tokenizer has these non-canonical amino-acid tokens; X is an unknown residue.
PROTEIN_ALPHABET = frozenset("ACDEFGHIKLMNPQRSTVWYXBZUO")


def load_protein_states(
    cache_path: str | Path,
    fasta_path: str | Path,
    rbp: str,
    protein_tokenizer: PreTrainedTokenizerBase,
) -> dict[str, torch.Tensor]:
    """Saved encoder states of one RBP, checked against its FASTA sequence.

    Parameters
    ----------
    cache_path
        States file with ``{"embeddings": {rbp: {"last_hidden_state", "input_ids", ...}}}``.
    fasta_path
        Protein FASTA; the record name is the header up to the first ``|``.
    rbp
        RBP name, as in the FASTA and in the states file.
    protein_tokenizer
        Tokenizer of CORAL's protein encoder (ESM-2).

    Returns
    -------
    dict[str, torch.Tensor]
        On the CPU, for ``P`` protein tokens including ``<cls>`` and ``<eos>``:
        ``last_hidden_state`` ``[P, 640]`` (not projected), ``input_ids`` ``[P]``,
        ``attention_mask`` ``[P]`` and ``special_tokens_mask`` ``[P]``.

    Raises
    ------
    ValueError
        If the RBP is missing from the FASTA or the states file, or if the saved states were
        not computed from the FASTA sequence.
    """
    proteins = read_fasta(str(fasta_path))
    proteins = dict(zip(proteins["seq id"], proteins["sequence"], strict=True))
    if rbp not in proteins:
        raise ValueError(f"{rbp} is absent from {fasta_path}")
    entries = torch.load(cache_path, map_location="cpu", weights_only=True)["embeddings"]
    if rbp not in entries:
        raise ValueError(f"{rbp} is absent from the protein states in {cache_path}")
    cached = entries[rbp]
    protein_state = cached["last_hidden_state"]
    if protein_state.ndim != STATE_DIMENSIONS:
        raise ValueError(f"saved protein states of {rbp} must have shape [tokens, hidden]")

    if hashlib.sha256(proteins[rbp].encode()).hexdigest() != cached["sequence_sha256"]:  # ours
        raise ValueError(f"the saved states of {rbp} were computed from another sequence")
    encoded = protein_tokenizer(proteins[rbp], return_tensors="pt", return_special_tokens_mask=True)
    if not torch.equal(cached["input_ids"], encoded["input_ids"][0]):
        raise ValueError(f"saved protein token IDs of {rbp} do not match {fasta_path}")

    return {
        "last_hidden_state": protein_state,
        "input_ids": encoded["input_ids"][0],
        "attention_mask": encoded["attention_mask"][0],
        "special_tokens_mask": encoded["special_tokens_mask"][0],
    }


def save_protein_states(cfg: DictConfig) -> Path:
    """Encode the proteins of a FASTA with CORAL's fine-tuned ESM-2 and save the token states.

    Reads ``cfg.protein_states.fasta`` and writes ``cfg.protein_states.output`` (the layout
    :func:`load_protein_states` reads: per protein the unprojected ``last_hidden_state``
    ``[P, 640]``, ``attention_mask``, ``input_ids``, ``sequence_sha256`` and
    ``source_fasta_header``) plus a ``<output>.json`` summary.

    Returns
    -------
    Path
        The states file.

    Raises
    ------
    FileExistsError
        If the output file exists.
    ValueError
        For a repeated protein name, a sequence above ``max_protein_length`` or an invalid
        residue letter.
    """
    settings = cfg.protein_states
    output = Path(settings.output)
    if output.exists():
        raise FileExistsError(f"{output} exists; choose another protein_states.output")
    if settings.batch_size < 1 or settings.max_protein_length < 1:
        raise ValueError("protein_states.batch_size and max_protein_length must be positive")
    records = read_fasta_records(settings.fasta)
    names = [header.split()[0].split("|")[0] for header, _ in records]
    if len(set(names)) != len(names):
        raise ValueError(f"{settings.fasta} repeats a protein name")
    for name, (_, sequence) in zip(names, records, strict=True):
        if len(sequence) > settings.max_protein_length:
            raise ValueError(
                f"{name} has length {len(sequence)}, above the limit {settings.max_protein_length}"
            )
        if set(sequence) - PROTEIN_ALPHABET:
            raise ValueError(f"{name} contains invalid symbols")
    torch.manual_seed(settings.seed)
    random.seed(settings.seed)

    tokenizer = AutoTokenizer.from_pretrained(cfg.model.protein_encoder)
    model = load_model(
        cfg.model.repo, cfg.model.checkpoint, cfg.model.rna_encoder, cfg.model.protein_encoder
    )
    # Only the protein encoder is needed, so only it moves to the device.
    protein_encoder = model.bert.protein_encoder.to(cfg.model.device)
    embeddings = {}
    with torch.inference_mode():
        for start in range(0, len(records), settings.batch_size):
            batch = records[start : start + settings.batch_size]
            tokenized = tokenizer(
                [sequence for _, sequence in batch],
                padding=True,
                truncation=False,
                return_tensors="pt",
            ).to(cfg.model.device)
            states = protein_encoder(
                input_ids=tokenized["input_ids"], attention_mask=tokenized["attention_mask"]
            ).last_hidden_state
            for row, (header, sequence) in enumerate(batch):
                length = int(tokenized["attention_mask"][row].sum())
                embeddings[names[start + row]] = {
                    "last_hidden_state": states[row, :length].cpu(),
                    "attention_mask": torch.ones(length, dtype=torch.long),
                    "input_ids": tokenized["input_ids"][row, :length].cpu(),
                    "sequence_sha256": hashlib.sha256(sequence.encode()).hexdigest(),
                    "source_fasta_header": header,
                }

    summary = {
        "schema_version": SCHEMA_VERSION,
        "model": {
            "adapter_checkpoint": str(Path(cfg.model.checkpoint).resolve()),
            "protein_encoder": str(cfg.model.protein_encoder),
            "hidden_size": int(protein_encoder.config.hidden_size),
            "max_protein_length": settings.max_protein_length,
            "unprojected": True,
        },
        "input": {
            "path": str(Path(settings.fasta).resolve()),
            "format": "fasta",
            "protein_count": len(embeddings),
        },
        "embedding_config": {
            "batch_size": settings.batch_size,
            "device": str(cfg.model.device),
            "seed": settings.seed,
            "truncation": False,
        },
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    torch.save({**summary, "embeddings": embeddings}, output)
    manifest = {
        "schema_version": SCHEMA_VERSION,
        "cache": str(output),
        "protein_count": len(embeddings),
        "protein_ids": sorted(embeddings),
        **{key: summary[key] for key in ("input", "embedding_config", "model")},
    }
    output.with_suffix(output.suffix + ".json").write_text(json.dumps(manifest, indent=2) + "\n")
    log.info("Saved the states of %d proteins to %s", len(embeddings), output)
    return output
