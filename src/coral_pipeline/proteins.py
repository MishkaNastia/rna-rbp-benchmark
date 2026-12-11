"""Saved protein encoder states for CORAL inference.

The states file (``paths.coral_protein_states``) was written by misaac's
``scripts/misaac/coral/cache_protein_embeddings.py``: for each RBP the output of CORAL's
fine-tuned ESM-2 encoder, not projected, with the token IDs it was computed from.

Origin of the code below:

- FASTA reading: CORAL's ``read_fasta`` (``coral/data.py:67``), reused.
- Checks and tokenizer call: misaac's ``predict_window_attention_profiles.py`` (lines 194-219),
  where they are inline in ``main``.
- Sequence hash check and the function itself: ours.
"""

from __future__ import annotations

import hashlib
from typing import TYPE_CHECKING

import torch
from coral.data import read_fasta

if TYPE_CHECKING:
    from pathlib import Path

    from transformers import PreTrainedTokenizerBase

STATE_DIMENSIONS = 2  # [tokens, hidden]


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
