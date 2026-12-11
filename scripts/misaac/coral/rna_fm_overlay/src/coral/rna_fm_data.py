"""Grouped chunk batches for the frozen RNA-FM CORAL variant."""

from __future__ import annotations

import hashlib
from collections.abc import Sequence
from typing import Any

import torch
from torch.nn.utils.rnn import pad_sequence

from .long_rna import tile_rna_sequence


_REQUIRED_COLUMNS = ("RNA_id", "Protein_id", "RNA_seqs", "Prot_seqs", "labels")


class RNAFMChunkCollator:
    """Expand long RNAs but retain one label for every original RNA--protein pair."""

    def __init__(self, rna_encoder, protein_tokenizer=None, *, protein_state_cache: dict | None = None,
                 window_length: int = 1001, stride: int = 500) -> None:
        if protein_tokenizer is None and protein_state_cache is None:
            raise ValueError("provide a protein tokenizer or a protein-state cache")
        self.rna_encoder = rna_encoder
        self.protein_tokenizer = protein_tokenizer
        self.protein_state_cache = protein_state_cache
        self.window_length = window_length
        self.stride = stride

    def __call__(self, pairs: Sequence[dict[str, Any]]) -> dict[str, Any]:
        if not pairs:
            raise ValueError("at least one RNA--protein pair is required")

        rna_sequences: list[str] = []
        protein_sequences: list[str] = []
        chunk_to_pair: list[int] = []
        chunk_starts: list[int] = []
        labels: list[int] = []
        pair_ids: list[str] = []

        for pair_index, pair in enumerate(pairs):
            missing = [column for column in _REQUIRED_COLUMNS if column not in pair]
            if missing:
                raise ValueError(f"pair {pair_index} is missing columns: {missing}")
            label = int(pair["labels"])
            if label not in (0, 1):
                raise ValueError(f"pair {pair_index} has non-binary label {pair['labels']!r}")
            chunks = tile_rna_sequence(
                pair["RNA_seqs"], window_length=self.window_length, stride=self.stride,
            )
            labels.append(label)
            pair_ids.append(f"{pair['RNA_id']}|{pair['Protein_id']}")
            for chunk in chunks:
                rna_sequences.append(chunk.sequence)
                protein_sequences.append(pair["Prot_seqs"])
                chunk_to_pair.append(pair_index)
                chunk_starts.append(chunk.start)

        rna_encoded = self.rna_encoder.tokenize(rna_sequences)
        if self.protein_state_cache is not None:
            entries = self.protein_state_cache.get("embeddings", self.protein_state_cache)
            states = []
            for protein_id, sequence in zip(
                [pairs[index]["Protein_id"] for index in chunk_to_pair], protein_sequences, strict=True,
            ):
                entry = entries.get(protein_id) if isinstance(entries, dict) else None
                state = entry.get("last_hidden_state") if isinstance(entry, dict) else None
                if not isinstance(state, torch.Tensor) or state.ndim != 2:
                    raise ValueError(f"protein-state cache has no valid token states for Protein_id: {protein_id}")
                sequence_hash = entry.get("sequence_sha256")
                if sequence_hash is not None and sequence_hash != hashlib.sha256(sequence.encode()).hexdigest():
                    raise ValueError(f"protein-state cache sequence does not match Protein_id: {protein_id}")
                states.append(state)
            protein_encoded = {
                "attention_mask": pad_sequence(
                    [torch.ones(state.shape[0], dtype=torch.long) for state in states], batch_first=True,
                ),
                "hidden_states": pad_sequence(states, batch_first=True),
            }
        else:
            protein_encoded = self.protein_tokenizer(
                protein_sequences, padding=True, truncation=False, return_tensors="pt",
            )
        for name, encoded in (("RNA-FM", rna_encoded), ("protein", protein_encoded)):
            if "attention_mask" not in encoded or (name == "RNA-FM" and "input_ids" not in encoded):
                raise ValueError(f"{name} tokenizer must return input_ids and attention_mask")

        return {
            "rna_batch": {key: rna_encoded[key] for key in ("input_ids", "attention_mask")},
            "protein_batch": {key: protein_encoded[key] for key in ("input_ids", "attention_mask") if key in protein_encoded},
            "chunk_to_pair": torch.tensor(chunk_to_pair, dtype=torch.long),
            "pair_labels": torch.tensor(labels, dtype=torch.long),
            "pair_ids": pair_ids,
            "chunk_starts": torch.tensor(chunk_starts, dtype=torch.long),
            "protein_hidden_states": protein_encoded.get("hidden_states"),
        }
