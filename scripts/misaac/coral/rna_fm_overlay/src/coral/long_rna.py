"""Length-safe RNA chunking and pair-level pooling for frozen RNA encoders."""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass

import torch


@dataclass(frozen=True)
class RNAChunk:
    """One contiguous, zero-based half-open slice of an RNA sequence."""

    start: int
    end: int
    sequence: str


def tile_rna_sequence(sequence: str, *, window_length: int = 1001, stride: int = 500) -> list[RNAChunk]:
    """Tile an RNA while retaining both ends and never omitting a base."""
    if not isinstance(sequence, str) or not sequence:
        raise ValueError("RNA sequence must be a nonempty string")
    if window_length < 1:
        raise ValueError("window_length must be positive")
    if not 1 <= stride <= window_length:
        raise ValueError("stride must be between 1 and window_length")

    length = len(sequence)
    if length <= window_length:
        return [RNAChunk(0, length, sequence)]

    starts = list(range(0, length - window_length + 1, stride))
    final_start = length - window_length
    if starts[-1] != final_start:
        starts.append(final_start)
    return [RNAChunk(start, start + window_length, sequence[start:start + window_length]) for start in starts]


def normalized_logsumexp_pool(
    chunk_logits: torch.Tensor,
    pair_indices: torch.Tensor,
    *,
    pair_count: int,
) -> torch.Tensor:
    """Pool chunk logits into one weakly supervised logit per parent pair.

    The normalization prevents pairs with more chunks from receiving an
    artificial logit increase solely because they are longer.
    """
    if chunk_logits.ndim != 1:
        raise ValueError("chunk_logits must have shape [chunks]")
    if pair_indices.ndim != 1 or pair_indices.shape != chunk_logits.shape:
        raise ValueError("pair_indices must have shape [chunks] matching chunk_logits")
    if pair_indices.dtype != torch.long:
        raise ValueError("pair_indices must use torch.long")
    if pair_count < 1:
        raise ValueError("pair_count must be positive")
    if pair_indices.numel() == 0:
        raise ValueError("at least one chunk is required")
    if pair_indices.min().item() < 0 or pair_indices.max().item() >= pair_count:
        raise ValueError("pair_indices must be in [0, pair_count)")

    pooled: list[torch.Tensor] = []
    for pair_index in range(pair_count):
        logits = chunk_logits[pair_indices == pair_index]
        if logits.numel() == 0:
            raise ValueError(f"pair {pair_index} has no chunks")
        pooled.append(torch.logsumexp(logits, dim=0) - math.log(logits.numel()))
    return torch.stack(pooled)
