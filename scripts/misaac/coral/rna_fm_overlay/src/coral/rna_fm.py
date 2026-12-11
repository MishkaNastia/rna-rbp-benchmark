"""Frozen RNA-FM token encoder used by the RNA-FM CORAL variant."""

from __future__ import annotations

from collections.abc import Sequence

import torch
from torch import nn


class FrozenRNAFMEncoder(nn.Module):
    """Keep RNA-FM fixed while learning only its projection into CORAL space."""

    def __init__(self, rna_fm: nn.Module, *, coral_hidden_size: int = 768) -> None:
        super().__init__()
        if not hasattr(rna_fm, "output_dim") or not callable(rna_fm.output_dim):
            raise ValueError("RNA-FM encoder must expose output_dim()")

        self.rna_fm = rna_fm
        if hasattr(rna_fm.backbone, "embed_positions") and hasattr(rna_fm.backbone.embed_positions, "max_positions"):
            max_positions = rna_fm.backbone.embed_positions.max_positions
        elif hasattr(rna_fm.backbone, "config") and hasattr(rna_fm.backbone.config, "max_position_embeddings"):
            max_positions = rna_fm.backbone.config.max_position_embeddings
        else:
            raise ValueError("RNA-FM encoder must expose a maximum position count")
        self.max_rna_length = int(max_positions) - 2
        if self.max_rna_length < 1:
            raise ValueError("RNA-FM maximum position count must leave room for special tokens")
        self.projection = nn.Linear(int(rna_fm.output_dim()), coral_hidden_size)
        for parameter in self.rna_fm.parameters():
            parameter.requires_grad_(False)
        self.rna_fm.eval()

    def train(self, mode: bool = True) -> "FrozenRNAFMEncoder":
        super().train(mode)
        self.rna_fm.eval()
        return self

    def tokenize(self, sequences: Sequence[str]) -> dict[str, torch.Tensor]:
        if not sequences:
            raise ValueError("at least one RNA sequence is required")
        normalized = []
        for sequence in sequences:
            if not isinstance(sequence, str) or not sequence:
                raise ValueError("RNA sequences must be nonempty strings")
            if len(sequence) > self.max_rna_length:
                raise ValueError(
                    f"RNA length {len(sequence)} exceeds RNA-FM limit {self.max_rna_length}"
                )
            normalized.append(sequence.upper().replace("T", "U"))
        return self.rna_fm.tokenize(normalized, padding=True, truncation=False)

    def forward(self, input_ids: torch.Tensor, attention_mask: torch.Tensor) -> torch.Tensor:
        with torch.no_grad():
            output = self.rna_fm(input_ids=input_ids, attention_mask=attention_mask)
            representation = output["representation"]
        if representation.ndim != 3:
            raise ValueError("RNA-FM representation must have shape [batch, tokens, hidden]")
        return self.projection(representation)
