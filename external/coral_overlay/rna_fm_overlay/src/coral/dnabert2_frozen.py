"""Frozen DNABERT-2 adapter for the matched CORAL encoder baseline."""

from __future__ import annotations

from collections.abc import Sequence

import torch
from torch import nn


class HuggingFaceDNABERT2Source(nn.Module):
    """Normalize DNABERT-2's Hugging Face API to the frozen CORAL adapter API."""

    def __init__(self, backbone: nn.Module, tokenizer) -> None:
        super().__init__()
        self.backbone = backbone
        self.tokenizer = tokenizer

    def output_dim(self) -> int:
        return int(self.backbone.config.hidden_size)

    def tokenize(self, sequences: Sequence[str], *, padding: bool, truncation: bool) -> dict[str, torch.Tensor]:
        encoded = self.tokenizer(
            list(sequences), padding=padding, truncation=truncation,
            return_tensors="pt", return_token_type_ids=False,
        )
        return {key: encoded[key] for key in ("input_ids", "attention_mask")}

    def forward(self, input_ids: torch.Tensor, attention_mask: torch.Tensor) -> dict[str, torch.Tensor]:
        output = self.backbone(input_ids=input_ids, attention_mask=attention_mask)
        # DNABERT-2's custom remote-code model returns a tuple under the
        # Transformers version pinned by the original CORAL environment.
        representation = output.last_hidden_state if hasattr(output, "last_hidden_state") else output[0]
        return {"representation": representation}


class FrozenDNABERT2Encoder(nn.Module):
    """Keep raw DNABERT-2 fixed while learning only its CORAL-space projection."""

    def __init__(self, dnabert2: nn.Module, *, coral_hidden_size: int = 768, max_rna_length: int = 1001) -> None:
        super().__init__()
        if not hasattr(dnabert2, "output_dim") or not callable(dnabert2.output_dim):
            raise ValueError("DNABERT-2 encoder must expose output_dim()")
        if max_rna_length < 1:
            raise ValueError("max_rna_length must be positive")
        self.dnabert2 = dnabert2
        self.max_rna_length = max_rna_length
        self.projection = nn.Linear(int(dnabert2.output_dim()), coral_hidden_size)
        for parameter in self.dnabert2.parameters():
            parameter.requires_grad_(False)
        self.dnabert2.eval()

    def train(self, mode: bool = True) -> "FrozenDNABERT2Encoder":
        super().train(mode)
        self.dnabert2.eval()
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
                    f"RNA length {len(sequence)} exceeds configured DNABERT-2 window {self.max_rna_length}"
                )
            normalized.append(sequence.upper().replace("U", "T"))
        return self.dnabert2.tokenize(normalized, padding=True, truncation=False)

    def forward(self, input_ids: torch.Tensor, attention_mask: torch.Tensor) -> torch.Tensor:
        with torch.no_grad():
            output = self.dnabert2(input_ids=input_ids, attention_mask=attention_mask)
            representation = output["representation"]
        if representation.ndim != 3:
            raise ValueError("DNABERT-2 representation must have shape [batch, tokens, hidden]")
        return self.projection(representation)


def load_huggingface_dnabert2(model_path: str) -> HuggingFaceDNABERT2Source:
    """Load the local DNABERT-2 checkpoint without creating LoRA adapters."""
    from transformers import AutoModel, AutoTokenizer

    return HuggingFaceDNABERT2Source(
        AutoModel.from_pretrained(model_path, trust_remote_code=True),
        AutoTokenizer.from_pretrained(model_path, trust_remote_code=True),
    )
