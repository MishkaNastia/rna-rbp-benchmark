"""Hugging Face-compatible RiNALMo Mega source for the frozen CORAL variant.

The MultiMolecule conversion documents representation equivalence to the
published RiNALMo checkpoint while avoiding the original FlashAttention build.
"""

from __future__ import annotations

import torch
from torch import nn


class HuggingFaceRiNALMoSource(nn.Module):
    """Normalize RiNALMo Mega's API to CORAL's frozen token-encoder API."""

    def __init__(self, backbone: nn.Module, tokenizer) -> None:
        super().__init__()
        self.backbone = backbone
        self.tokenizer = tokenizer

    def output_dim(self) -> int:
        return int(self.backbone.config.hidden_size)

    def tokenize(self, sequences: list[str], *, padding: bool, truncation: bool) -> dict[str, torch.Tensor]:
        encoded = self.tokenizer(sequences, padding=padding, truncation=truncation, return_tensors="pt")
        return {key: encoded[key] for key in ("input_ids", "attention_mask")}

    def forward(self, input_ids: torch.Tensor, attention_mask: torch.Tensor) -> dict[str, torch.Tensor]:
        return {"representation": self.backbone(input_ids=input_ids, attention_mask=attention_mask).last_hidden_state}


def load_huggingface_rinalmo_mega(
    model_id: str = "multimolecule/rinalmo-mega",
) -> HuggingFaceRiNALMoSource:
    """Load the RiNALMo Mega conversion validated against official representations."""
    from multimolecule import RiNALMoModel, RnaTokenizer

    options = {"revision": "5e3a682eb856148fe81f12a25301962c9ffaf0ed"} if model_id == "multimolecule/rinalmo-mega" else {}
    return HuggingFaceRiNALMoSource(
        RiNALMoModel.from_pretrained(model_id, **options), RnaTokenizer.from_pretrained(model_id, **options),
    )
