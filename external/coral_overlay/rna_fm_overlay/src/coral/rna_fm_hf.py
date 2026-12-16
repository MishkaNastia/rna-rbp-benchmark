"""Hugging Face-compatible RNA-FM source used by the frozen CORAL variant."""

from __future__ import annotations

import torch
from torch import nn


class HuggingFaceRNAFMSource(nn.Module):
    """Normalize the public ``multimolecule/rnafm`` model to CORAL's adapter API."""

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


def load_huggingface_rna_fm(model_id: str = "multimolecule/rnafm") -> HuggingFaceRNAFMSource:
    """Load RNA-FM through the maintained public Hugging Face conversion."""
    from multimolecule import RnaFmModel, RnaTokenizer

    options = {"revision": "7d6e73ad3b48e042b378f9a788a56ccb4d573a27"} if model_id == "multimolecule/rnafm" else {}
    return HuggingFaceRNAFMSource(
        RnaFmModel.from_pretrained(model_id, **options), RnaTokenizer.from_pretrained(model_id, **options),
    )
