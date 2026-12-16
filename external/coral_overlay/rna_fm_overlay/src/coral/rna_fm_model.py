"""Parallel CORAL model variant for frozen RNA-FM token representations.

This module intentionally leaves :mod:`coral.model` unchanged so DNABERT-2
CORAL training and inference remain an independent baseline.
"""

from __future__ import annotations

import torch
from torch import nn


class RNAFMCoral(nn.Module):
    """Cross-attention interaction classifier over frozen RNA-FM token states."""

    def __init__(
        self,
        *,
        rna_encoder: nn.Module,
        protein_encoder: nn.Module | None,
        protein_hidden_size: int,
        coral_hidden_size: int,
        cross_encoder: nn.Module,
        pooler: nn.Module,
    ) -> None:
        super().__init__()
        self.rna_encoder = rna_encoder
        self.protein_encoder = protein_encoder
        self.protein_projection = nn.Linear(protein_hidden_size, coral_hidden_size)
        self.protein_hidden_size = protein_hidden_size
        self.cross_encoder = cross_encoder
        self.pooler = pooler
        self.classifier = nn.Linear(coral_hidden_size, 2)
        if self.protein_encoder is not None:
            for parameter in self.protein_encoder.parameters():
                parameter.requires_grad_(False)
            self.protein_encoder.eval()

    def train(self, mode: bool = True) -> "RNAFMCoral":
        super().train(mode)
        self.rna_encoder.eval()
        if self.protein_encoder is not None:
            self.protein_encoder.eval()
        return self

    def forward(
        self,
        rna_batch: dict[str, torch.Tensor],
        protein_batch: dict[str, torch.Tensor],
        *,
        protein_hidden_states: torch.Tensor | None = None,
    ) -> torch.Tensor:
        for name, batch in (("RNA", rna_batch), ("protein", protein_batch)):
            if "attention_mask" not in batch or (name == "RNA" and "input_ids" not in batch):
                raise ValueError(f"{name} batch requires an attention_mask; RNA also requires input_ids")

        rna_states = self.rna_encoder(**rna_batch)
        if protein_hidden_states is None:
            if "input_ids" not in protein_batch:
                raise ValueError("protein batch requires input_ids without cached protein states")
            if self.protein_encoder is None:
                raise ValueError("protein encoder is absent; supply cached protein states")
            protein_states = self.protein_encoder(
                input_ids=protein_batch["input_ids"], attention_mask=protein_batch["attention_mask"],
            ).last_hidden_state
        else:
            if protein_hidden_states.ndim != 3:
                raise ValueError("cached protein states must have shape [batch, tokens, hidden]")
            if protein_hidden_states.shape[:2] != protein_batch["attention_mask"].shape:
                raise ValueError("cached protein states must match the protein attention mask")
            if protein_hidden_states.shape[-1] != self.protein_hidden_size:
                raise ValueError("cached protein states have an incompatible hidden size")
            protein_states = protein_hidden_states
        protein_states = self.protein_projection(protein_states)
        cross_outputs = self.cross_encoder(
            rna_feats=rna_states,
            rna_attention_mask=rna_batch["attention_mask"],
            protein_feats=protein_states,
            protein_attention_mask=protein_batch["attention_mask"],
        )
        pooled = self.pooler(
            cross_outputs[0], rna_batch["attention_mask"],
            cross_outputs[1], protein_batch["attention_mask"],
        )
        return self.classifier(pooled)

    def interaction_logit(
        self, rna_batch: dict[str, torch.Tensor], protein_batch: dict[str, torch.Tensor],
        *, protein_hidden_states: torch.Tensor | None = None,
    ) -> torch.Tensor:
        """Return the class-1 minus class-0 margin used for chunk pooling."""
        logits = self(rna_batch, protein_batch, protein_hidden_states=protein_hidden_states)
        return logits[:, 1] - logits[:, 0]


def build_rna_fm_coral(
    rna_encoder: nn.Module,
    *,
    protein_encoder_checkpoint: str,
    protein_hidden_size: int = 640,
    coral_hidden_size: int = 768,
    num_cross_layers: int = 2,
    load_protein_encoder: bool = True,
) -> RNAFMCoral:
    """Build the opt-in RNA-FM variant from CORAL's existing cross-attention blocks."""
    from .model import BertPooler, CoralConfig, CrossModalityEncoder

    config = CoralConfig(
        hidden_size=coral_hidden_size,
        protein_encoder_hidden_size=protein_hidden_size,
        num_cross_layers=num_cross_layers,
    )
    protein_encoder = None
    if load_protein_encoder:
        from transformers import AutoModel
        protein_encoder = AutoModel.from_pretrained(protein_encoder_checkpoint, trust_remote_code=True)
    return RNAFMCoral(
        rna_encoder=rna_encoder,
        protein_encoder=protein_encoder,
        protein_hidden_size=protein_hidden_size,
        coral_hidden_size=coral_hidden_size,
        cross_encoder=CrossModalityEncoder(config),
        pooler=BertPooler(config),
    )
