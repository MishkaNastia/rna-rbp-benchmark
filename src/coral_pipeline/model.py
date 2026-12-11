"""Our subclasses of the original CORAL model classes.

Original file: ``<coral repo>/src/coral/model.py`` (commit 2ad656c8). The architecture, the
submodules and the weights are the original ones; nothing is copied. Each class below lists
what it changes compared with its parent, so the two files can be compared side by side.

This module imports ``coral``, so the CORAL repository must be importable first: call
``src.coral_pipeline.loading.add_coral_repo`` (``load_model`` does it for you).
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from coral.model import Coral as OriginalCoral
from coral.model import CoralConfig
from coral.model import CoralPretraining as OriginalCoralPretraining

if TYPE_CHECKING:
    import torch

__all__ = ["Coral", "CoralConfig", "CoralPretraining"]

HIDDEN_STATE_DIMENSIONS = 3  # [batch, tokens, hidden]


def _check_hidden_states(
    hidden_states: torch.Tensor,
    attention_mask: torch.Tensor,
    hidden_size: int,
    name: str,
) -> None:
    """Refuse precomputed hidden states that cannot belong to this batch.

    Parameters
    ----------
    hidden_states
        Precomputed token states, expected ``[batch, tokens, hidden_size]``.
    attention_mask
        Mask of the same batch, ``[batch, tokens]``.
    hidden_size
        Size the next stage expects in the last dimension.
    name
        ``"rna"`` or ``"protein"``, for the error message.
    """
    if hidden_states.ndim != HIDDEN_STATE_DIMENSIONS:
        raise ValueError(
            f"{name}_hidden_states must be [batch, tokens, hidden], got {tuple(hidden_states.shape)}"
        )
    if tuple(hidden_states.shape[:2]) != tuple(attention_mask.shape):
        raise ValueError(
            f"{name}_hidden_states {tuple(hidden_states.shape[:2])} does not match the "
            f"attention mask {tuple(attention_mask.shape)}"
        )
    if hidden_states.shape[-1] != hidden_size:
        raise ValueError(
            f"{name}_hidden_states has hidden size {hidden_states.shape[-1]}, expected {hidden_size}"
        )
    if hidden_states.device != attention_mask.device:
        raise ValueError(
            f"{name}_hidden_states is on {hidden_states.device}, "
            f"the attention mask on {attention_mask.device}"
        )


class Coral(OriginalCoral):
    """CORAL backbone: RNA encoder, protein encoder, projection, cross encoder, pooler.

    Original: ``coral.model.Coral`` (model.py:538-584).

    Changes compared with the original (lines marked ``# +`` in ``forward``):

    - ``rna_hidden_states`` (optional, ``[batch, rna_tokens, 768]``): output of the RNA encoder
      computed earlier. When given, the RNA encoder is not run and ``rna_batch`` only needs
      ``attention_mask``.

    With the new argument left at ``None``, ``forward`` runs the original statements.
    """

    # The body keeps the original layout so it can be compared line by line with model.py.
    # fmt: off
    def forward(self, rna_batch, protein_batch, output_attentions=False,
                rna_hidden_states=None):  # +
        """Original ``Coral.forward`` (model.py:554-584) with optional precomputed inputs."""
        if rna_hidden_states is None:  # +
            rna_hidden_states, _ = self.rna_encoder(**rna_batch)
        else:  # +
            _check_hidden_states(  # +
                rna_hidden_states,  # +
                rna_batch["attention_mask"],  # +
                self.projection.out_features,  # +
                "rna",  # +
            )  # +

        protein_hidden_states = self.protein_encoder(
            input_ids=protein_batch["input_ids"],
            attention_mask=protein_batch["attention_mask"]
        ).last_hidden_state

        protein_hidden_states = self.projection(protein_hidden_states)

        cross_encoder_outputs = self.cross_encoder(
            rna_feats=rna_hidden_states,
            protein_feats=protein_hidden_states,
            rna_attention_mask=rna_batch["attention_mask"],
            protein_attention_mask=protein_batch["attention_mask"],
            output_attentions=output_attentions
        )

        rna_feats, protein_feats = cross_encoder_outputs[0], cross_encoder_outputs[1]
        pooled_output = self.pooler(rna_feats, rna_batch["attention_mask"],
                                    protein_feats, protein_batch["attention_mask"])

        outputs = ((rna_feats, protein_feats), pooled_output)

        if output_attentions:
            cross_attentions = cross_encoder_outputs[2] if len(cross_encoder_outputs) > 2 else None
            self_attentions = cross_encoder_outputs[3] if len(cross_encoder_outputs) > 3 else None
            outputs = outputs + (cross_attentions, self_attentions)

        return outputs
    # fmt: on


class CoralPretraining(OriginalCoralPretraining):
    """CORAL backbone plus the heads; the class the checkpoint is loaded into.

    Original: ``coral.model.CoralPretraining`` (model.py:587-696).

    Changes compared with the original:

    - ``__init__``: after the original constructor has built ``self.bert`` as an original
      ``Coral`` (model.py:607-608), its class is switched to our ``Coral``. Our subclass adds
      no parameters and no submodules, so the parameter names, and with them the checkpoint
      keys, stay exactly the same; only the methods looked up on ``self.bert`` change.
    """

    def __init__(self, config: CoralConfig) -> None:
        super().__init__(config)
        self.bert.__class__ = Coral
