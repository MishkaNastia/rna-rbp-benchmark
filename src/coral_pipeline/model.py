"""Our subclasses of the original CORAL model classes.

Original file: ``<coral repo>/src/coral/model.py`` (commit 2ad656c8). The architecture, the
submodules and the weights are the original ones. Only the two ``forward`` methods are
repeated here, in the original layout, because they gain optional arguments; every added or
changed line carries a marker, so the methods can be compared line by line with the original:

- ``# + collaborator``: addition taken from the collaborator's modified CORAL copy (``protein_hidden_states``).
- ``# + ours``: our own addition (``rna_hidden_states``).

Unmarked lines are the original CORAL text.

This module imports ``coral``, so the CORAL repository must be importable first: call
``src.coral_pipeline.loading.add_coral_repo`` (``load_model`` does it for you).
"""

from __future__ import annotations

import torch
from coral.model import Coral as OriginalCoral
from coral.model import CoralConfig, soft_cross_entropy
from coral.model import CoralPretraining as OriginalCoralPretraining
from torch.nn import CrossEntropyLoss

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

    Changes compared with the original, in ``forward``:

    - ``protein_hidden_states`` (the collaborator; optional, ``[batch, protein_tokens, 640]``): output of
      the protein encoder computed earlier, **not projected**. When given, the protein encoder
      is not run and ``protein_batch`` only needs ``attention_mask``. The projection to 768 is
      still applied here, once.
    - ``rna_hidden_states`` (ours; optional, ``[batch, rna_tokens, 768]``): output of the RNA
      encoder computed earlier. When given, the RNA encoder is not run and ``rna_batch`` only
      needs ``attention_mask``.

    With both left at ``None``, ``forward`` runs the original statements.
    """

    # The body keeps the original layout so it can be compared line by line with model.py.
    # fmt: off
    def forward(self, rna_batch, protein_batch, output_attentions=False,
                protein_hidden_states=None,  # + collaborator
                rna_hidden_states=None):  # + ours
        """Original ``Coral.forward`` (model.py:554-584) with optional precomputed inputs."""
        if rna_hidden_states is None:  # + ours
            rna_hidden_states, _ = self.rna_encoder(**rna_batch)
        else:  # + ours
            _check_hidden_states(rna_hidden_states, rna_batch["attention_mask"],  # + ours
                                 self.projection.out_features, "rna")  # + ours

        if protein_hidden_states is None:  # + collaborator
            protein_hidden_states = self.protein_encoder(
                input_ids=protein_batch["input_ids"],
                attention_mask=protein_batch["attention_mask"]
            ).last_hidden_state
        else:  # + collaborator
            _check_hidden_states(protein_hidden_states, protein_batch["attention_mask"],  # + collaborator
                                 self.projection.in_features, "protein")  # + collaborator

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

    - ``__init__`` (ours): after the original constructor has built ``self.bert`` as an original
      ``Coral`` (model.py:607-608), its class is switched to our ``Coral``. Our subclass adds
      no parameters and no submodules, so the parameter names, and with them the checkpoint
      keys, stay exactly the same; only the methods looked up on ``self.bert`` change.
    - ``forward``: ``protein_hidden_states`` (a collaborator) and ``rna_hidden_states`` (ours) are
      accepted and handed to ``self.bert``. Everything after that call is the original text.
    """

    def __init__(self, config: CoralConfig) -> None:
        super().__init__(config)
        self.bert.__class__ = Coral

    # The body keeps the original layout so it can be compared line by line with model.py.
    # fmt: off
    def forward(self, rna_batch, protein_batch, matched_labels=None, soft_matched_labels=None,
                task_mask_lm=True, task_matched=True, output_attentions=False,
                mlm_scaling_factor=1, return_logit_margin=False,
                protein_hidden_states=None,  # + collaborator
                rna_hidden_states=None):  # + ours
        """Original ``CoralPretraining.forward`` (model.py:617-696) with precomputed inputs."""

        bert_outputs = self.bert(rna_batch, protein_batch, output_attentions=output_attentions,
                                 protein_hidden_states=protein_hidden_states,  # + collaborator
                                 rna_hidden_states=rna_hidden_states)  # + ours

        (rna_output, protein_output), pooled_output = bert_outputs[0], bert_outputs[1]
        protein_output = self.reverse_projection(protein_output)

        # Extract attention weights if requested
        cross_attentions = bert_outputs[2] if output_attentions and len(bert_outputs) > 2 else None
        self_attentions = bert_outputs[3] if output_attentions and len(bert_outputs) > 3 else None

        if "labels_for_MLM" in rna_batch:
            rna_masked_lm_labels = rna_batch["labels_for_MLM"]
        else:
            rna_masked_lm_labels = None

        if "labels_for_MLM" in protein_batch:
            protein_masked_lm_labels = protein_batch["labels_for_MLM"]
        else:
            protein_masked_lm_labels = None

        rna_prediction_scores, protein_prediction_scores, cross_relationship_score = self.cls(
            rna_output, protein_output, pooled_output
        )

        total_loss = 0.
        loss_fct = CrossEntropyLoss(ignore_index=-100)
        losses = ()

        if rna_masked_lm_labels is not None and task_mask_lm:
            rna_masked_lm_loss = loss_fct(
                rna_prediction_scores.view(-1, self.config.rna_vocab_size),
                rna_masked_lm_labels.view(-1)
            )
            total_loss += mlm_scaling_factor * rna_masked_lm_loss
            losses += (rna_masked_lm_loss.detach(),)

        if protein_masked_lm_labels is not None and task_mask_lm:
            protein_masked_lm_loss = loss_fct(
                protein_prediction_scores.view(-1, self.config.protein_vocab_size),
                protein_masked_lm_labels.view(-1)
            )
            total_loss += mlm_scaling_factor * protein_masked_lm_loss
            losses += (protein_masked_lm_loss.detach(),)

        # Soft targets win when both are supplied.
        if soft_matched_labels is not None and task_matched:
            matched_loss = soft_cross_entropy(
                cross_relationship_score.view(-1, 2),
                soft_matched_labels.view(-1, 2)
            )
            total_loss += matched_loss
            losses += (matched_loss.detach(),)
        elif matched_labels is not None and task_matched:
            matched_loss = loss_fct(
                cross_relationship_score.view(-1, 2),
                matched_labels.view(-1)
            )
            total_loss += matched_loss
            losses += (matched_loss.detach(),)

        match_probabilities = self.softmax(cross_relationship_score)
        predictions = match_probabilities.max(dim=1).indices

        if losses:
            outputs = (total_loss, torch.stack(losses), predictions, match_probabilities)
        else:
            outputs = predictions, match_probabilities

        if return_logit_margin:
            logit_margin = cross_relationship_score[:, 1] - cross_relationship_score[:, 0]
            outputs = outputs + (logit_margin,)

        if output_attentions:
            outputs = outputs + (cross_attentions, self_attentions)

        return outputs
    # fmt: on
