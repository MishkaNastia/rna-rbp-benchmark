"""CORAL variant with a frozen RNA-FM RNA encoder (the collaborator's RNA-FM overlay, moved here).

RNA-FM reads at most 1024 nucleotides, so a longer RNA is cut into overlapping windows; each
window is scored against the protein and the window scores of one RNA-protein pair are pooled
into one score.

Origin of the code below (a collaborator's RNA-FM overlay of ``src/coral/``):

- ``RNAChunk``, ``tile_rna_sequence``, ``normalized_logsumexp_pool``: ``long_rna.py``,
  unchanged logic.
- ``FrozenRNAFMEncoder``, ``load_rna_fm``: ``rna_fm.py`` and ``rna_fm_hf.py`` in one class
  (his wrapper around the Hugging Face model is folded in).
- ``RNAFMCoral``, ``build_rna_fm_coral``: ``rna_fm_model.py``. Ours: ``RNAFMCoral.head``, the
  part of ``forward`` after the RNA encoder as a method of its own, which can also return the
  cross-attention weights.
- ``ChunkCollator``: ``RNAFMChunkCollator`` of ``rna_fm_data.py``. Its two per-pair checks are
  module functions here (``pair_label``, ``protein_state``), unchanged, so the full-length
  HydraRNA variant (``hydra_rna.py``) reuses them instead of repeating them.

Kept from the original: the arithmetic, the checks, the names of the trainable parameters
(so his checkpoints load) and the order in which the trainable layers are created (so the
same seed gives the same initial weights). Left out: running the protein encoder inside the
model. His training script always passes saved protein states, and so does ours.

``build_rna_fm_coral`` imports ``coral``: call ``src.coral_pipeline.loading.add_coral_repo``
first.
"""

from __future__ import annotations

import hashlib
import math
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

import torch
from torch import nn
from torch.nn.utils.rnn import pad_sequence

if TYPE_CHECKING:
    from collections.abc import Sequence

HIDDEN_STATE_DIMENSIONS = 3  # [batch, tokens, hidden]
PAIR_COLUMNS = ("RNA_id", "Protein_id", "RNA_seqs", "Prot_seqs", "labels")


@dataclass(frozen=True)
class RNAChunk:
    """One window of an RNA: ``sequence`` is ``rna[start:end]`` (0-based, half-open)."""

    start: int
    end: int
    sequence: str


def tile_rna_sequence(sequence: str, window_length: int, stride: int) -> list[RNAChunk]:
    """Cut an RNA into overlapping windows that cover every nucleotide.

    Parameters
    ----------
    sequence
        The RNA sequence.
    window_length
        Nucleotides per window. A shorter RNA gives one window, the whole RNA.
    stride
        Distance between window starts, at most ``window_length``.

    Returns
    -------
    list[RNAChunk]
        Windows starting at 0, ``stride``, ... ; the last one ends at the end of the RNA, so
        it can overlap its neighbour by more than the others.
    """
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
    if starts[-1] != length - window_length:
        starts.append(length - window_length)
    return [RNAChunk(start, start + window_length, sequence[start : start + window_length])
            for start in starts]  # fmt: skip


def normalized_logsumexp_pool(
    chunk_logits: torch.Tensor, pair_indices: torch.Tensor, pair_count: int
) -> torch.Tensor:
    """Pool the window scores of each RNA-protein pair into one score.

    The score of a pair is ``logsumexp(scores) - log(number of windows)``: a soft maximum
    that does not grow just because a longer RNA has more windows.

    Parameters
    ----------
    chunk_logits
        One score per window, ``[chunks]``.
    pair_indices
        Pair of each window, ``[chunks]``, ``torch.long``, values in ``0..pair_count-1``.
    pair_count
        Number of pairs; each needs at least one window.

    Returns
    -------
    torch.Tensor
        One score per pair, ``[pair_count]``.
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

    pooled = []
    for pair_index in range(pair_count):
        logits = chunk_logits[pair_indices == pair_index]
        if logits.numel() == 0:
            raise ValueError(f"pair {pair_index} has no chunks")
        pooled.append(torch.logsumexp(logits, dim=0) - math.log(logits.numel()))
    return torch.stack(pooled)


class FrozenRNAFMEncoder(nn.Module):
    """RNA-FM with fixed weights and a trainable projection to CORAL's hidden size.

    Parameters
    ----------
    backbone
        The RNA-FM model (``multimolecule.RnaFmModel``); its weights are frozen here.
    tokenizer
        Its tokenizer (one token per nucleotide, plus two special tokens).
    coral_hidden_size
        Output size of the projection.
    """

    def __init__(self, backbone: nn.Module, tokenizer: Any, coral_hidden_size: int) -> None:
        super().__init__()
        self.backbone = backbone
        self.tokenizer = tokenizer
        self.max_rna_length = int(backbone.config.max_position_embeddings) - 2
        if self.max_rna_length < 1:
            raise ValueError("RNA-FM maximum position count must leave room for special tokens")
        self.projection = nn.Linear(int(backbone.config.hidden_size), coral_hidden_size)
        for parameter in self.backbone.parameters():
            parameter.requires_grad_(False)
        self.backbone.eval()

    def train(self, mode: bool = True) -> FrozenRNAFMEncoder:
        """Set the mode of the projection; RNA-FM itself always stays in eval mode."""
        super().train(mode)
        self.backbone.eval()
        return self

    def tokenize(self, sequences: Sequence[str]) -> dict[str, torch.Tensor]:
        """Token ids and mask of a padded batch; sequences are upper-cased and T becomes U."""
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
        encoded = self.tokenizer(normalized, padding=True, truncation=False, return_tensors="pt")
        return {key: encoded[key] for key in ("input_ids", "attention_mask")}

    def forward(self, input_ids: torch.Tensor, attention_mask: torch.Tensor) -> torch.Tensor:
        """Projected token states, ``[batch, tokens, coral_hidden_size]``."""
        with torch.no_grad():
            states = self.backbone(
                input_ids=input_ids, attention_mask=attention_mask
            ).last_hidden_state
        return self.projection(states)


def load_rna_fm(
    model_id: str, coral_hidden_size: int, revision: str | None = None
) -> FrozenRNAFMEncoder:
    """Load RNA-FM from Hugging Face (``multimolecule``) as a frozen encoder.

    ``revision`` pins the Hugging Face commit (``cfg.model.rna_fm_revision``); ``None`` takes
    the moving ``main`` branch.
    """
    from multimolecule import RnaFmModel, RnaTokenizer

    return FrozenRNAFMEncoder(
        RnaFmModel.from_pretrained(model_id, revision=revision),
        RnaTokenizer.from_pretrained(model_id, revision=revision),
        coral_hidden_size,
    )


class RNAFMCoral(nn.Module):
    """CORAL's cross-attention classifier on frozen RNA-FM and saved protein states.

    Only ``rna_encoder`` knows which RNA model is behind it: ``forward`` passes ``rna_batch``
    to it and otherwise reads only ``rna_batch["attention_mask"]``. The HydraRNA variant
    (``hydra_rna.py``) reuses this class unchanged with an encoder over saved RNA states.
    ``head`` is everything after the RNA encoder, so the encoder's states can be changed
    (e.g. cut) before the cross-attention.

    Parameters
    ----------
    rna_encoder
        Module giving RNA token states of size ``coral_hidden_size``.
    protein_hidden_size
        Size of the saved protein states (640 for CORAL's ESM-2).
    coral_hidden_size
        Hidden size of the cross-attention layers.
    cross_encoder, pooler
        CORAL's ``CrossModalityEncoder`` and ``BertPooler``.
    """

    def __init__(
        self,
        rna_encoder: nn.Module,
        protein_hidden_size: int,
        coral_hidden_size: int,
        cross_encoder: nn.Module,
        pooler: nn.Module,
    ) -> None:
        super().__init__()
        self.rna_encoder = rna_encoder
        self.protein_projection = nn.Linear(protein_hidden_size, coral_hidden_size)
        self.protein_hidden_size = protein_hidden_size
        self.cross_encoder = cross_encoder
        self.pooler = pooler
        self.classifier = nn.Linear(coral_hidden_size, 2)

    def forward(
        self,
        rna_batch: dict[str, torch.Tensor],
        protein_mask: torch.Tensor,
        protein_hidden_states: torch.Tensor,
    ) -> torch.Tensor:
        """Score a batch of RNA windows, each against its protein.

        Parameters
        ----------
        rna_batch
            ``input_ids`` and ``attention_mask`` of the RNA windows.
        protein_mask
            Attention mask of the proteins, ``[batch, protein_tokens]``.
        protein_hidden_states
            Saved protein states, not projected, ``[batch, protein_tokens, hidden]``.

        Returns
        -------
        torch.Tensor
            Logits ``[batch, 2]`` (no interaction, interaction).
        """
        return self.head(
            self.rna_encoder(**rna_batch),
            rna_batch["attention_mask"],
            protein_mask,
            protein_hidden_states,
        )

    def head(
        self,
        rna_states: torch.Tensor,
        rna_mask: torch.Tensor,
        protein_mask: torch.Tensor,
        protein_hidden_states: torch.Tensor,
        output_attentions: bool = False,
    ) -> torch.Tensor | tuple[torch.Tensor, list[torch.Tensor]]:
        """Score RNA token states against their proteins: cross-attention, pooling, classifier.

        ``forward`` is the RNA encoder followed by this. Called on its own, it scores states
        changed after the encoder, e.g. a slice of them.

        Parameters
        ----------
        rna_states
            RNA token states as the RNA encoder gives them, ``[batch, rna_tokens,
            coral_hidden_size]``.
        rna_mask
            Attention mask of ``rna_states``, ``[batch, rna_tokens]``; it also selects the
            tokens that are pooled.
        protein_mask, protein_hidden_states
            As in :meth:`forward`.
        output_attentions
            Also return the cross-attention weights. CORAL then computes its self-attention
            weights as well; they are not returned.

        Returns
        -------
        torch.Tensor or tuple
            Logits ``[batch, 2]``. With ``output_attentions``, ``(logits, [rna_to_protein,
            protein_to_rna])``: ``rna_to_protein`` is ``[batch, layers, heads, rna_tokens,
            protein_tokens]`` (RNA queries) and ``protein_to_rna`` is ``[batch, layers, heads,
            protein_tokens, rna_tokens]`` (protein queries).
        """
        if protein_hidden_states.ndim != HIDDEN_STATE_DIMENSIONS:
            raise ValueError("cached protein states must have shape [batch, tokens, hidden]")
        if protein_hidden_states.shape[:2] != protein_mask.shape:
            raise ValueError("cached protein states must match the protein attention mask")
        if protein_hidden_states.shape[-1] != self.protein_hidden_size:
            raise ValueError("cached protein states have an incompatible hidden size")
        outputs = self.cross_encoder(
            rna_feats=rna_states,
            rna_attention_mask=rna_mask,
            protein_feats=self.protein_projection(protein_hidden_states),
            protein_attention_mask=protein_mask,
            output_attentions=output_attentions,
        )
        pooled = self.pooler(outputs[0], rna_mask, outputs[1], protein_mask)
        logits = self.classifier(pooled)
        return (logits, outputs[2]) if output_attentions else logits


def build_rna_fm_coral(
    rna_encoder: nn.Module,
    protein_hidden_size: int,
    coral_hidden_size: int,
    num_cross_layers: int,
) -> RNAFMCoral:
    """Build the model with freshly initialized cross-attention layers of the CORAL clone."""
    from coral.model import BertPooler, CoralConfig, CrossModalityEncoder

    config = CoralConfig(
        hidden_size=coral_hidden_size,
        protein_encoder_hidden_size=protein_hidden_size,
        num_cross_layers=num_cross_layers,
    )
    return RNAFMCoral(
        rna_encoder,
        protein_hidden_size,
        coral_hidden_size,
        CrossModalityEncoder(config),
        BertPooler(config),
    )


class ChunkCollator:
    """Turn RNA-protein pairs into one batch of RNA windows with saved protein states.

    Parameters
    ----------
    rna_encoder
        Encoder whose ``tokenize`` is used for the windows.
    protein_states
        ``{Protein_id: {"last_hidden_state": [tokens, hidden], "sequence_sha256": ...}}``.
    window_length, stride
        Arguments of :func:`tile_rna_sequence`.
    """

    def __init__(
        self,
        rna_encoder: FrozenRNAFMEncoder,
        protein_states: dict[str, dict[str, Any]],
        window_length: int,
        stride: int,
    ) -> None:
        self.rna_encoder = rna_encoder
        self.protein_states = protein_states
        self.window_length = window_length
        self.stride = stride

    def __call__(self, pairs: Sequence[dict[str, Any]]) -> dict[str, Any]:
        """Collate pairs with the columns :data:`PAIR_COLUMNS` (rows of a CORAL fold file).

        Returns
        -------
        dict
            ``rna_batch`` (windows of all pairs), ``protein_mask`` and
            ``protein_hidden_states`` (one row per window, padded), ``chunk_to_pair`` and
            ``chunk_starts`` (per window), ``pair_labels`` and ``pair_ids`` (per pair).
        """
        if not pairs:
            raise ValueError("at least one RNA--protein pair is required")
        windows: list[str] = []
        states: list[torch.Tensor] = []
        chunk_to_pair: list[int] = []
        chunk_starts: list[int] = []
        labels: list[int] = []
        for pair_index, pair in enumerate(pairs):
            labels.append(pair_label(pair, pair_index))
            state = protein_state(self.protein_states, pair["Protein_id"], pair["Prot_seqs"])
            for chunk in tile_rna_sequence(pair["RNA_seqs"], self.window_length, self.stride):
                windows.append(chunk.sequence)
                states.append(state)
                chunk_to_pair.append(pair_index)
                chunk_starts.append(chunk.start)
        return {
            "rna_batch": self.rna_encoder.tokenize(windows),
            "protein_mask": pad_sequence(
                [torch.ones(state.shape[0], dtype=torch.long) for state in states],
                batch_first=True,
            ),
            "protein_hidden_states": pad_sequence(states, batch_first=True),
            "chunk_to_pair": torch.tensor(chunk_to_pair, dtype=torch.long),
            "chunk_starts": torch.tensor(chunk_starts, dtype=torch.long),
            "pair_labels": torch.tensor(labels, dtype=torch.long),
            "pair_ids": [f"{pair['RNA_id']}|{pair['Protein_id']}" for pair in pairs],
        }


def pair_label(pair: dict[str, Any], pair_index: int) -> int:
    """Binary label of one pair, after checking that it has the columns :data:`PAIR_COLUMNS`.

    Parameters
    ----------
    pair
        Row of a CORAL fold file.
    pair_index
        Position in the batch, for the error message.

    Returns
    -------
    int
        ``0`` or ``1``.
    """
    missing = [column for column in PAIR_COLUMNS if column not in pair]
    if missing:
        raise ValueError(f"pair {pair_index} is missing columns: {missing}")
    label = int(pair["labels"])
    if label not in (0, 1):
        raise ValueError(f"pair {pair_index} has non-binary label {pair['labels']!r}")
    return label


def protein_state(
    protein_states: dict[str, dict[str, Any]], protein_id: str, sequence: str
) -> torch.Tensor:
    """Saved states of one protein, refused if they belong to another sequence.

    Parameters
    ----------
    protein_states
        ``{Protein_id: {"last_hidden_state": [tokens, hidden], "sequence_sha256": ...}}``.
    protein_id
        Protein to look up.
    sequence
        Sequence the states must have been computed from; checked when the entry records a
        hash (the collaborator's reader also accepts an entry without one).

    Returns
    -------
    torch.Tensor
        Its token states, ``[tokens, hidden]``.
    """
    entry = protein_states.get(protein_id)
    state = entry.get("last_hidden_state") if isinstance(entry, dict) else None
    if not isinstance(state, torch.Tensor) or state.ndim != HIDDEN_STATE_DIMENSIONS - 1:
        raise ValueError(
            f"protein-state cache has no valid token states for Protein_id: {protein_id}"
        )
    sequence_hash = entry.get("sequence_sha256")
    if sequence_hash is not None and sequence_hash != _sha256(sequence):
        raise ValueError(f"protein-state cache sequence does not match Protein_id: {protein_id}")
    return state


def _sha256(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()
