"""CORAL variant with a frozen, full-length HydraRNA RNA encoder.

the collaborator's variant (``rna_fm.py``) cuts an RNA into 1,001-nt windows because RNA-FM reads at
most 1,024 nucleotides, scores every window and pools the window scores of a pair. HydraRNA
(`GuipengLi/HydraRNA <https://github.com/GuipengLi/HydraRNA>`_, architecture ``HydraAttRNA12``:
12 layers, 1,024-d, ``max_positions`` 10,242) reads up to 10,240 nucleotides in one pass, and
the longest RNA of CORAL's folds is 5,999 nt, so here there are no windows and no pooling:
one RNA, one forward pass, one prediction per RNA-protein pair.

HydraRNA cannot be imported next to the rest of this package: its vendored fairseq pins
``hydra-core<1.1`` and ``omegaconf<2.1``, while our configs need Hydra 1.3, and its Hydra and
flash-attention kernels are CUDA-only and half-precision only. Since the encoder is frozen,
its output never changes during training, so it is run **once** per RNA in its own environment
and saved, exactly as the collaborator did for CORAL's fine-tuned protein tower. This module holds that
cache (:class:`RNAStateWriter`, :class:`RNAStateStore`) and the model side, which then needs
neither HydraRNA nor a GPU:

- :class:`CachedRNAEncoder`: the trainable 1,024 -> 768 projection, the only RNA-side weights.
- :func:`build_hydra_rna_coral`: :class:`~src.coral_pipeline.rna_fm.RNAFMCoral` (CORAL's
  ``CrossModalityEncoder``, ``BertPooler`` and a 768 -> 2 classifier) with that encoder; the
  class is reused unchanged, as are the per-pair checks of ``rna_fm``.
- :class:`PairCollator`: one row per pair, the whole RNA, no tiling.

``build_hydra_rna_coral`` imports ``coral``: call
``src.coral_pipeline.loading.add_coral_repo`` first.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np
import torch
from torch import nn
from torch.nn.utils.rnn import pad_sequence

from src.coral_pipeline.rna_fm import (
    HIDDEN_STATE_DIMENSIONS,
    RNAFMCoral,
    _sha256,
    build_rna_fm_coral,
    pair_label,
    protein_state,
)

if TYPE_CHECKING:
    from collections.abc import Sequence

    from typing_extensions import Self  # typing.Self needs Python 3.11

RNA_STATE_DIMENSIONS = HIDDEN_STATE_DIMENSIONS - 1  # [tokens, hidden]
SPECIAL_TOKENS = 2  # HydraRNA brackets a sequence with <s> and </s>: N nucleotides -> N+2 states
SCHEMA_VERSION = 1
MANIFEST_NAME = "manifest.json"
EMBEDDINGS_NAME = "embeddings.bin"
# Saved as float16: HydraRNA's own kernels require half precision, so nothing is lost, and the
# states of one CORAL fold stay a few gigabytes. Read back as float32 (see RNAStateStore.state).
STATE_DTYPE = np.float16


class CachedRNAEncoder(nn.Module):
    """Trainable projection of saved RNA token states into CORAL's hidden size.

    Stands in for :class:`~src.coral_pipeline.rna_fm.FrozenRNAFMEncoder`: that class runs a
    frozen encoder and projects its output, this one projects an output computed earlier. The
    projection is the same layer with the same parameter name (``projection``), so the RNA side
    of a checkpoint has the same keys in both variants.

    Parameters
    ----------
    rna_hidden_size
        Size of the saved RNA states (1,024 for HydraRNA).
    coral_hidden_size
        Output size, CORAL's cross-attention size (768).
    """

    def __init__(self, rna_hidden_size: int, coral_hidden_size: int) -> None:
        super().__init__()
        self.rna_hidden_size = rna_hidden_size
        self.projection = nn.Linear(rna_hidden_size, coral_hidden_size)

    def forward(self, hidden_states: torch.Tensor, attention_mask: torch.Tensor) -> torch.Tensor:
        """Project saved RNA states.

        Parameters
        ----------
        hidden_states
            Saved states, not projected, ``[batch, rna_tokens, rna_hidden_size]``.
        attention_mask
            Mask of the same batch, ``[batch, rna_tokens]``.

        Returns
        -------
        torch.Tensor
            ``[batch, rna_tokens, coral_hidden_size]``.
        """
        if hidden_states.ndim != HIDDEN_STATE_DIMENSIONS:
            raise ValueError("saved RNA states must have shape [batch, tokens, hidden]")
        if hidden_states.shape[:2] != attention_mask.shape:
            raise ValueError("saved RNA states must match the RNA attention mask")
        if hidden_states.shape[-1] != self.rna_hidden_size:
            raise ValueError(
                f"saved RNA states have hidden size {hidden_states.shape[-1]}, "
                f"expected {self.rna_hidden_size}"
            )
        return self.projection(hidden_states)


def build_hydra_rna_coral(
    rna_hidden_size: int,
    protein_hidden_size: int,
    coral_hidden_size: int,
    num_cross_layers: int,
) -> RNAFMCoral:
    """Build the full-length variant: CORAL's cross-attention over two saved representations.

    The trainable parts are the two projections, the cross-attention layers, the pooler and
    the classifier, initialized as in the collaborator's variant (same classes, same order).

    Parameters
    ----------
    rna_hidden_size
        Size of the saved RNA states (1,024 for HydraRNA).
    protein_hidden_size
        Size of the saved protein states (640 for CORAL's ESM-2).
    coral_hidden_size
        CORAL's cross-attention size (768).
    num_cross_layers
        Number of ``CrossModalityLayer``s (2 in CORAL).

    Returns
    -------
    RNAFMCoral
        The model; it takes saved states on both sides and returns logits ``[batch, 2]``.
    """
    return build_rna_fm_coral(
        CachedRNAEncoder(rna_hidden_size, coral_hidden_size),
        protein_hidden_size,
        coral_hidden_size,
        num_cross_layers,
    )


class RNAStateWriter:
    """Write the RNA state cache of one fold, one RNA at a time.

    The states go into a flat binary file in the order they are added; the manifest records
    how they were made and, for every RNA, where its states are, how many tokens it has and
    the SHA-256 of the sequence they were computed from. Nothing is held in memory.

    Use as a context manager; the manifest is written on exit, so an interrupted run leaves no
    manifest and the store cannot be read by mistake.

    Parameters
    ----------
    directory
        Folder to create; it gets ``embeddings.bin`` and ``manifest.json``.
    model
        How the states were made. Must give ``hidden_size`` and ``keep_special_tokens``;
        anything else (checkpoint, architecture, ``max_positions``, precision) is kept as is
        and shown when a reader refuses the store. With ``keep_special_tokens`` true, an RNA
        of ``N`` nucleotides must bring ``N + 2`` states, otherwise ``N``; that is checked for
        every RNA, so a truncated or misaligned encoding cannot enter the cache unnoticed.
    """

    def __init__(self, directory: str | Path, model: dict[str, Any]) -> None:
        for key in ("hidden_size", "keep_special_tokens"):
            if key not in model:
                raise ValueError(f"the model description needs {key!r}")
        self.directory = Path(directory)
        self.model = dict(model)
        self.hidden_size = int(model["hidden_size"])
        self.special_tokens = SPECIAL_TOKENS * bool(model["keep_special_tokens"])
        self.entries: dict[str, dict[str, Any]] = {}
        self.extra: dict[str, Any] = {}
        self._tokens = 0
        self.directory.mkdir(parents=True, exist_ok=True)
        self._handle = (self.directory / EMBEDDINGS_NAME).open("wb")

    def __enter__(self) -> Self:
        return self

    def __exit__(self, *_: object) -> None:
        self.close()

    def add(self, rna_id: str, sequence: str, states: torch.Tensor) -> None:
        """Append the states of one RNA.

        Parameters
        ----------
        rna_id
            ``RNA_id`` of the fold. Adding the same one twice is refused.
        sequence
            ``RNA_seqs`` the states were computed from; its SHA-256 is recorded and its
            length must match the number of states.
        states
            Token states of this RNA alone, ``[tokens, hidden_size]``, unprojected and
            unpadded.
        """
        if rna_id in self.entries:
            raise ValueError(f"RNA_id {rna_id} was already written")
        if not sequence:
            raise ValueError(f"RNA_id {rna_id} has an empty sequence")
        if states.ndim != RNA_STATE_DIMENSIONS or states.shape[-1] != self.hidden_size:
            raise ValueError(
                f"states of {rna_id} must have shape [tokens, {self.hidden_size}], "
                f"got {tuple(states.shape)}"
            )
        expected = len(sequence) + self.special_tokens
        if states.shape[0] != expected:
            raise ValueError(
                f"states of {rna_id} have {states.shape[0]} tokens, but its {len(sequence)} "
                f"nucleotides need {expected}: the encoding was truncated or misaligned"
            )
        array = states.detach().to(torch.float32).cpu().numpy().astype(STATE_DTYPE)
        self._handle.write(array.tobytes())
        self.entries[rna_id] = {
            "offset": self._tokens,
            "n_tokens": int(array.shape[0]),
            "sequence_sha256": _sha256(sequence),
        }
        self._tokens += int(array.shape[0])

    def close(self) -> None:
        """Close the state file and write the manifest."""
        if self._handle.closed:
            return
        self._handle.close()
        manifest = {
            "schema_version": SCHEMA_VERSION,
            "model": {**self.model, "dtype": np.dtype(STATE_DTYPE).name, "unprojected": True},
            "total_tokens": self._tokens,
            "rna_count": len(self.entries),
            **self.extra,
            "rnas": self.entries,
        }
        (self.directory / MANIFEST_NAME).write_text(
            json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
        )


class RNAStateStore:
    """Read the RNA state cache of one fold, checking what it was made with.

    Parameters
    ----------
    directory
        Folder written by :class:`RNAStateWriter`.
    use_special_tokens
        Whether :meth:`state` returns HydraRNA's ``<s>``/``</s>`` states. The cache keeps them,
        so this is a training setting, not a property of the cache: ``False`` drops them on
        read and needs no new cache. ``True`` on a cache written without them is refused.
    """

    def __init__(self, directory: str | Path, use_special_tokens: bool = True) -> None:
        self.directory = Path(directory)
        self.manifest = json.loads((self.directory / MANIFEST_NAME).read_text(encoding="utf-8"))
        if self.manifest.get("schema_version") != SCHEMA_VERSION:
            raise ValueError(
                f"{self.directory}: state cache schema {self.manifest.get('schema_version')}, "
                f"this reader expects {SCHEMA_VERSION}"
            )
        self.model = self.manifest["model"]
        self.entries = self.manifest["rnas"]
        self.hidden_size = int(self.model["hidden_size"])
        self.cached_special_tokens = bool(self.model["keep_special_tokens"])
        self.use_special_tokens = bool(use_special_tokens)
        if self.use_special_tokens and not self.cached_special_tokens:
            raise ValueError(
                f"{self.directory} was written without the special tokens, so they cannot be "
                "used; re-cache with keep_special_tokens, or read with use_special_tokens=False"
            )
        dtype = np.dtype(self.model["dtype"])
        path = self.directory / EMBEDDINGS_NAME
        expected = self.manifest["total_tokens"] * self.hidden_size * dtype.itemsize
        if path.stat().st_size != expected:
            raise ValueError(
                f"{path} holds {path.stat().st_size} bytes, the manifest describes {expected}"
            )
        self.states = np.memmap(
            path, dtype=dtype, mode="r", shape=(self.manifest["total_tokens"], self.hidden_size)
        )

    def state(self, rna_id: str, sequence: str) -> torch.Tensor:
        """Saved states of one RNA, refused if they belong to another sequence.

        Parameters
        ----------
        rna_id
            ``RNA_id`` of the fold.
        sequence
            ``RNA_seqs`` the states must have been computed from.

        Returns
        -------
        torch.Tensor
            ``[tokens, hidden_size]``, ``float32``. ``tokens`` is the number of nucleotides,
            plus two when ``use_special_tokens``.
        """
        entry = self.entries.get(rna_id)
        if entry is None:
            raise ValueError(f"{self.directory} has no states for RNA_id: {rna_id}")
        if entry["sequence_sha256"] != _sha256(sequence):
            raise ValueError(f"{self.directory}: states of RNA_id {rna_id} are of another sequence")
        start, n_tokens = entry["offset"], entry["n_tokens"]
        if self.cached_special_tokens and not self.use_special_tokens:
            start, n_tokens = start + 1, n_tokens - SPECIAL_TOKENS
        array = np.asarray(self.states[start : start + n_tokens], dtype=np.float32)
        return torch.from_numpy(array)


def load_fold_rna_states(
    directory: str | Path,
    pairs: list[dict[str, Any]],
    checkpoint: str,
    hidden_size: int,
    use_special_tokens: bool,
) -> RNAStateStore:
    """Saved RNA states of a fold, checked against the model and the fold's sequences.

    The same checks as
    :func:`~src.coral_pipeline.train_rna_fm.load_fold_protein_states` makes on the protein
    side: the states must be unprojected states of the configured checkpoint, of the expected
    size, and must cover every RNA of the fold with the sequence and the length the fold gives.

    Parameters
    ----------
    directory
        Folder written by :class:`RNAStateWriter`.
    pairs
        Rows of the fold (``RNA_id``, ``RNA_seqs``) that will be scored.
    checkpoint
        HydraRNA checkpoint the states must come from.
    hidden_size
        Size the states must have (1,024 for HydraRNA).
    use_special_tokens
        Whether training reads HydraRNA's two special tokens. Not a property of the cache:
        see :class:`RNAStateStore`.

    Returns
    -------
    RNAStateStore
        The store, ready to read.
    """
    store = RNAStateStore(directory, use_special_tokens)
    expected = {"checkpoint": checkpoint, "hidden_size": hidden_size, "unprojected": True}
    different = {
        key: store.model.get(key)
        for key, value in expected.items()
        if store.model.get(key) != value
    }
    if different:
        raise ValueError(f"{directory} was made with {different}, the model expects {expected}")
    sequences = {pair["RNA_id"]: pair["RNA_seqs"] for pair in pairs}
    missing = sorted(set(sequences) - set(store.entries))
    if missing:
        raise ValueError(f"{directory} lacks {len(missing)} RNAs of the fold, e.g. {missing[:3]}")
    changed = [
        rna_id
        for rna_id, sequence in sequences.items()
        if store.entries[rna_id]["sequence_sha256"] != _sha256(sequence)
    ]
    if changed:
        raise ValueError(f"{directory}: states of {len(changed)} RNAs are of another sequence")
    # Every RNA must have one state per nucleotide (plus the two special tokens when they were
    # cached). This is what rules out a silently truncated encoding over the whole fold.
    expected_tokens = SPECIAL_TOKENS * int(store.cached_special_tokens)
    short = {
        rna_id: (store.entries[rna_id]["n_tokens"], len(sequence) + expected_tokens)
        for rna_id, sequence in sequences.items()
        if store.entries[rna_id]["n_tokens"] != len(sequence) + expected_tokens
    }
    if short:
        rna_id, (found, wanted) = next(iter(short.items()))
        raise ValueError(
            f"{directory}: {len(short)} RNAs have the wrong number of states, e.g. {rna_id} "
            f"has {found} for {wanted} expected: the encoding was truncated or misaligned"
        )
    return store


class PairCollator:
    """Turn RNA-protein pairs into one batch, each RNA at full length.

    the collaborator's :class:`~src.coral_pipeline.rna_fm.ChunkCollator` makes one row per RNA window;
    this one makes one row per pair, so a batch row is a whole RNA and a prediction needs no
    pooling. Both sides are read from a cache and checked against the pair's sequences.

    Parameters
    ----------
    rna_states
        Store of the fold's RNA states.
    protein_states
        ``{Protein_id: {"last_hidden_state": [tokens, hidden], "sequence_sha256": ...}}``, the
        mapping of the collaborator's protein-state file.
    """

    def __init__(
        self, rna_states: RNAStateStore, protein_states: dict[str, dict[str, Any]]
    ) -> None:
        self.rna_states = rna_states
        self.protein_states = protein_states

    def __call__(self, pairs: Sequence[dict[str, Any]]) -> dict[str, Any]:
        """Collate pairs with the columns ``rna_fm.PAIR_COLUMNS`` (rows of a CORAL fold file).

        Returns
        -------
        dict
            ``rna_batch`` (``hidden_states`` and ``attention_mask`` of the whole RNAs, padded),
            ``protein_mask`` and ``protein_hidden_states`` (padded), ``pair_labels`` and
            ``pair_ids``. One row per pair, in the order given.
        """
        if not pairs:
            raise ValueError("at least one RNA--protein pair is required")
        rna: list[torch.Tensor] = []
        protein: list[torch.Tensor] = []
        labels: list[int] = []
        for pair_index, pair in enumerate(pairs):
            labels.append(pair_label(pair, pair_index))
            rna.append(self.rna_states.state(pair["RNA_id"], pair["RNA_seqs"]))
            protein.append(
                protein_state(self.protein_states, pair["Protein_id"], pair["Prot_seqs"])
            )
        return {
            "rna_batch": {
                "hidden_states": pad_sequence(rna, batch_first=True),
                "attention_mask": _mask(rna),
            },
            "protein_mask": _mask(protein),
            "protein_hidden_states": pad_sequence(protein, batch_first=True),
            "pair_labels": torch.tensor(labels, dtype=torch.long),
            "pair_ids": [f"{pair['RNA_id']}|{pair['Protein_id']}" for pair in pairs],
        }


def _mask(states: list[torch.Tensor]) -> torch.Tensor:
    """Attention mask of a padded batch: one per real token, zero where it was padded."""
    return pad_sequence(
        [torch.ones(state.shape[0], dtype=torch.long) for state in states], batch_first=True
    )
