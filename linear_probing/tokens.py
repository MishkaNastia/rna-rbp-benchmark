"""Where the crosslink nucleotide sits among a model's tokens, and which tokens are pooled.

Pure functions on NumPy arrays and lists, Python 3.9-safe, so every model environment can
import them. Two tokenizations:

- **One token per nucleotide** (RNA-FM, RiNALMo-mega, HydraRNA): a start token, the ``L``
  nucleotides, an end token. Nucleotide ``i`` is token ``i + 1``.
- **BPE** (DNABERT-2): ``[CLS]``, tokens of one or more nucleotides, ``[SEP]``, then padding.
  The nucleotides of each token come from the tokenizer's offsets.

Each layout function checks the whole tokenization of every window, not only the target
token, and raises ``ValueError`` on the first mismatch.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence

import numpy as np

SPECIAL_BEFORE = 1  # tokens before the first nucleotide: <cls>, <s> or [CLS]


def per_nucleotide_layout(
    input_ids: np.ndarray,
    seqs: Sequence[str],
    clip_indices: Sequence[int],
    letter_ids: Mapping[str, int],
    start_id: int,
    end_id: int,
) -> tuple[list[int], np.ndarray]:
    """Target token and pooling mask of a batch tokenized one token per nucleotide.

    Parameters
    ----------
    input_ids : numpy.ndarray
        Token ids, ``[batch, tokens]``.
    seqs : sequence of str
        The windows exactly as the model read them, all of one length ``L``.
    clip_indices : sequence of int
        Position of the crosslink nucleotide in each window.
    letter_ids : mapping of str to int
        Token id of each letter.
    start_id, end_id : int
        Ids of the start and end tokens.

    Returns
    -------
    target : list of int
        Token index of each crosslink nucleotide, ``clip_index + 1``.
    mask : numpy.ndarray
        ``[batch, tokens]`` float32, 1 at the ``L`` nucleotide tokens.

    Raises
    ------
    ValueError
        If the windows differ in length, a row is not start + ``L`` nucleotides + end, or any
        token is not the id of its nucleotide.
    """
    lengths = {len(seq) for seq in seqs}
    if len(lengths) != 1:
        raise ValueError(f"windows of one batch must have one length, got {sorted(lengths)}")
    length = lengths.pop()
    if input_ids.shape != (len(seqs), length + 2):
        raise ValueError(f"token ids {input_ids.shape} for {len(seqs)} windows of {length} nt")
    if (input_ids[:, 0] != start_id).any() or (input_ids[:, -1] != end_id).any():
        raise ValueError("a row does not start with the start token and end with the end token")
    expected = np.array([[letter_ids[letter] for letter in seq] for seq in seqs])
    wrong = np.argwhere(input_ids[:, 1:-1] != expected)
    if len(wrong):
        row, position = wrong[0]
        raise ValueError(f"window {row}: token {position + 1} is not nucleotide {position}")
    for clip in clip_indices:
        if not 0 <= clip < length:
            raise ValueError(f"clip_index {clip} outside a {length}-nt window")
    mask = np.zeros(input_ids.shape, dtype=np.float32)
    mask[:, 1:-1] = 1.0
    return [int(clip) + SPECIAL_BEFORE for clip in clip_indices], mask


def bpe_layout(
    offsets: Sequence[Sequence[tuple[int, int]]],
    token_texts: Sequence[Sequence[str]],
    seqs: Sequence[str],
    clip_indices: Sequence[int],
    width: int,
) -> tuple[list[int], np.ndarray, list[tuple[int, int]]]:
    """Target token, pooling mask and target spans of a BPE-tokenized batch.

    Parameters
    ----------
    offsets : sequence of sequences of (int, int)
        Per window, unpadded: ``(start, end)`` of each token; special tokens have
        ``start == end`` (see :func:`src.coral_pipeline.tokenization.rna_offset_mapping`).
    token_texts : sequence of sequences of str
        Per window, the text of each of those tokens.
    seqs : sequence of str
        The windows exactly as the model read them.
    clip_indices : sequence of int
        Position of the crosslink nucleotide in each window.
    width : int
        Number of token columns of the padded batch.

    Returns
    -------
    target : list of int
        Index of the token that holds the crosslink nucleotide.
    mask : numpy.ndarray
        ``[batch, width]`` float32, 1 at the nucleotide tokens (not special, not padding).
    spans : list of (int, int)
        Nucleotides ``seq[start:end]`` of each target token.

    Raises
    ------
    ValueError
        If the nucleotide tokens do not cover the window exactly once in order, a token's text
        differs from its nucleotides, or a row is wider than ``width``.
    """
    target, spans = [], []
    mask = np.zeros((len(seqs), width), dtype=np.float32)
    for row, (spans_row, texts, seq, clip) in enumerate(
        zip(offsets, token_texts, seqs, clip_indices)
    ):
        if len(spans_row) != len(texts) or len(spans_row) > width:
            raise ValueError(f"window {row}: {len(spans_row)} offsets, {len(texts)} tokens")
        content = [i for i, (start, end) in enumerate(spans_row) if end > start]
        position = 0
        for i in content:
            start, end = spans_row[i]
            if start != position:
                raise ValueError(f"window {row}: token {i} starts at {start}, not {position}")
            if texts[i] != seq[start:end]:
                raise ValueError(f"window {row}: token {i} is {texts[i]!r}, not {seq[start:end]!r}")
            position = end
        if position != len(seq):
            raise ValueError(f"window {row}: tokens cover {position} of {len(seq)} nt")
        hits = [i for i in content if spans_row[i][0] <= clip < spans_row[i][1]]
        if len(hits) != 1:
            raise ValueError(f"window {row}: {len(hits)} tokens hold clip_index {clip}")
        target.append(hits[0])
        spans.append(tuple(spans_row[hits[0]]))
        mask[row, content] = 1.0
    return target, mask, spans


def pool(states, target: Sequence[int], mask):
    """Target-token and mean-pooled vectors of a batch.

    Written with operations NumPy arrays and PyTorch tensors share, so the encoders pool on
    the GPU and the tests check the same code with NumPy.

    Parameters
    ----------
    states : array or tensor
        Final-layer states, ``[batch, tokens, dim]``.
    target : sequence of int
        Token index of each window's crosslink nucleotide.
    mask : array or tensor
        ``[batch, tokens]``, 1 at the tokens to average, else 0; same type as ``states``.

    Returns
    -------
    tuple
        ``(target_vectors, mean_vectors)``, each ``[batch, dim]``.
    """
    rows = list(range(len(target)))
    weights = mask[:, :, None]
    return states[rows, list(target)], (states * weights).sum(1) / weights.sum(1)
