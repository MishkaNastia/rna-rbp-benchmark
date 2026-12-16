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
) -> list[int]:
    """Target token of a batch tokenized one token per nucleotide.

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
    return [int(clip) + SPECIAL_BEFORE for clip in clip_indices]


def bpe_layout(
    offsets: Sequence[Sequence[tuple[int, int]]],
    token_texts: Sequence[Sequence[str]],
    seqs: Sequence[str],
    clip_indices: Sequence[int],
) -> tuple[list[int], list[tuple[int, int]]]:
    """Target token and target span of each window of a BPE-tokenized batch.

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

    Returns
    -------
    target : list of int
        Index of the token that holds the crosslink nucleotide.
    spans : list of (int, int)
        Nucleotides ``seq[start:end]`` of each target token.

    Raises
    ------
    ValueError
        If the nucleotide tokens do not cover the window exactly once in order, or a token's
        text differs from its nucleotides.
    """
    target, spans = [], []
    for row, (spans_row, texts, seq, clip) in enumerate(
        zip(offsets, token_texts, seqs, clip_indices)
    ):
        if len(spans_row) != len(texts):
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
    return target, spans


def target_vectors(states, target: Sequence[int]):
    """The final-layer state of each window's target token, ``[batch, dim]``.

    Written with operations NumPy arrays and PyTorch tensors share, so the encoders gather on
    the GPU and the tests check the same code with NumPy.

    Parameters
    ----------
    states : array or tensor
        Final-layer states, ``[batch, tokens, dim]``.
    target : sequence of int
        Token index of each window's crosslink nucleotide.

    Returns
    -------
    array or tensor
        ``[batch, dim]``, the same type as ``states``.
    """
    return states[list(range(len(target))), list(target)]
