"""Tokenization for CORAL inference.

Token ids, masks and padding come from the original CORAL code, used as it is:

- ``coral.inference.tokenize_for_inference`` (inference.py:363-393): sequences to token ids.
- ``coral.data.CoralDataCollator`` (data.py:235-353): padding of a batch.

The only addition is ``rna_offset_mapping``: CORAL never asks the RNA tokenizer which
nucleotides a token covers.
"""

from __future__ import annotations

from typing import Any


def rna_offset_mapping(
    rna_tokenizer: Any,
    sequences: list[str],
    max_length: int | None = None,
) -> list[list[tuple[int, int]]]:
    """Give the nucleotide span of every RNA token.

    The tokenizer is called with the arguments of ``tokenize_for_inference``, so the result
    lines up token by token with its ``rna_input_ids``.

    Parameters
    ----------
    rna_tokenizer
        The DNABERT-2 tokenizer (a fast tokenizer).
    sequences
        RNA sequences, exactly as they are given to ``tokenize_for_inference``.
    max_length
        Maximum number of tokens (``max_rna_length`` of ``tokenize_for_inference``); ``None``
        means no truncation.

    Returns
    -------
    list[list[tuple[int, int]]]
        One list per sequence, unpadded. Entry ``i`` is ``(start, end)`` of token ``i``: the
        token covers ``sequence[start:end]``. ``[CLS]`` and ``[SEP]`` have ``(0, 0)``.
    """
    if not rna_tokenizer.is_fast:
        raise ValueError("Offsets need a fast tokenizer")
    tokenized = rna_tokenizer(
        sequences,
        truncation=bool(max_length),
        max_length=max_length,
        padding=False,
        return_special_tokens_mask=True,
        return_offsets_mapping=True,
    )
    return [
        [(int(start), int(end)) for start, end in spans] for spans in tokenized["offset_mapping"]
    ]
