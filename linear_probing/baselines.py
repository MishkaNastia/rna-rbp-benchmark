"""Sequence-only baselines of the probes: positional one-hot and k-mer frequencies.

Both are computed from the window's letters (A, C, G, T; the site table holds no other) and
need no model, so they show how far local sequence alone separates sites from negatives.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np

ALPHABET = "ACGT"
_CODES = np.full(256, -1, dtype=np.int16)
for _index, _letter in enumerate(ALPHABET):
    _CODES[ord(_letter)] = _index


def encode_letters(seqs: Sequence[str]) -> np.ndarray:
    """Windows of one length as integer codes (A 0, C 1, G 2, T 3), ``[n, L]`` int16.

    Raises
    ------
    ValueError
        If the windows differ in length or hold a letter outside ACGT.
    """
    lengths = {len(seq) for seq in seqs}
    if len(lengths) != 1:
        raise ValueError(f"windows must have one length, got {sorted(lengths)}")
    raw = np.frombuffer("".join(seqs).encode("ascii"), dtype=np.uint8)
    codes = _CODES[raw].reshape(len(seqs), lengths.pop())
    if (codes < 0).any():
        raise ValueError("a window holds a letter outside ACGT")
    return codes


def onehot(seqs: Sequence[str]) -> np.ndarray:
    """Positional one-hot, ``[n, L * 4]`` float32: column ``4 * i + c`` is letter ``c`` at ``i``."""
    codes = encode_letters(seqs)
    out = np.zeros((codes.shape[0], codes.shape[1], len(ALPHABET)), dtype=np.float32)
    np.put_along_axis(out, codes[:, :, None].astype(np.int64), 1.0, axis=2)
    return out.reshape(codes.shape[0], -1)


def kmer_frequencies(seqs: Sequence[str], k: int = 4) -> np.ndarray:
    """Frequencies of the overlapping k-mers, ``[n, 4**k]`` float32, each row summing to 1.

    Column ``j`` is the k-mer whose letters, read as base-4 digits (A 0 … T 3), give ``j``.
    """
    codes = encode_letters(seqs).astype(np.int64)
    windows = codes.shape[1] - k + 1
    if windows < 1:
        raise ValueError(f"windows shorter than k={k}")
    index = np.zeros((codes.shape[0], windows), dtype=np.int64)
    for offset in range(k):
        index = index * len(ALPHABET) + codes[:, offset : offset + windows]
    counts = np.zeros((codes.shape[0], len(ALPHABET) ** k), dtype=np.float32)
    rows = np.repeat(np.arange(codes.shape[0]), windows)
    np.add.at(counts, (rows, index.ravel()), 1.0)
    return counts / windows
