"""Per-sample RBP embeddings for a joint MuSIC model.

Upstream MuSIC trains one model per RBP, so it loads that RBP's ProtT5 embedding once
(``main.py``: ``source_RBP_emb = load_RBP_embedding(...)``) and hands the same tensor to
every batch. A joint model needs a *different* protein per sample, so this module holds
every RBP's embedding in one padded tensor and slices a batch out of it by index.

Proteins differ in length, so the stack is padded to the longest one and a boolean mask
marks the padding. The mask matters: ``MuSIC.forward`` uses the RNA window as a single
attention query over the protein's residues, so without it the padded positions would
compete for attention and a short protein's score would depend on how long the longest
protein in the set happens to be.

Memory is small enough to keep the whole stack resident: 63 RBPs x 977 residues x 1024
floats x 4 bytes is about 250 MB.
"""

from __future__ import annotations

import logging
from pathlib import Path

import numpy as np
import torch

LOG = logging.getLogger(__name__)

#: File name pattern of the ProtT5 embeddings, as ``main.py.load_RBP_embedding`` expects.
EMBEDDING_PATTERN = "{species}_{rbp}_protein_features.npz"


class RbpEmbeddings:
    """Padded ProtT5 embeddings for a fixed, ordered list of RBPs.

    Parameters
    ----------
    embedding_dir
        Directory of ``<SPECIES>_<RBP>_protein_features.npz`` files, per-residue
        ``(L_p, D)`` float arrays.
    rbps
        The RBPs to load, in the order their indices will refer to.
    species
        Species prefix of the file names.

    Attributes
    ----------
    rbps
        The RBP names, index-aligned with :attr:`embeddings`.
    index
        ``{rbp_name: row index}``.
    embeddings
        ``[n_rbps, max_len, dim]`` float32, zero-padded.
    padding_mask
        ``[n_rbps, max_len]`` bool, ``True`` where :attr:`embeddings` is padding.
    lengths
        ``[n_rbps]`` long, each protein's true residue count.
    """

    def __init__(self, embedding_dir: Path, rbps: list[str], species: str = "HUMAN") -> None:
        arrays: list[np.ndarray] = []
        for rbp in rbps:
            path = embedding_dir / EMBEDDING_PATTERN.format(species=species, rbp=rbp)
            if not path.exists():
                raise FileNotFoundError(f"no ProtT5 embedding for {rbp}: {path}")
            with np.load(path) as data:
                key = next(iter(data))
                arrays.append(np.asarray(data[key], dtype=np.float32))

        dims = {a.shape[1] for a in arrays}
        if len(dims) != 1:
            raise ValueError(f"embedding dimensions differ across RBPs: {sorted(dims)}")

        self.rbps = list(rbps)
        self.index = {rbp: i for i, rbp in enumerate(self.rbps)}
        self.dim = dims.pop()
        self.lengths = torch.tensor([a.shape[0] for a in arrays], dtype=torch.long)
        max_len = int(self.lengths.max())

        self.embeddings = torch.zeros(len(arrays), max_len, self.dim, dtype=torch.float32)
        self.padding_mask = torch.ones(len(arrays), max_len, dtype=torch.bool)
        for i, a in enumerate(arrays):
            self.embeddings[i, : a.shape[0]] = torch.from_numpy(a)
            self.padding_mask[i, : a.shape[0]] = False

        LOG.info(
            "loaded %d RBP embeddings, dim %d, residues %d-%d (padded to %d), %.0f MB",
            len(self.rbps),
            self.dim,
            int(self.lengths.min()),
            int(self.lengths.max()),
            max_len,
            self.embeddings.numel() * 4 / 1e6,
        )

    def __len__(self) -> int:
        return len(self.rbps)

    def to(self, device: str | torch.device) -> RbpEmbeddings:
        """Move the stack to ``device`` in place and return self."""
        self.embeddings = self.embeddings.to(device)
        self.padding_mask = self.padding_mask.to(device)
        return self

    def batch(self, rbp_idx: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        """Embeddings and padding mask for one batch of RBP indices.

        Parameters
        ----------
        rbp_idx
            ``[B]`` long, each sample's row in :attr:`embeddings`.

        Returns
        -------
        tuple of torch.Tensor
            ``[B, max_len, dim]`` embeddings and ``[B, max_len]`` bool padding mask,
            ready for ``MuSIC.forward(rna, rbp_repr, rbp_key_padding_mask)``.
        """
        idx = rbp_idx.to(self.embeddings.device)
        return self.embeddings[idx], self.padding_mask[idx]

    def shuffled(self, seed: int) -> RbpEmbeddings:
        """A copy whose embeddings are permuted across RBPs, for the identity control.

        Every RBP keeps its index but receives the protein at a permuted position, so the RNA
        side and the labels are untouched while the protein carries (almost) no information
        about which RBP produced the sites. A random permutation can leave an RBP in place:
        with seed 0, BUD13 and SFPQ keep their own protein. If a model scores as well with this as with the real
        embeddings, it is not using RBP identity at all.
        """
        perm = torch.randperm(len(self), generator=torch.Generator().manual_seed(seed))
        other = object.__new__(RbpEmbeddings)
        other.rbps = list(self.rbps)
        other.index = dict(self.index)
        other.dim = self.dim
        other.lengths = self.lengths[perm].clone()
        other.embeddings = self.embeddings[perm].clone()
        other.padding_mask = self.padding_mask[perm].clone()
        LOG.info("shuffled RBP embeddings with seed %d: %s", seed, perm.tolist())
        return other
