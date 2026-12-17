"""Multi-RBP datasets for a joint MuSIC model.

Upstream ``utils.train_dataset_RNAembedding`` loads one RBP's ``train.fa`` embeddings and
then does its own **random** 80/20 split of them for early stopping::

    X_train, X_test, ... = train_test_split(train_data, ..., test_size=0.2, random_state=42)

That has two problems here. It is per-RBP, and it is random over windows, so the 20% used
to select the model shares genes with the 80% it was trained on, which makes the
early-stopping signal optimistic. This module instead reads each split from its own files
and keeps the gene-disjoint split produced upstream of MuSIC:

===================  ===========================  ==================================
CLIP split           file in the MuSIC layout     use here
===================  ===========================  ==================================
``train``            ``*_data/train.fa`` + h5     training
``val``              ``*_data/test.fa`` + h5      early stopping
``test``             not converted                final scoring, ``--infer``
===================  ===========================  ==================================

Each sample carries the index of its RBP, so a batch mixes RBPs and
:class:`~src.music.rbp_embeddings.RbpEmbeddings` can give the model one protein per sample.
"""

from __future__ import annotations

import logging
from pathlib import Path

import numpy as np
import torch
from torch.utils.data import DataLoader, Dataset

LOG = logging.getLogger(__name__)

#: MuSIC file stem per CLIP split: its "test" files hold our validation split.
#: split -> file stem. ``val`` reads ``test_*`` because MuSIC's test_loader is its
#: early-stopping set; the genuinely held-out split is ``test`` -> ``heldout_*``, which
#: only scripts/music/score.py reads.
SPLIT_STEM = {"train": "train", "val": "test", "test": "heldout"}


def h5_path(root: Path, rbp: str, split: str, label: str, model: str) -> Path:
    """Path of the cached RNA embedding h5 MuSIC writes next to the FASTA."""
    return root / rbp / f"{label}_data" / f"{SPLIT_STEM[split]}_{model}_rnaembedding.h5"


class JointRnaDataset(Dataset):
    """RNA windows of several RBPs, each tagged with its RBP index.

    Reads ``combined_features`` **from the h5 files on demand** rather than holding them in
    memory. Upstream can afford to load everything because it trains one RBP at a time:
    10,000 windows of 200x1282 float32 is 12.8 GB, which just fits a large node. A joint
    model over 63 RBPs sees 630,000 training windows, which is 756 GiB as float32 and
    378 GiB even as float16 -- far past any node here -- so the only workable shape is to
    keep the cache on disk and let the DataLoader workers stream it.

    Only the index is built up front: for every window, which file it is in and which row.
    Labels and RBP indices are small enough to stay in memory (a few MB).

    Each worker process opens its own h5 handles on first use, because an ``h5py.File``
    handle cannot be shared across a fork: a handle inherited through
    ``num_workers > 0`` yields silent garbage or a crash.

    Items are ``(rna, label, rbp_index)``. ``rna`` keeps the cache's own dtype, float16,
    rather than being widened to float32 here: a window is 201x1282, so widening it in the
    worker would double every host-to-device copy (503 KB to 1 MB per window, about 1 GB
    per second of training at the measured rates) to carry no extra information. Under
    autocast the model consumes float16 directly; :func:`src.music.train_loop.train_epoch`
    widens it only when autocast is off.
    """

    def __init__(
        self,
        paths: list[Path],
        file_idx: np.ndarray,
        row_idx: np.ndarray,
        labels: np.ndarray,
        rbp_idx: np.ndarray,
        feature_shape: tuple[int, ...],
    ) -> None:
        if not len(file_idx) == len(row_idx) == len(labels) == len(rbp_idx):
            raise ValueError("file_idx, row_idx, labels and rbp_idx must have the same length")
        self.paths = paths
        self.file_idx = file_idx
        self.row_idx = row_idx
        self.labels = torch.from_numpy(np.asarray(labels, dtype=np.float32))
        self.rbp_idx = torch.from_numpy(np.asarray(rbp_idx, dtype=np.int64))
        self.feature_shape = feature_shape
        self._handles: dict[int, h5py.File] | None = None  # noqa: F821  (per-worker)

    def __len__(self) -> int:
        return len(self.labels)

    def _dataset(self, which: int):
        """The open ``combined_features`` of file ``which``, opened in this process."""
        import h5py

        if self._handles is None:
            self._handles = {}
        handle = self._handles.get(which)
        if handle is None:
            handle = h5py.File(self.paths[which], "r")
            self._handles[which] = handle
        return handle["combined_features"]

    def __getitem__(self, i: int) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        row = self._dataset(int(self.file_idx[i]))[int(self.row_idx[i])]
        return torch.from_numpy(np.ascontiguousarray(row)), self.labels[i], self.rbp_idx[i]

    def __getstate__(self) -> dict:
        """Drop the open h5 handles so the dataset can be sent to a worker process."""
        state = self.__dict__.copy()
        state["_handles"] = None
        return state


def load_split(
    root: Path,
    rbps: list[str],
    rbp_index: dict[str, int],
    split: str,
    model: str = "RiNALMo",
) -> JointRnaDataset:
    """Read every RBP's cached embeddings for one split into a single dataset.

    Parameters
    ----------
    root
        The ``within_species`` directory holding ``<RBP>/{positive,negative}_data/``.
    rbps
        RBPs to include.
    rbp_index
        ``{rbp: index}`` from :class:`~src.music.rbp_embeddings.RbpEmbeddings`.
    split
        ``"train"`` or ``"val"``.
    model
        Embedding model name in the h5 file names.

    Raises
    ------
    FileNotFoundError
        If an h5 file is missing. Generate it first with ``code/embed_rna.py`` for that
        RBP; this module never embeds, it only indexes the cache.
    """
    import h5py

    paths: list[Path] = []
    file_idx: list[np.ndarray] = []
    row_idx: list[np.ndarray] = []
    labels: list[np.ndarray] = []
    idx: list[np.ndarray] = []
    feature_shape: tuple[int, ...] | None = None
    dtypes: set[str] = set()

    for rbp in rbps:
        for label, y in (("positive", 1.0), ("negative", 0.0)):
            path = h5_path(root, rbp, split, label, model)
            if not path.exists():
                raise FileNotFoundError(
                    f"{path} is missing: run code/embed_rna.py --rbp {rbp} --split {split}"
                )
            with h5py.File(path, "r") as f:
                ds = f["combined_features"]
                n = ds.shape[0]
                shape = tuple(ds.shape[1:])
                dtypes.add(str(ds.dtype))
            if feature_shape is None:
                feature_shape = shape
            elif shape != feature_shape:
                raise ValueError(
                    f"{path} holds {shape} features but earlier files hold {feature_shape}"
                )

            which = len(paths)
            paths.append(path)
            file_idx.append(np.full(n, which, dtype=np.int32))
            row_idx.append(np.arange(n, dtype=np.int32))
            labels.append(np.full(n, y, dtype=np.float32))
            idx.append(np.full(n, rbp_index[rbp], dtype=np.int64))

    if feature_shape is None:
        raise ValueError("no RBPs given")

    dataset = JointRnaDataset(
        paths,
        np.concatenate(file_idx),
        np.concatenate(row_idx),
        np.concatenate(labels),
        np.concatenate(idx),
        feature_shape,
    )
    LOG.info(
        "%s: %d windows over %d RBPs in %d files (%.1f%% positive), features %s stored as %s",
        split,
        len(dataset),
        len(rbps),
        len(paths),
        100 * float(dataset.labels.mean()),
        feature_shape,
        "/".join(sorted(dtypes)),
    )
    return dataset


#: Windows read per contiguous block. Measured cold on untouched files, per thread:
#: 22.6 rows/s one random row at a time, 88.3 in blocks of 16, **184.3 in blocks of 64**,
#: 513.4 in blocks of 256. The gain is the access pattern, not the chunk layout.
BLOCK = 64

#: Blocks held in a worker's shuffle buffer. Each block comes from one file, so it is one
#: (RBP, label) pair; the buffer is what puts several of them in every batch.
#:
#: It also decides throughput, which is not obvious -- the buffer looks like a shuffling
#: concern, and it was measured rather than assumed. On an RTX 4090 with 16 workers at
#: batch 256: **32 blocks gives 704 windows/s, 64 gives 1,034**, a 1.47x difference.
#: Longer bursts of reads pipeline better, so the larger buffer wins on throughput and on
#: mixing at once, and its only cost is memory.
#:
#: That budget is **per worker, times the number of workers**, which is the easy mistake:
#: 64 blocks of 64 windows is 4,096 x 503 KB = 2.06 GB *each*, so 33 GB across 16 workers,
#: before the prefetch queues and the pinned copies. A first attempt at 64 was OOM-killed
#: because :meth:`BlockShuffleDataset.__iter__` also held a ``np.concatenate`` copy
#: alongside the blocks, roughly doubling the peak; without it, 33 GB of buffers plus
#: ~8 GB of prefetch fits the 90 GB a job gets with one GPU.
BUFFER_BLOCKS = 64


class BlockShuffleDataset(torch.utils.data.IterableDataset):
    """Shuffled windows read in contiguous blocks instead of one row at a time.

    :class:`JointRnaDataset` reads a single window per ``__getitem__``, which is what a
    map-style dataset plus ``shuffle=True`` asks for. On this cache that is the slow path
    by a wide margin: a window is 503 KB and the reads are scattered over 379 GB, so cold
    throughput is ~22.6 windows/s per thread, and sixteen workers only reached 348/s --
    enough to make the epoch I/O-bound, with an H100 idling at 4.4 of its 95 GB.

    Reading :data:`BLOCK` consecutive windows in one call instead gives ~184/s per thread
    cold, an 8x difference, because the request becomes one near-sequential read rather
    than 64 scattered ones.

    The cost is that consecutive windows share a file, hence an RBP and a label, and a
    batch of those would be useless: ``BCEWithLogitsLoss`` needs both classes, and a joint
    model needs RBPs mixed. So blocks are not emitted in order. Each worker fills a buffer
    with :data:`BUFFER_BLOCKS` blocks drawn from its shard of the shuffled block list,
    shuffles the buffer, and yields windows from it. Every batch then draws from up to 64
    different (RBP, label) pairs while the reads stay sequential.

    This is weaker than true global shuffling: two windows from one block land in nearby
    batches more often than chance. For an epoch of 9,844 batches over 63 RBPs that is a
    minor correlation, and it buys the 8x that decides whether the run fits in a day.

    Call :meth:`set_epoch` before each epoch, or every epoch replays one order.
    """

    def __init__(
        self,
        paths: list[Path],
        labels_per_file: list[float],
        rbp_per_file: list[int],
        rows_per_file: list[int],
        block: int = BLOCK,
        buffer_blocks: int = BUFFER_BLOCKS,
        seed: int = 0,
    ) -> None:
        self.paths = paths
        self.block = block
        self.buffer_blocks = buffer_blocks
        self.seed = seed
        # Shared memory, not a plain int: with persistent_workers the worker processes are
        # forked once and keep their own copy of the dataset, so assigning to an attribute
        # in the parent would never reach them and every epoch would silently replay the
        # first epoch's order. A shared tensor is visible to all of them.
        self._epoch = torch.zeros(1, dtype=torch.long).share_memory_()
        # (file index, first row, row count) for every block of every file.
        self.blocks: list[tuple[int, int, int]] = []
        for fi, n in enumerate(rows_per_file):
            for start in range(0, n, block):
                self.blocks.append((fi, start, min(block, n - start)))
        self.labels_per_file = labels_per_file
        self.rbp_per_file = rbp_per_file
        self.n_rows = sum(rows_per_file)

    def set_epoch(self, epoch: int) -> None:
        """Change the shuffling order for the coming epoch, workers included."""
        self._epoch.fill_(int(epoch))

    @property
    def epoch(self) -> int:
        return int(self._epoch.item())

    def __len__(self) -> int:
        return self.n_rows

    def plan(self, wid: int, nw: int):
        """Yield, per buffer of worker ``wid`` of ``nw``, its blocks and their row order.

        Each item is ``(blocks, perm)``: the ``(file, first row, count)`` blocks the buffer
        reads, and a permutation of their concatenated rows, which is the order the rows are
        emitted in. This is the whole of the shuffling; :meth:`__iter__` only adds the reads,
        so :class:`ScoringOrder` can replay the order without touching the cache.
        """
        order = np.random.default_rng([self.seed, self.epoch]).permutation(len(self.blocks))
        mine = order[wid::nw]
        rng = np.random.default_rng([self.seed, self.epoch, wid])
        for pos in range(0, len(mine), self.buffer_blocks):
            blocks = [self.blocks[b] for b in mine[pos : pos + self.buffer_blocks]]
            yield blocks, rng.permutation(sum(count for _, _, count in blocks))

    def __iter__(self):
        info = torch.utils.data.get_worker_info()
        wid, nw = (info.id, info.num_workers) if info else (0, 1)

        import h5py

        handles: dict[int, h5py.File] = {}

        def dataset(fi: int):
            h = handles.get(fi)
            if h is None:
                h = h5py.File(self.paths[fi], "r")
                handles[fi] = h
            return h["combined_features"]

        try:
            for chunk, perm in self.plan(wid, nw):
                # Kept as a list of per-block arrays, deliberately not concatenated. A
                # concatenate would hold the blocks and their copy at the same time,
                # doubling the peak for no benefit: shuffling needs an order, not
                # contiguous memory, so the order is a permutation of (block, row) pairs.
                xs = []
                meta = []
                for fi, start, count in chunk:
                    xs.append(dataset(fi)[start : start + count])
                    meta.append((self.labels_per_file[fi], self.rbp_per_file[fi]))
                pairs = [(bi, ri) for bi, a in enumerate(xs) for ri in range(len(a))]
                for k in perm:
                    bi, ri = pairs[k]
                    label, rbp = meta[bi]
                    yield (
                        torch.from_numpy(np.ascontiguousarray(xs[bi][ri])),
                        torch.tensor(label, dtype=torch.float32),
                        torch.tensor(rbp, dtype=torch.int64),
                    )
                del xs, meta, pairs
        finally:
            for h in handles.values():
                h.close()


class ScoringOrder(BlockShuffleDataset):
    """The windows of a :class:`BlockShuffleDataset`, as ``(file, row)`` instead of features.

    Same blocks, same :meth:`~BlockShuffleDataset.plan`, so through the same DataLoader it
    yields windows in exactly the order the real dataset does, without opening the cache.
    ``heldout_predictions.npz`` stores scores by position only; this recovers which window
    each position was (see ``scripts/music/align_predictions.py``).
    """

    @classmethod
    def of(cls, ds: BlockShuffleDataset) -> ScoringOrder:
        """The order of ``ds``, at its current epoch."""
        rows = [0] * len(ds.paths)
        for fi, start, count in ds.blocks:
            rows[fi] = max(rows[fi], start + count)
        order = cls(
            ds.paths, ds.labels_per_file, ds.rbp_per_file, rows, ds.block, ds.buffer_blocks, ds.seed
        )
        order.set_epoch(ds.epoch)
        return order

    def __iter__(self):
        info = torch.utils.data.get_worker_info()
        wid, nw = (info.id, info.num_workers) if info else (0, 1)
        for chunk, perm in self.plan(wid, nw):
            pairs = [(fi, start + r) for fi, start, count in chunk for r in range(count)]
            for k in perm:
                yield torch.tensor(pairs[k], dtype=torch.int64)


def load_split_blocks(
    root: Path,
    rbps: list[str],
    rbp_index: dict[str, int],
    split: str,
    model: str = "RiNALMo",
    block: int = BLOCK,
    buffer_blocks: int = BUFFER_BLOCKS,
    seed: int = 0,
) -> BlockShuffleDataset:
    """Index one split for :class:`BlockShuffleDataset`.

    Reads only each file's metadata, exactly as :func:`load_split` does; the windows stay
    on disk.
    """
    import h5py

    paths: list[Path] = []
    labels: list[float] = []
    rbp_of: list[int] = []
    rows: list[int] = []
    shape: tuple[int, ...] | None = None

    for rbp in rbps:
        for label, y in (("positive", 1.0), ("negative", 0.0)):
            path = h5_path(root, rbp, split, label, model)
            if not path.exists():
                raise FileNotFoundError(
                    f"{path} is missing: run code/embed_rna.py --rbp {rbp} --split {split}"
                )
            with h5py.File(path, "r") as f:
                d = f["combined_features"]
                n, s = d.shape[0], tuple(d.shape[1:])
            if shape is None:
                shape = s
            elif s != shape:
                raise ValueError(f"{path} holds {s} features but earlier files hold {shape}")
            paths.append(path)
            labels.append(y)
            rbp_of.append(rbp_index[rbp])
            rows.append(n)

    ds = BlockShuffleDataset(paths, labels, rbp_of, rows, block, buffer_blocks, seed)
    LOG.info(
        "%s: %d windows over %d RBPs in %d files, %d blocks of %d, buffer %d blocks, features %s",
        split,
        len(ds),
        len(rbps),
        len(paths),
        len(ds.blocks),
        block,
        buffer_blocks,
        shape,
    )
    return ds


def make_block_loader(
    dataset: BlockShuffleDataset, batch_size: int, workers: int = 16, drop_last: bool = True
) -> DataLoader:
    """A DataLoader over :class:`BlockShuffleDataset`.

    No ``shuffle``: an iterable dataset does its own, inside each worker's buffer.
    ``persistent_workers`` keeps the h5 handles open between epochs, so ``set_epoch`` must
    be called on the dataset before each epoch for the order to change.

    ``drop_last`` must be off for validation. On training it costs a partial batch per
    worker; on validation it would silently drop those windows from the score, and the
    per-RBP metrics would be computed on a set that quietly differs from the one reported.
    """
    return DataLoader(
        dataset,
        batch_size=batch_size,
        num_workers=workers,
        pin_memory=True,
        drop_last=drop_last,
        persistent_workers=workers > 0,
        # 2, not 4: each queued batch is batch_size x 503 KB per worker, and pinning keeps
        # a second copy. At 16 workers and batch 256 that is 4.1 GB per unit of prefetch,
        # on top of the shuffle buffers.
        prefetch_factor=2 if workers > 0 else None,
    )


def make_loader(
    dataset: JointRnaDataset, batch_size: int, shuffle: bool, workers: int = 4
) -> DataLoader:
    """A DataLoader over ``dataset``.

    ``shuffle`` must be on for training: the dataset is built RBP by RBP, so in file
    order every batch would hold a single RBP and a single label, which defeats the point
    of a joint model and leaves ``BCEWithLogitsLoss`` with one class per step.

    Shuffling also makes every batch 64 random rows spread over 126 h5 files, so the
    reads are random, not sequential. ``persistent_workers`` keeps each worker's h5
    handles open between epochs instead of reopening 126 files per epoch, and
    ``prefetch_factor`` gives the workers a queue deep enough to hide the read latency
    behind the GPU step (measured 105 ms per step at batch 64).
    """
    return DataLoader(
        dataset,
        batch_size=batch_size,
        shuffle=shuffle,
        num_workers=workers,
        pin_memory=True,
        drop_last=shuffle,
        persistent_workers=workers > 0,
        prefetch_factor=4 if workers > 0 else None,
    )
