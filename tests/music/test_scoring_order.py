"""ScoringOrder replays BlockShuffleDataset's order without reading the cache."""

import pytest

torch = pytest.importorskip("torch")
h5py = pytest.importorskip("h5py")
import numpy as np

from src.music.data import BlockShuffleDataset, ScoringOrder, make_block_loader

ROWS = [70, 5, 131, 64, 1, 40]  # partial last blocks, a file smaller than a block


def tiny_cache(tmp_path):
    """One h5 per file whose row r of file f holds the value f * 1000 + r everywhere."""
    paths = []
    for f, n in enumerate(ROWS):
        p = tmp_path / f"f{f}.h5"
        with h5py.File(p, "w") as h:
            x = (f * 1000 + np.arange(n, dtype=np.float32))[:, None, None]
            h["combined_features"] = np.broadcast_to(x, (n, 3, 2)).copy()
        paths.append(p)
    return paths


@pytest.mark.parametrize("workers,buffer", [(0, 1), (3, 1), (3, 2), (4, 64)])
def test_order_matches_the_real_reads(tmp_path, workers, buffer):
    paths = tiny_cache(tmp_path)
    labels = [float(i % 2) for i in range(len(ROWS))]
    rbps = [i // 2 for i in range(len(ROWS))]
    ds = BlockShuffleDataset(paths, labels, rbps, ROWS, block=16, buffer_blocks=buffer, seed=0)
    ds.set_epoch(2)

    real = torch.cat([x[:, 0, 0] for x, _, _ in make_block_loader(ds, 7, workers, False)])
    idx = torch.cat(list(make_block_loader(ScoringOrder.of(ds), 7, workers, False)))

    assert len(real) == len(idx) == sum(ROWS)
    assert torch.equal(real.long(), idx[:, 0] * 1000 + idx[:, 1])
    # every window exactly once
    assert len({tuple(r) for r in idx.tolist()}) == sum(ROWS)
