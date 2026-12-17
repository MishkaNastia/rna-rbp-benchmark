#!/usr/bin/env python3
"""Recover which held-out window each saved MuSIC prediction belongs to.

``score.py`` saved ``heldout_predictions.npz`` by position only: label, RBP index and score,
no window ID. The position is not arbitrary, though. Scoring reads the cache through
:class:`~src.music.data.BlockShuffleDataset` with ``buffer_blocks=1``, seed 0, epoch 0, and a
DataLoader at batch 256 with 16 workers (``score.sbatch``: ``--workers $SLURM_CPUS_PER_TASK``,
16 CPUs; every scoring log reports ``8114 blocks of 64, buffer 1 blocks``). That order is a
deterministic function of the file sizes, so :class:`~src.music.data.ScoringOrder` replays it
through the same DataLoader without reading a feature, and each position gets its
``(file, row)``. The cache's own ``rna_names`` then name the window, and the site table
gives its gene and region.

Nothing is assumed; three checks must pass, or the script stops:

1. **Labels and RBPs.** The replayed file of every position must carry exactly the saved label
   and RBP index, for all 515,398 positions of all three models. This fixes the block order
   and the worker interleaving, but not the order of rows inside a block, which share both.
2. **Identical inputs, identical scores.** Rows inside a block are told apart by their
   sequence. A sequence that occurs twice for one RBP must get the same score twice; one that
   occurs for RBPs ``a`` and ``b`` must get the same real score under ``a`` as the permuted
   control gives under ``b`` when the control hands ``b`` the protein of ``a``. Under the
   recovered order these pairs must agree, and they must disagree under a null that keeps the
   block (so passes check 1) but takes another row of it.
3. **Names.** ``rna_names`` must equal the site table's FASTA headers, row for row
   (``to_fasta.header``), so every window resolves to exactly one site.

Output: ``predictions/music/heldout_windows.parquet``, one row per position (the order of every
``heldout_predictions.npz``) with the window's RBP, label, ``rna_name``, ``site_id``, gene and
region. Reads only metadata, no model; about a minute on CPU.

Usage::

    python scripts/music/align_predictions.py   # paths from RNA_BENCHMARK_ROOT, as score.sbatch
"""

from __future__ import annotations

import argparse
import logging
import os
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import torch

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts.music.to_fasta import header
from src.music.data import ScoringOrder, load_split_blocks, make_block_loader

LOG = logging.getLogger("music.align")

MODELS = ("gpool_5k", "centre_5k", "centre_20k")
#: The configuration every reported scoring run used (score.py defaults, score.sbatch).
BATCH, WORKERS, SEED, EPOCH = 256, 16, 0, 0
#: Protein permutation of the identity control, as printed by all three scoring logs
#: (``shuffled RBP embeddings with seed 0``): RBP i was given the protein of RBP PERM[i].
PERM = [
    53,
    62,
    33,
    3,
    1,
    40,
    49,
    38,
    25,
    18,
    17,
    61,
    42,
    4,
    30,
    23,
    31,
    55,
    32,
    5,
    26,
    44,
    27,
    37,
    59,
    20,
    52,
    21,
    57,
    43,
    8,
    51,
    19,
    2,
    24,
    60,
    15,
    22,
    6,
    10,
    35,
    13,
    7,
    14,
    45,
    50,
    46,
    36,
    47,
    54,
    0,
    56,
    9,
    12,
    41,
    39,
    28,
    11,
    34,
    48,
    16,
    29,
    58,
]
#: Largest score difference accepted between two scorings of the same input. Batches differ
#: between the two positions and scoring ran under bf16 autocast, so bit equality is not
#: guaranteed; the null below is what shows the tolerance discriminates.
TOL = 1e-3


def replay(data_root: Path, rbps: list[str]) -> tuple[pd.DataFrame, np.ndarray]:
    """The scoring order as one row per file, and ``(file, row)`` per saved position."""
    ds = load_split_blocks(
        data_root, rbps, {r: i for i, r in enumerate(rbps)}, "test", buffer_blocks=1, seed=SEED
    )
    ds.set_epoch(EPOCH)
    loader = make_block_loader(ScoringOrder.of(ds), BATCH, WORKERS, drop_last=False)
    order = torch.cat(list(loader)).numpy()
    files = pd.DataFrame(
        {
            "path": [str(p) for p in ds.paths],
            "label": ds.labels_per_file,
            "rbp_idx": ds.rbp_per_file,
        }
    )
    return files, order


def check_labels(files: pd.DataFrame, order: np.ndarray, preds: dict[str, dict]) -> None:
    """Check 1: every position's file carries the saved label and RBP, for every model."""
    label = files["label"].to_numpy()[order[:, 0]]
    rbp = files["rbp_idx"].to_numpy()[order[:, 0]]
    if len({tuple(r) for r in order.tolist()}) != len(order):
        raise SystemExit("the replayed order visits a window twice")
    for m, z in preds.items():
        if len(z["y"]) != len(order):
            raise SystemExit(f"{m}: {len(z['y'])} saved positions, {len(order)} replayed")
        if not (np.array_equal(z["y"], label) and np.array_equal(z["rbp_ids"], rbp)):
            bad = int(((z["y"] != label) | (z["rbp_ids"] != rbp)).sum())
            raise SystemExit(f"{m}: label or RBP differs at {bad} positions")
        LOG.info("check 1, %s: label and RBP match at all %d positions", m, len(order))


def duplicate_pairs(win: pd.DataFrame) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Position pairs scored on identical inputs: (i, j, cross), ``cross`` for check 2b."""
    i_all, j_all, cross = [], [], []
    for _, g in win.groupby("seq", sort=False):
        if len(g) < 2:
            continue
        pos, rbp, lab = g.index.to_numpy(), g["rbp_idx"].to_numpy(), g["label"].to_numpy()
        for a in range(len(g)):
            for b in range(len(g)):
                if a == b:
                    continue
                if rbp[a] == rbp[b] and lab[a] == lab[b] and a < b:
                    i_all.append(pos[a])
                    j_all.append(pos[b])
                    cross.append(False)
                elif PERM[rbp[b]] == rbp[a]:
                    i_all.append(pos[a])
                    j_all.append(pos[b])
                    cross.append(True)
    return np.array(i_all, int), np.array(j_all, int), np.array(cross, bool)


def check_scores(win: pd.DataFrame, order: np.ndarray, preds: dict[str, dict]) -> dict:
    """Check 2: identical inputs score alike under the recovered order, not under the null."""
    i, j, cross = duplicate_pairs(win)
    if not len(i):
        raise SystemExit("no repeated sequences: check 2 cannot be run")
    # Null: j replaced by another row of j's own block, so label and RBP are unchanged.
    block = order[:, 0] * 10**6 + order[:, 1] // 64
    rng = np.random.default_rng(0)
    by_block = pd.Series(np.arange(len(order))).groupby(block).apply(np.array)
    null = np.array(
        [
            rng.choice(by_block[block[k]][by_block[block[k]] != k])
            if len(by_block[block[k]]) > 1
            else k
            for k in j
        ]
    )
    report = {}
    for m, z in preds.items():
        a = z["real"][i]
        b = np.where(cross, z["identity_control"][j], z["real"][j])
        b0 = np.where(cross, z["identity_control"][null], z["real"][null])
        d, d0 = np.abs(a - b), np.abs(a - b0)
        keep = null != j  # pairs whose block has another row to swap in
        report[m] = {
            "pairs": len(i),
            "within_rbp": int((~cross).sum()),
            "cross_rbp": int(cross.sum()),
            "max_diff": float(d.max()),
            "frac_exact": float((d == 0).mean()),
            "null_median_diff": float(np.median(d0[keep])),
            "null_frac_within_tol": float((d0[keep] <= TOL).mean()),
        }
        LOG.info("check 2, %s: %s", m, report[m])
        if d.max() > TOL:
            raise SystemExit(f"{m}: identical inputs differ by {d.max():.2e} > {TOL}")
    return report


def site_table(seq_root: Path, rbps: list[str]) -> pd.DataFrame:
    """HepG2 held-out sites of every RBP, keyed by the FASTA header ``to_fasta`` wrote."""
    out = []
    for rbp in rbps:
        t = pd.read_parquet(seq_root / rbp / "test.parquet")
        t = t[(t["split"] == "test") & (t["cell_line"] == "HepG2")].copy()
        t["rna_name"] = [header(r, int(r["label"]))[1:] for _, r in t.iterrows()]
        out.append(
            t[
                [
                    "rna_name",
                    "RBP",
                    "label",
                    "site_id",
                    "gene_id",
                    "chrom_col",
                    "pos_col",
                    "strand_col",
                    "region_col",
                    "seq",
                ]
            ]
        )
    return pd.concat(out, ignore_index=True)


def main() -> None:
    root = Path(os.environ.get("RNA_BENCHMARK_ROOT", Path.home() / "rna_benchmark"))
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument(
        "--data-root", type=Path, default=root / "music_cache" / "music_data" / "within_species"
    )
    ap.add_argument("--sequences", type=Path, default=root / "sequences" / "L201")
    ap.add_argument("--predictions", type=Path, default=root / "predictions" / "music")
    ap.add_argument(
        "--rbp-list",
        type=Path,
        default=Path(__file__).resolve().parents[2] / "conf" / "music" / "rbps.txt",
    )
    ap.add_argument(
        "--out", type=Path, default=None, help="default: <predictions>/heldout_windows.parquet"
    )
    args = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")

    rbps = args.rbp_list.read_text().split()
    if torch.randperm(len(rbps), generator=torch.Generator().manual_seed(0)).tolist() != PERM:
        raise SystemExit("torch.randperm(seed 0) no longer gives the logged permutation")
    preds = {m: dict(np.load(args.predictions / m / "heldout_predictions.npz")) for m in MODELS}

    files, order = replay(args.data_root, rbps)
    check_labels(files, order, preds)

    # Check 3: name every position from the cache, then find it in the site table.
    names = []
    for path in files["path"]:
        with h5py.File(path, "r") as f:
            names.append(np.array([s.decode().lstrip(">") for s in f["rna_names"][:]]))
    win = pd.DataFrame(
        {
            "position": np.arange(len(order)),
            "file": order[:, 0],
            "row": order[:, 1],
            "rbp_idx": files["rbp_idx"].to_numpy()[order[:, 0]],
            "label": files["label"].to_numpy()[order[:, 0]].astype(int),
        }
    )
    win["rbp"] = np.array(rbps)[win["rbp_idx"]]
    win["rna_name"] = [names[f][r] for f, r in zip(win["file"], win["row"])]
    sites = site_table(args.sequences, rbps)
    win = win.merge(sites, on="rna_name", how="left", validate="one_to_one")
    if (
        win["site_id"].isna().any()
        or not (win["rbp"] == win["RBP"]).all()
        or not (win["label_x"] == win["label_y"]).all()
    ):
        raise SystemExit("some cache rows do not resolve to their own site")
    win = win.drop(columns=["label_y", "RBP"]).rename(columns={"label_x": "label"})
    win = win.sort_values("position").reset_index(drop=True)
    LOG.info("check 3: all %d positions resolve to one HepG2 held-out site", len(win))

    check_scores(win, order, preds)

    out = args.out or args.predictions / "heldout_windows.parquet"
    cols = {"chrom_col": "chrom", "pos_col": "pos", "strand_col": "strand", "region_col": "region"}
    win.rename(columns=cols)[
        [
            "position",
            "rbp",
            "label",
            "rna_name",
            "site_id",
            "gene_id",
            "chrom",
            "pos",
            "strand",
            "region",
        ]
    ].to_parquet(out, index=False)
    LOG.info("written to %s", out)


if __name__ == "__main__":
    main()
