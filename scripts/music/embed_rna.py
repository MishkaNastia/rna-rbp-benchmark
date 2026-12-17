"""Generate the RNAfold annotation and RiNALMo h5 cache for one RBP.

Replaces the embedding half of ``utils.train_dataset_RNAembedding`` /
``validation_dataset_RNAembedding`` with two changes, and nothing else:

**1. ``max_length`` is 201, not 200.** Upstream hard-codes ``max_length=200`` at its call
sites because its own data is 200 nt. It is only an argument, and the model is
length-agnostic (``AdaptiveAvgPool1d``; checked at 101/200/201/1001 nt). Our windows are
201 nt, which is odd so the crosslinked site is the true centre nucleotide, and it is what
CORAL scores.

**2. RiNALMo is called in batches.** ``utils.load_tsv_file`` does
``embedder.embed([seq])`` -- one sequence per forward pass -- although
``RiNALMo_Embedder.embed`` accepts a list. Measured on an RTX 4090: **38.6 seq/s at batch 1
vs 232.3 seq/s at batch 32**, a 6x difference, for 3.7 vs 4.0 GB of VRAM. Over the 787,500
windows of the 63-RBP set that is 5.6 h against 1.0 h. Throughput is flat past batch 32.

The trim/pad and structure encoding are upstream's, unchanged: if the embedding comes back
longer than ``max_length`` (RiNALMo may add CLS/EOS tokens) the excess is removed
symmetrically from both ends, otherwise it is zero-padded at the 3' end. The observed
length is logged once per file so that assumption stays visible.

Output, exactly where MuSIC expects it::

    <root>/<RBP>/<positive|negative>_data/<train|test>_annotation.tsv
    <root>/<RBP>/<positive|negative>_data/<train|test>_RiNALMo_rnaembedding.h5

Note that in MuSIC's layout the file stem ``test`` holds our **validation** split; see
``src/music/data.py``.
"""

from __future__ import annotations

import argparse
import logging
import sys
import time
from collections.abc import Callable
from pathlib import Path
from typing import TYPE_CHECKING

import h5py
import numpy as np
import pandas as pd
import torch

if TYPE_CHECKING:  # only importable with the MuSIC tree on sys.path
    from train_code.rna_embedding_RiNALMo import RiNALMo_Embedder

LOG = logging.getLogger("embed_rna")

#: RiNALMo's hidden size; the h5 stores this plus 2 structure channels.
EMBED_DIM = 1280

#: MuSIC file stem per CLIP split.
#: split -> FASTA/h5 stem. ``test`` is the held-out set and lives in ``heldout.fa``, not
#: ``test.fa``: ``test.fa`` holds the CLIP *val* split, which MuSIC uses for early
#: stopping. See parquet_to_music_fasta.py.
SPLIT_STEM = {"train": "train", "val": "test", "test": "heldout"}


def fit_length(embedding: np.ndarray, max_length: int) -> np.ndarray:
    """Trim symmetrically or zero-pad ``embedding`` to ``max_length`` rows.

    Upstream's logic, kept as is: a longer embedding loses ``(L - max_length) // 2`` rows
    at the 5' end and the rest at the 3' end, which is what strips RiNALMo's CLS and EOS
    tokens when it returns ``L + 2`` rows.
    """
    length = embedding.shape[0]
    if length > max_length:
        extra = length - max_length
        left = extra // 2
        return embedding[left : length - (extra - left), :]
    if length < max_length:
        pad = np.zeros((max_length - length, embedding.shape[1]), dtype=np.float32)
        return np.vstack([embedding, pad])
    return embedding


def embed_file(
    tsv: Path,
    out_h5: Path,
    embedder: RiNALMo_Embedder,
    max_length: int,
    batch_size: int,
    convert_structure: Callable[[str, int], np.ndarray],
    dtype: np.dtype = np.float16,
) -> int:
    """Embed every row of ``tsv`` into ``out_h5``; returns the number of sequences."""
    df = pd.read_csv(tsv, sep="\t", header=None)
    names = df.iloc[:, 0].astype(str).tolist()
    seqs = [s.replace("T", "U") for s in df.iloc[:, 1].astype(str)]
    structures = df.iloc[:, 2].astype(str).tolist()
    LOG.info(
        "%s: %d sequences, lengths %d-%d",
        tsv.name,
        len(seqs),
        min(map(len, seqs)),
        max(map(len, seqs)),
    )

    out_h5.parent.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    logged = False
    with h5py.File(out_h5, "w") as h5f:
        name_ds = h5f.create_dataset("rna_names", shape=(len(seqs),), dtype="S200")
        feat_ds = h5f.create_dataset(
            "combined_features",
            shape=(len(seqs), max_length, EMBED_DIM + 2),
            dtype=dtype,
            # One window per chunk. The obvious choice here is a chunk of many windows,
            # because writing is sequential -- and that is what this was, (64, L, D) =
            # 31.5 MB. It is the wrong choice, badly: training reads windows in shuffled
            # order, and a chunk is HDF5's I/O unit, so fetching one 503 KB window made it
            # handle the whole 31.5 MB chunk, a ~64x read amplification. Measured on one
            # file: 25.6 random rows/s cold with the large chunk, and 173 vs 1106 rows/s
            # comparing the two warm -- a 6.4x difference that made the epoch I/O-bound
            # (throughput scaled with worker count and ignored batch size entirely, while
            # an H100 sat at 7.8 of 95 GB). A chunk of exactly one window means a random
            # row touches exactly one chunk. Sequential writes stay fast: 890 MB/s.
            chunks=(1, max_length, EMBED_DIM + 2),
        )
        for start in range(0, len(seqs), batch_size):
            chunk = slice(start, start + batch_size)
            with torch.no_grad():
                out = embedder.embed(seqs[chunk]).cpu().numpy()
            if not logged:
                LOG.info(
                    "RiNALMo returns %d rows for a %d nt sequence -> %s to %d",
                    out.shape[1],
                    len(seqs[start]),
                    "trimmed"
                    if out.shape[1] > max_length
                    else ("padded" if out.shape[1] < max_length else "kept"),
                    max_length,
                )
                logged = True

            block = np.empty((out.shape[0], max_length, EMBED_DIM + 2), dtype=dtype)
            for j in range(out.shape[0]):
                emb = fit_length(out[j].astype(np.float32), max_length)
                stru = convert_structure(structures[start + j], max_length).T
                block[j] = np.concatenate((emb, stru), axis=1).astype(dtype)

            feat_ds[chunk] = block
            name_ds[chunk] = [n.encode()[:200] for n in names[chunk]]
            if start % (batch_size * 20) == 0:
                done = min(start + batch_size, len(seqs))
                LOG.info("  %d/%d  %.1f seq/s", done, len(seqs), done / (time.time() - t0))
        h5f.flush()

    dt = time.time() - t0
    LOG.info(
        "%s: %d sequences in %.0fs = %.1f seq/s, %.1f GB",
        out_h5.name,
        len(seqs),
        dt,
        len(seqs) / dt,
        out_h5.stat().st_size / 2**30,
    )
    return len(seqs)


def main() -> None:
    """Fold and embed one RBP's positive and negative files for one split."""
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--music-dir",
        type=Path,
        default=Path(__file__).resolve().parents[2] / "external" / "music",
        help="the vendored MuSIC_pretrain code (default: external/music)",
    )
    ap.add_argument(
        "--data-root", type=Path, required=True, help="dir of <RBP>/{positive,negative}_data"
    )
    ap.add_argument("--rbp", required=True)
    ap.add_argument("--split", required=True, choices=["train", "val", "test"])
    ap.add_argument("--weights", type=Path, required=True, help="rinalmo_giga_pretrained.pt")
    ap.add_argument("--max-length", type=int, default=201)
    ap.add_argument("--batch-size", type=int, default=32)
    ap.add_argument("--gpuid", type=int, default=0)
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument(
        "--dtype",
        default="float16",
        choices=["float16", "float32"],
        help="storage dtype of combined_features. Upstream writes float32, but at 201x1282 "
        "that is 1.03 MB per window, so the 787,500-window set would be 756 GiB; float16 "
        "halves it to 378 GiB and halves the I/O, which is what actually limits both "
        "writing the cache and reading it back every epoch. The loader casts to float32, "
        "so the model still trains in full precision and only the cached inputs are "
        "rounded (~3 decimal digits), which is below the noise of the features themselves.",
    )
    ap.add_argument(
        "--fold-only",
        action="store_true",
        help="run RNAfold and stop, leaving the embedding to a later GPU job. RNAfold is "
        "the slow half (13.2 seq/s on one core, ~16 min per RBP) and needs no GPU, while "
        "RiNALMo takes ~1 min per RBP at 232 seq/s; splitting them keeps a GPU from idling "
        "through the folding.",
    )
    args = ap.parse_args()

    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    sys.path.insert(0, str(args.music_dir))
    # Upstream only ships two wrappers, process_train_rnafold_data and
    # process_validation_rnafold_data, and each hardcodes its stem (tt="train" / tt="test")
    # and the annotation file it writes. Calling the validation one for the held-out split
    # folded test.fa and wrote test_annotation.tsv -- the early-stopping set, not the
    # held-out one (job 24875314, all 63 tasks). So the two primitives they are built from
    # are used directly instead, with the stem passed through.
    from data_gerenate.annotation_tools import process_rnafold_and_annotate, run_rnafold
    from data_gerenate.one_hot_encode_decode import convert_one_hot_str_2
    from train_code.rna_embedding_RiNALMo import RiNALMo_Embedder

    dtype = np.dtype(args.dtype)
    stem = SPLIT_STEM[args.split]
    targets = {
        label: (
            args.data_root / args.rbp / f"{label}_data" / f"{stem}_annotation.tsv",
            args.data_root / args.rbp / f"{label}_data" / f"{stem}_RiNALMo_rnaembedding.h5",
        )
        for label in ("positive", "negative")
    }

    if (
        not args.fold_only
        and all(h5.exists() and h5.stat().st_size > 0 for _, h5 in targets.values())
        and not args.overwrite
    ):
        LOG.info("%s %s: h5 already present, nothing to do", args.rbp, args.split)
        return

    # RNAfold writes the annotation for both labels at once, so call it once.
    if not all(tsv.exists() for tsv, _ in targets.values()):
        LOG.info("%s %s: folding with RNAfold", args.rbp, args.split)
        t0 = time.time()
        for label in ("positive", "negative"):
            result = run_rnafold(str(args.data_root), label, args.rbp, tt=stem)
            process_rnafold_and_annotate(
                result, f"{args.data_root}/{args.rbp}/{label}_data/{stem}_annotation.tsv"
            )
        LOG.info("RNAfold done in %.0fs", time.time() - t0)
    else:
        LOG.info("%s %s: annotation already present", args.rbp, args.split)

    if args.fold_only:
        for tsv, _ in targets.values():
            if not tsv.exists():
                raise FileNotFoundError(f"RNAfold did not produce {tsv}")
        LOG.info("%s %s: --fold-only, stopping before the embedding", args.rbp, args.split)
        return

    device = f"cuda:{args.gpuid}" if torch.cuda.is_available() else "cpu"
    LOG.info(
        "device %s, max_length %d, batch %d, dtype %s",
        device,
        args.max_length,
        args.batch_size,
        dtype,
    )
    embedder = RiNALMo_Embedder(model_path=str(args.weights), device=device)

    total = 0
    for label, (tsv, h5) in targets.items():
        if h5.exists() and h5.stat().st_size > 0 and not args.overwrite:
            LOG.info("%s: already done", h5.name)
            continue
        total += embed_file(
            tsv, h5, embedder, args.max_length, args.batch_size, convert_one_hot_str_2, dtype
        )
    LOG.info("%s %s: %d sequences embedded", args.rbp, args.split, total)


if __name__ == "__main__":
    main()
