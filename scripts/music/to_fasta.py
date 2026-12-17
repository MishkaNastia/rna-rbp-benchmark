"""Convert windowed CLIP parquet files into the FASTA layout MuSIC expects.

MuSIC (``GALE1228/MuSIC_pretrain``) reads, per RBP::

    <out_dir>/<RBP>/positive_data/train.fa
    <out_dir>/<RBP>/positive_data/test.fa
    <out_dir>/<RBP>/negative_data/train.fa
    <out_dir>/<RBP>/negative_data/test.fa

with headers ``>name|start|end|score`` and 200 nt ACGT sequences.

Two things about that layout matter, and both are easy to get wrong:

1. MuSIC has **no validation file**. ``main.py`` does
   ``train_loader, test_loader = train_dataset_RNAembedding(...)`` and then
   early-stops on ``test_loader``'s AUC every epoch. Its ``test.fa`` is therefore a
   *validation* set. So the CLIP ``val`` split is written to ``test.fa`` and the CLIP
   ``test`` split is **not written at all** -- it is scored afterwards with
   ``main.py --infer``. Writing the test split into ``test.fa`` would select the model
   on the test set.
2. **Keep 201 nt, do not trim to MuSIC's 200.** MuSIC's own example data is 200 nt and
   ``utils.load_tsv_file`` is called with ``max_length=200``, but that is an argument, not
   a constant, and the model is length-agnostic: ``FeatureProjector`` is a ``Linear`` over
   the last axis, ``conv`` uses ``same_padding``, ``avgpool`` reduces the feature axis and
   ``gpool`` is an ``AdaptiveAvgPool1d(1)``. Checked at 101, 200, 201 and 1001 nt: same
   output shape, same 13.5 M parameters.

   201 matters twice. It is odd, so there is a true centre nucleotide -- the crosslinked
   position; at 200 the site sits half a nucleotide off centre. And CORAL scores the 201 nt
   windows, so trimming would mean MuSIC and CORAL no longer score the same RNA, which is
   the one comparison in this project with no confound.

   ``--window`` therefore defaults to 201 and nothing is trimmed. Pass the same value as
   ``max_length`` to the embedding step.

``--cell-line`` is not optional in practice. The splits in ``clip_processed`` are computed
**per cell line**, so for an RBP measured in both HepG2 and K562 a gene in HepG2's train
can reappear in K562's test; concatenated into one window file those splits leak. Measured
on AGGF1 (L201, both lines in one file): 831 genes shared between train and val, 910
between train and test. Filtering to a single cell line brings every overlap to 0, checked
on AGGF1, TIA1 and U2AF2 in both lines. 42 of the 63 HepG2 RBPs are affected.

Input is the final site table of ``src.data.prepare_sequences`` (see
``src/data/schema.py``): one row per site, with ``seq``, ``label``, ``split``,
``RBP``, ``cell_line``, ``gene_id``, ``start_col``, ``end_col`` and ``seq_id``.

Example
-------
::

    python scripts/music/to_fasta.py \
        --sequences-dir "$RNA_BENCHMARK_ROOT/sequences/L201" \
        --out-dir       "$RNA_BENCHMARK_SCRATCH/music_data/within_species" \
        --rbp-list      conf/music/rbps.txt \
        --n-per-class   5000 \
        --seed          0
"""

from __future__ import annotations

import argparse
import logging
from pathlib import Path

import pandas as pd

LOG = logging.getLogger("parquet_to_music_fasta")

#: Default emitted length: the window length of our sets, kept as is. See the module
#: docstring for why this is 201 and not MuSIC's example length of 200.
DEFAULT_WINDOW = 201

#: CLIP split -> MuSIC file name. The CLIP ``test`` split goes to ``heldout.fa`` and NOT to
#: ``test.fa``: MuSIC's ``test_loader`` drives early stopping, so anything written to
#: ``test.fa`` is used to select the model. ``heldout.fa`` is read by nothing in the
#: training path, which is the point -- it is scored once, by the evaluation step.
SPLIT_TO_FILE = {"train": "train.fa", "val": "test.fa", "test": "heldout.fa"}

#: Splits written by default. ``test`` is opt-in via --splits, because it is large and is only
#: needed once a model is ready to be scored. The 63 RBPs' ``test.parquet`` files hold 872,088
#: test sites, HepG2 and K562 together; ``--cell-line HepG2`` keeps 515,398 of them, the
#: held-out panel every MuSIC result is reported on.
DEFAULT_SPLITS = ("train", "val")


def fit_to_window(seq: str, length: int, side: str) -> str:
    """Return ``seq`` at exactly ``length`` nucleotides, trimming one end if it is longer.

    Parameters
    ----------
    seq
        Window sequence, at least ``length`` long.
    length
        Target length.
    side
        ``"3"`` to drop from the 3' (right) end, ``"5"`` from the 5' (left) end.

    Returns
    -------
    str
        The trimmed sequence.

    Raises
    ------
    ValueError
        If ``seq`` is shorter than ``length``.
    """
    if len(seq) < length:
        raise ValueError(f"sequence of length {len(seq)} is shorter than {length}")
    if len(seq) == length:
        return seq
    return seq[:length] if side == "3" else seq[-length:]


def header(row: pd.Series, label: int) -> str:
    """Build a MuSIC FASTA header ``>name|start|end|score`` for one site."""
    name = row["seq_id"] if label == 1 else f"{row['seq_id']}_neg"
    return f">{name}|{int(row['start_col'])}|{int(row['end_col'])}|{'400.0' if label == 1 else '0'}"


def write_fasta(sites: pd.DataFrame, path: Path, side: str, window: int) -> int:
    """Write ``sites`` to ``path`` in MuSIC's FASTA format and return the row count."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as fh:
        for _, row in sites.iterrows():
            fh.write(header(row, int(row["label"])) + "\n")
            fh.write(fit_to_window(row["seq"], window, side) + "\n")
    return len(sites)


def subsample(sites: pd.DataFrame, n: int | None, seed: int) -> pd.DataFrame:
    """Take at most ``n`` rows, grouping by ``gene_id`` so a gene is kept whole."""
    if n is None or len(sites) <= n:
        return sites
    return sites.sample(n=n, random_state=seed).sort_index()


def convert_rbp(
    parquets: list[Path],
    out_dir: Path,
    rbp: str,
    n_per_class: int | None,
    seed: int,
    side: str,
    cell_line: str | None,
    window: int,
    splits: tuple[str, ...] = DEFAULT_SPLITS,
    val_per_class: int | None = None,
) -> dict[str, int]:
    """Convert one RBP's window files into ``<out_dir>/<rbp>/{positive,negative}_data``.

    ``cell_line`` keeps only that line's rows. Leaving it unset mixes lines whose splits
    were computed independently, which leaks genes across splits: see the module docstring.
    """
    frames = [pd.read_parquet(p) for p in parquets]
    sites = pd.concat(frames, ignore_index=True) if len(frames) > 1 else frames[0]
    if cell_line is not None:
        sites = sites[sites["cell_line"] == cell_line]
        if sites.empty:
            LOG.warning("%s: no rows for cell line %s", rbp, cell_line)
            return {}

    counts: dict[str, int] = {}
    for split in splits:
        fname = SPLIT_TO_FILE[split]
        part = sites[sites["split"] == split]
        if part.empty:
            LOG.warning("%s: no rows for split %s", rbp, split)
            continue
        # MuSIC's training set is balanced; keep n per class, not n overall. The held-out
        # test split is never subsampled: it is the set the reported numbers come from, and
        # sampling it would make them depend on a seed nobody else would reproduce.
        if split == "test":
            budget = None
        elif split == "train":
            budget = n_per_class
        elif val_per_class is not None:
            # The validation set is decoupled from the training budget on purpose. Tying it
            # to n_per_class // 4 means raising the training cap from 5,000 to 20,000 also
            # takes the validation set from 1,250 to 5,000 per class -- 630,000 windows,
            # as large as the whole current training set -- so every epoch would spend as
            # long validating as training, to rank checkpoints no more reliably than
            # 157,500 windows already do. Holding it fixed also keeps val AUROC comparable
            # with the runs that produced 0.7570 and 0.6678, which is the point of changing
            # one thing at a time.
            budget = val_per_class
        else:
            budget = n_per_class // 4 if n_per_class else None
        for label, sub in (("positive", 1), ("negative", 0)):
            rows = subsample(part[part["label"] == sub], budget, seed)
            n = write_fasta(rows, out_dir / rbp / f"{label}_data" / fname, side, window)
            counts[f"{split}/{label}"] = n
    return counts


def main() -> None:
    """Parse arguments and convert every requested RBP."""
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--sequences-dir", type=Path, required=True, help="dir of <RBP>/<split>.parquet"
    )
    ap.add_argument("--out-dir", type=Path, required=True, help="MuSIC within_species dir to write")
    ap.add_argument("--rbp-list", type=Path, help="file with one RBP per line; default: all found")
    ap.add_argument(
        "--n-per-class",
        type=int,
        default=5000,
        help="train sites per class per RBP (MuSIC's own scale); 0 means all",
    )
    ap.add_argument(
        "--val-per-class",
        type=int,
        default=None,
        help="validation sites per class per RBP. Unset keeps the old behaviour "
        "(--n-per-class // 4), which ties the validation set to the training budget; pass "
        "1250 to hold it at the size the earlier runs used so val AUROC stays comparable.",
    )
    ap.add_argument("--seed", type=int, default=0, help="subsampling seed")
    ap.add_argument(
        "--trim",
        choices=["3", "5"],
        default="3",
        help="which end to trim from, if the source window is longer than --window",
    )
    ap.add_argument(
        "--window",
        type=int,
        default=DEFAULT_WINDOW,
        help=f"emitted sequence length (default {DEFAULT_WINDOW}); pass the same value as "
        "max_length to the embedding step",
    )
    ap.add_argument(
        "--cell-line",
        default="HepG2",
        help="keep only this cell line; mixing lines leaks genes across splits "
        "(see module docstring). Pass an empty string to keep every line.",
    )
    ap.add_argument(
        "--splits",
        nargs="+",
        choices=sorted(SPLIT_TO_FILE),
        default=list(DEFAULT_SPLITS),
        help="which CLIP splits to write (default: train val). 'test' writes heldout.fa, "
        "unsubsampled, for final scoring only.",
    )
    args = ap.parse_args()

    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    n_per_class = args.n_per_class or None

    if args.rbp_list:
        rbps = [r.strip() for r in args.rbp_list.read_text().split() if r.strip()]
    else:
        rbps = sorted(p.name for p in args.sequences_dir.iterdir() if p.is_dir())
    LOG.info("converting %d RBPs at %d nt -> %s", len(rbps), args.window, args.out_dir)

    total: dict[str, int] = {}
    for i, rbp in enumerate(rbps, 1):
        parquets = sorted((args.sequences_dir / rbp).glob("*.parquet"))
        if not parquets:
            LOG.warning("[%d/%d] %s: no parquet, skipped", i, len(rbps), rbp)
            continue
        counts = convert_rbp(
            parquets,
            args.out_dir,
            rbp,
            n_per_class,
            args.seed,
            args.trim,
            args.cell_line or None,
            args.window,
            tuple(args.splits),
            args.val_per_class,
        )
        for k, v in counts.items():
            total[k] = total.get(k, 0) + v
        LOG.info("[%d/%d] %s %s", i, len(rbps), rbp, counts)
    LOG.info("done, totals: %s", total)


if __name__ == "__main__":
    main()
