"""Write the RBP lists for the MuSIC joint-model experiment.

Lists built from the 63 RBPs of ``clip_processed/eCLIP_HepG2`` (all 63 have a ProtT5
embedding and all 63 are in the L201 window sets, so nothing is lost here):

``rbps_train63.txt``
    **The training set: all 63.** The train/val/test split is over *genes*, separately
    for every RBP, so training on all 63 and scoring on their test genes is already a
    clean evaluation -- no RBP has to be sacrificed for that.
``rbps_bench29.txt``
    The RBPs that can be compared with Michael's probes.
``rbps_train50.txt`` / ``rbps_heldout13.txt``
    An **optional second experiment**: hold 13 RBPs out of training entirely to measure
    generalisation to an RBP the model has never seen. Held-out RBPs are drawn only from
    **single-member name families**, so none has a same-family relative left in training
    (holding out HNRNPC while HNRNPA1 stays in would test nothing), and none is in
    ``rbps_bench29.txt``.

    This is **not** the main run. Holding 13 out costs 21% of the training RBPs *and*
    removes those 13 from both benchmark comparisons -- CORAL and Michael trained on
    them, so an untrained MuSIC scored against a trained competitor measures nothing.
    The unseen-RBP question is answered more cheaply by the shuffled-protein-embedding
    control (same data, each RBP given another RBP's embedding): if the score holds up,
    the model is ignoring RBP identity.

Two counts are easy to get wrong and are checked here.

Two counts are easy to get wrong, and are checked here:
``CDC40`` and ``SUGP2`` have CLIP data in Michael's tree but **no trained probes**, and
``DHX30``/``SUGP2``/``TBRG4``/``XPO5`` are absent from ``clip_processed`` (they exceed the
1024-residue ESM-2 limit Isaac applied for CORAL). So the benchmark set is 29, not 34.

The family key is a **gene-name prefix proxy, not sequence homology**. Refine it with
protein sequence identity before publishing the held-out number.
"""

from __future__ import annotations

import argparse
import os
import random
from pathlib import Path

# Paths, overridable so the script runs outside this lab's storage layout.
RNA_BENCHMARK_ROOT = os.environ.get(
    "RNA_BENCHMARK_ROOT", "/storage/research/dbmr_luisierlab/projects/rna_benchmark"
)
# Michael's probe trees: read only, never written to.
MICHAEL_DIR = os.environ.get(
    "MICHAEL_DIR", "/storage/research/dbmr_luisierlab/temp/mjopiti/rbpkit/datasets/eCLIP_HepG2"
)

#: Name prefixes treated as one family, longest-first so IGF2BP wins over IGF2.
FAMILY_PREFIXES = (
    "HNRNP",
    "IGF2BP",
    "SRSF",
    "U2AF",
    "CSTF2",
    "LARP",
    "SF3",
    "DDX",
    "RBM",
    "EIF",
    "NCBP",
    "RPS",
    "TRA2",
    "PCBP",
    "LSM",
    "CPSF",
)

#: Number of RBPs held out of training.
N_HELD_OUT = 13


def family(rbp: str) -> str:
    """Return the family key of ``rbp``: a known prefix, else the name itself."""
    for prefix in FAMILY_PREFIXES:
        if rbp.startswith(prefix):
            return prefix
    return rbp


def michael_benchmarkable(michael_dir: Path, hepg2: set[str]) -> list[str]:
    """RBPs with both a trained probe in Michael's tree and data in ``hepg2``."""
    with_probes = {
        d.name
        for d in michael_dir.iterdir()
        if d.is_dir() and any((d / "probes").rglob("metrics.csv"))
    }
    return sorted(with_probes & hepg2)


def choose_held_out(candidates: list[str], n: int, seed: int) -> list[str]:
    """Pick ``n`` RBPs from families with a single member, so no homolog stays in training."""
    families: dict[str, list[str]] = {}
    for rbp in candidates:
        families.setdefault(family(rbp), []).append(rbp)
    singles = sorted(members[0] for members in families.values() if len(members) == 1)
    if len(singles) < n:
        raise ValueError(f"only {len(singles)} single-family candidates, need {n}")
    return sorted(random.Random(seed).sample(singles, n))


def main() -> None:
    """Build the three lists and write them to ``--out-dir``."""
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--clip-dir",
        type=Path,
        default=Path(RNA_BENCHMARK_ROOT) / "clip_processed",
    )
    ap.add_argument(
        "--michael-dir",
        type=Path,
        default=Path(MICHAEL_DIR),
        help="read only; never written to",
    )
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--seed", type=int, default=1, help="held-out sampling seed")
    args = ap.parse_args()

    hepg2 = {d.name for d in (args.clip_dir / "eCLIP_HepG2").iterdir() if d.is_dir()}
    bench = michael_benchmarkable(args.michael_dir, hepg2)
    held = choose_held_out(sorted(hepg2 - set(bench)), N_HELD_OUT, args.seed)
    train = sorted(hepg2 - set(held))

    assert not set(held) & set(bench), "a benchmark RBP must not be held out"
    assert set(bench) <= set(train), "every benchmark RBP must be in training"
    assert len(train) + len(held) == len(hepg2)
    for rbp in held:
        same = [t for t in train if family(t) == family(rbp)]
        assert not same, f"{rbp} has family members left in training: {same}"

    everything = sorted(hepg2)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    for name, rbps in (
        (f"rbps_train{len(everything)}.txt", everything),  # the main run
        (f"rbps_bench{len(bench)}.txt", bench),
        (f"rbps_train{len(train)}.txt", train),  # optional held-out experiment
        (f"rbps_heldout{len(held)}.txt", held),
    ):
        (args.out_dir / name).write_text("\n".join(rbps) + "\n")
        print(f"{name:24s} {len(rbps):3d}  {' '.join(rbps)}")
    print(f"\nmain run: train on all {len(everything)}, benchmark on {len(bench)}")
    print(f"optional: train on {len(train)}, hold out {len(held)}")


if __name__ == "__main__":
    main()
