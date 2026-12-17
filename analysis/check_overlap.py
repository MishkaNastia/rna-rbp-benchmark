"""Count validation positives seen in the released CORAL training pairs (Appendix B.1)."""

import argparse
import csv
import sys
from pathlib import Path


def pairs(path):
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle):
            yield (
                (row["RNA_id"], row["Protein_id"]),
                (row["RNA_seqs"], row["Prot_seqs"]),
                int(row["labels"]),
            )


def overlap(root):
    csv.field_size_limit(sys.maxsize)
    released = root / "redundant_split/fold_1596"
    ids, sequences = set(), set()
    for split in ("train.csv", "val.csv"):
        for key, seq, label in pairs(released / split):
            if label == 1:
                ids.add(key)
            sequences.add(seq)
    for fold in (2161, 256):
        path = root / f"componentwise_splits_60_80/fold_{fold}/val.csv"
        total = by_id = by_sequence = 0
        for key, seq, label in pairs(path):
            if label == 1:
                total += 1
                by_id += key in ids
                by_sequence += seq in sequences
        yield fold, total, by_id, by_sequence


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("datasets", type=Path)
    writer = csv.writer(sys.stdout)
    writer.writerow(["fold", "positives", "matched_id_pairs", "matched_sequence_pairs"])
    writer.writerows(overlap(parser.parse_args().datasets))
