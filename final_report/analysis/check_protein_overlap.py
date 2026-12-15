"""Overlap between CORAL component-wise fold 256 and the data behind the released checkpoint.

The released checkpoint (coral-epoch-9) was trained on redundant fold 1596 with its
train.csv and val.csv combined (see coral/README.md). Our frozen protein states come
from that checkpoint's LoRA-adapted ESM-2. This script counts how many fold-256 rows
reuse identical (RNA, protein) sequence pairs from fold 1596, and how many eCLIP
RBP protein sequences occur in those CORAL pairs.

Run on Ubelix (data live there; writes rbp_overlap_flags.csv to the current directory):
  python analysis/check_protein_overlap.py <coral/data/datasets> [rbp_proteins_esm2_input.fasta] [eclip_rbp_list.txt]
"""
import csv
import sys
from pathlib import Path

csv.field_size_limit(10**9)


def load(path):
    with open(path) as handle:
        return list(csv.DictReader(handle))


def pair_overlap(rows, released_pairs, name):
    positives = sum(r["labels"] == "1" for r in rows)
    seen = [r for r in rows if (r["RNA_seqs"], r["Prot_seqs"]) in released_pairs]
    seen_pos = sum(r["labels"] == "1" for r in seen)
    same_label = sum(r["labels"] in released_pairs[(r["RNA_seqs"], r["Prot_seqs"])] for r in seen)
    print(f"{name}: {len(rows)} rows ({positives} positive); identical (RNA, protein) pair in fold 1596: "
          f"{len(seen)} rows ({seen_pos}/{positives} positives), same label in {same_label}")


def main(root, fasta=None, rbp_list=None):
    root = Path(root)
    val = load(root / "componentwise_splits_60_80/fold_256/val.csv")
    train = load(root / "componentwise_splits_60_80/fold_256/train.csv")
    released = load(root / "redundant_split/fold_1596/train.csv") + load(root / "redundant_split/fold_1596/val.csv")
    released_pairs = {}
    for row in released:
        released_pairs.setdefault((row["RNA_seqs"], row["Prot_seqs"]), set()).add(row["labels"])
    pair_overlap(val, released_pairs, "fold-256 val")
    pair_overlap(train, released_pairs, "fold-256 train")
    released_prots = {r["Prot_seqs"] for r in released}
    val_prots = {r["Prot_seqs"] for r in val}
    train_prots = {r["Prot_seqs"] for r in train}
    print(f"fold-256 val proteins: {len(val_prots)}, also in fold 1596: {len(val_prots & released_prots)}")

    if fasta and rbp_list:
        seqs, current = {}, None
        for line in open(fasta):
            line = line.strip()
            if line.startswith(">"):
                current = line[1:].split("|")[0]
                seqs[current] = ""
            else:
                seqs[current] += line
        rbps = [r for r in open(rbp_list).read().split() if r in seqs]
        with open(Path("rbp_overlap_flags.csv"), "w") as handle:
            handle.write("rbp,in_fold1596,in_fold256_train,in_fold256_val\n")
            for r in sorted(rbps):
                handle.write(f"{r},{int(seqs[r] in released_prots)},{int(seqs[r] in train_prots)},{int(seqs[r] in val_prots)}\n")
        print(f"eCLIP RBPs with a sequence: {len(rbps)}; identical sequence in fold-1596 pairs: "
              f"{sum(seqs[r] in released_prots for r in rbps)}; in fold-256 train: "
              f"{sum(seqs[r] in train_prots for r in rbps)}; in fold-256 val: "
              f"{sum(seqs[r] in val_prots for r in rbps)}")


if __name__ == "__main__":
    main(*sys.argv[1:4])
