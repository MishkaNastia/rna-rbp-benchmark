#!/usr/bin/env python3
"""Install the versioned frozen-RNA-FM overlay into an external CORAL clone."""

from __future__ import annotations

import argparse
import shutil
from pathlib import Path


OVERLAY = Path(__file__).with_name("rna_fm_overlay")
FILES = (
    "environment_rna_fm.yml",
    "jobs/setup_rna_fm_coral_ubelix.sbatch",
    "jobs/cache_rna_fm_coral_proteins.sbatch",
    "jobs/train_rna_fm_coral.sbatch",
    "scripts/cache_finetuned_protein_embeddings.py",
    "scripts/train_rna_fm.py",
    "src/coral/long_rna.py",
    "src/coral/rna_fm.py",
    "src/coral/rna_fm_data.py",
    "src/coral/rna_fm_hf.py",
    "src/coral/rna_fm_model.py",
)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--coral-repo", type=Path, required=True)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    if not (args.coral_repo / "src" / "coral" / "model.py").is_file():
        raise ValueError(f"--coral-repo is not a CORAL checkout: {args.coral_repo}")
    for relative in FILES:
        source = OVERLAY / relative
        destination = args.coral_repo / relative
        if args.dry_run:
            print(f"would install {relative}")
            continue
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, destination)
        print(f"installed {relative}")


if __name__ == "__main__":
    main()
