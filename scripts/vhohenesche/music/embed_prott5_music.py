#!/usr/bin/env python3
"""Per-residue ProtT5-XL-UniRef50 embeddings of the RBPs, in the format used by MuSIC.

**This is the script that actually produced the 111 embeddings** (2026-12-02 23:38 UTC,
per their ``run.json``), and it is kept for that reason. The maintained, conventions-
following version of the same stage is ``src/embedding/prott5.py`` with
``conf/embedding/prott5.yaml`` and ``scripts/slurm/embed_prott5.sbatch``, written the
next day: Hydra-configured, no hard-coded paths, tested on CPU. **Use that one.** Both
write the same outputs and the same ``run.json`` schema; this copy exists so the
provenance of the embeddings in the lab store is not a file nobody can point at.

Reproduces MuSIC's RBP_embedding.py (https://github.com/GALE1228/MuSIC_pretrain):
  - model: Rostlab/prot_t5_xl_uniref50 (encoder only, full precision fp32)
  - rare amino acids U, Z, O, B -> X; residues separated by spaces
  - output per protein: matrix (L, 1024) = last_hidden_state without the final </s> token
  - one .npz per protein, named "<p_id>_protein_features.npz", array key = p_id
  - p_id = "HUMAN_<rbp_label>" (MuSIC convention, e.g. HUMAN_FUS)

The protein list is exactly the one in Isaac's metadata file (111 RBPs, no more,
no less), read from projects/rna_benchmark/protein_embedding_esm2raw/data/. The script stops if the FASTA and the metadata disagree.

Inputs are read-only. Every output goes to temp/vhohenesche/.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import torch
from transformers import T5EncoderModel, T5Tokenizer

ROOT = Path(os.environ.get("LAB_ROOT", "/storage/research/dbmr_luisierlab"))
# Shared lab copy of Isaac's protein list (read-only)
ISAAC_DATA = ROOT / "projects/rna_benchmark/protein_embedding_esm2raw/data"
VH = ROOT / "temp/vhohenesche"
# The ProtT5 weights moved out of temp/vhohenesche/models on 2026-12-16, to sit beside
# the embeddings they produce and next to where the other embedders are kept
# (protein_embedding/huggingface_cache, protein_embedding_esm2raw/huggingface_cache).
PROTT5_MODEL = ROOT / "projects/rna_benchmark/protein_embedding_prott5/model/prot_t5_xl_uniref50"


def read_fasta(path: Path) -> list[tuple[str, str]]:
    """Parse a FASTA file into (identifier, sequence) pairs.

    Parameters
    ----------
    path
        FASTA file to read.

    Returns
    -------
    list of tuple of str
        One ``(header, sequence)`` pair per record, in file order.
    """
    records, header, seq = [], None, []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(seq)))
            header, seq = line[1:], []
        else:
            seq.append(line.upper())
    if header is not None:
        records.append((header, "".join(seq)))
    return records


def main() -> None:
    """Embed every protein in the FASTA and write one .npz per RBP."""
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--fasta", type=Path, default=ISAAC_DATA / "rbp_proteins_esm2_input.fasta")
    p.add_argument(
        "--metadata", type=Path, default=ISAAC_DATA / "rbp_proteins_esm2_input_metadata.csv"
    )
    p.add_argument("--model", type=Path, default=PROTT5_MODEL)
    p.add_argument("--output-dir", type=Path, default=VH / "results/prott5_music")
    p.add_argument("--device", default=None, help="Default: cuda if available, else cpu.")
    args = p.parse_args()

    # --- Proteins: exactly the rbp_labels of the metadata file
    with args.metadata.open(newline="", encoding="utf-8") as fh:
        meta = list(csv.DictReader(fh))
    labels = [row["rbp_label"] for row in meta]
    seqs = {h.split("|")[0]: s for h, s in read_fasta(args.fasta)}
    if set(labels) != set(seqs) or len(labels) != len(seqs):
        raise SystemExit(
            f"FASTA and metadata disagree: only in metadata {sorted(set(labels) - set(seqs))}, "
            f"only in FASTA {sorted(set(seqs) - set(labels))}"
        )
    for row in meta:
        if int(row["sequence_length"]) != len(seqs[row["rbp_label"]]):
            raise SystemExit(f"Length mismatch for {row['rbp_label']}")

    # --- Model (same calls as MuSIC)
    device = torch.device(args.device or ("cuda:0" if torch.cuda.is_available() else "cpu"))
    print(f"Using device: {device}", flush=True)
    tokenizer = T5Tokenizer.from_pretrained(str(args.model), do_lower_case=False, legacy=False)
    model = T5EncoderModel.from_pretrained(str(args.model)).to(device).eval()

    emb_dir = args.output_dir / "embeddings"
    emb_dir.mkdir(parents=True, exist_ok=True)

    # MuSIC input table (p_id, protein)
    with (args.output_dir / "rbp_sequences.tsv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["p_id", "protein"])
        for lab in labels:
            w.writerow([f"HUMAN_{lab}", seqs[lab]])

    out_rows = []
    for i, row in enumerate(meta, 1):
        lab = row["rbp_label"]
        p_id = f"HUMAN_{lab}"
        out_file = emb_dir / f"{p_id}_protein_features.npz"
        if not out_file.exists():  # resumable, like MuSIC's embed_all
            seq = " ".join(re.sub(r"[UZOB]", "X", seqs[lab]))
            ids = tokenizer.batch_encode_plus([seq], add_special_tokens=True, padding="longest")
            input_ids = torch.tensor(ids["input_ids"]).to(device)
            attention_mask = torch.tensor(ids["attention_mask"]).to(device)
            with torch.no_grad():
                rep = model(input_ids=input_ids, attention_mask=attention_mask).last_hidden_state
            n_tok = int(attention_mask[0].sum())
            emb = rep[0, : n_tok - 1].float().cpu().numpy()  # drop </s>
            if emb.shape != (len(seqs[lab]), 1024):
                raise SystemExit(f"{lab}: unexpected shape {emb.shape}")
            np.savez(out_file, **{p_id: emb})
            print(f"[{i}/{len(meta)}] {p_id} {emb.shape}", flush=True)
        out_rows.append({**row, "p_id": p_id, "embedding_file": out_file.name})

    with (args.output_dir / "embedding_metadata.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0]))
        w.writeheader()
        w.writerows(out_rows)

    run = {
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "model": str(args.model),
        "method": "MuSIC RBP_embedding.py (per-residue, fp32, </s> removed)",
        "device": str(device),
        "n_proteins": len(meta),
        "embedding_dimension": 1024,
        "fasta": str(args.fasta),
        "metadata": str(args.metadata),
    }
    (args.output_dir / "run.json").write_text(json.dumps(run, indent=2) + "\n", encoding="utf-8")
    print(f"Done: {len(meta)} proteins -> {emb_dir}")


if __name__ == "__main__":
    main()
