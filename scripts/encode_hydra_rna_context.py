"""Encode the inputs of a HydraRNA context experiment and keep only the 201-nt slices.

Runs in the ``coral-hydra-rna`` environment, which cannot import this repository's Hydra
configs and has no pyarrow, so every path is an argument; ``scripts/slurm/hydra_rna_context.sbatch``
fills them in from ``conf/coral_hydra_rna_context.yaml``. The inputs come from
``scripts/prepare_coral_hydra_rna_context.py`` (``genes.csv`` and a slice table).

For every condition of the slice table, each distinct input (``gene_id``, ``input_start``,
``input_length``) is encoded once by the frozen HydraRNA (eval mode, no gradients, float16).
Its ``<s>``/``</s>`` states are dropped, and the states of every slice cut from it are written
to ``<out>/<condition>/`` (:class:`~src.coral_pipeline.hydra_rna.RNAStateWriter`, without
special tokens: ``slice_length`` states per slice) under the slice's ``state_id``
(``gene:input_start+input_length:slice_start``). Keys name the source sequence and the
coordinates, so equal 201-nt sequences from different surroundings stay apart, and the stored
SHA-256 is that of the slice's own nucleotides, which the reader checks.

Equally long inputs are encoded together, up to ``--batch-tokens`` tokens, without padding
(HydraRNA's convolution and scan would run over padding, see ``verify_hydra_rna.py``). The
first ``--check-batches`` batches of each condition are encoded again one input at a time and
the largest difference is recorded in the manifest. With ``--resume``, a condition whose store
is finished (its manifest holds the encoding summary) is kept.

A few inputs overflow inside HydraRNA's Hydra mixer in float16 (NaN or Inf states, the same
alone as in a batch; 2 of the 13,079 isolated 201-nt windows of the full-length experiment).
Such an input is encoded again, alone, by a bfloat16 copy of the model (larger range); its
states are stored in float16 like every other, and its key (``gene:input_start+input_length``)
is listed under ``bfloat16_fallback`` in the manifest. An input that is not finite in bfloat16
either stops the run.

Usage::

    python scripts/encode_hydra_rna_context.py --checkpoint ... --dict-dir ... \\
        --genes <inputs>/genes.csv --slices <inputs>/slices.csv --out <states>
"""

from __future__ import annotations

import argparse
import copy
import hashlib
import json
import sys
import time
from pathlib import Path

import pandas as pd
import torch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts.hydrarna.verify_hydra_rna import (
    SPECIAL_TOKENS,
    encode,
    load_encoder,
    report_architecture,
)
from src.coral_pipeline.hydra_rna import MANIFEST_NAME, RNAStateWriter


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--checkpoint", required=True, help="HydraRNA_model.pt")
    parser.add_argument("--dict-dir", required=True, help="folder holding dict.txt")
    parser.add_argument("--genes", required=True, help="genes.csv of the experiment's inputs")
    parser.add_argument(
        "--slices", required=True, help="slices.csv, or one file's slices/<unit>.csv"
    )
    parser.add_argument("--out", required=True, help="folder of the stores, one per condition")
    parser.add_argument("--slice-length", type=int, default=201)
    parser.add_argument(
        "--max-length", type=int, default=10240, help="nt; longer inputs stop the run"
    )
    parser.add_argument("--batch-tokens", type=int, default=65536)
    parser.add_argument("--check-batches", type=int, default=2)
    parser.add_argument(
        "--limit-inputs", type=int, default=None, help="first N inputs per condition (tests)"
    )
    parser.add_argument("--resume", action="store_true", help="keep conditions already written")
    parser.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    return parser.parse_args()


def sha256_file(path: str | Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 24), b""):
            digest.update(block)
    return digest.hexdigest()


def finished(store: Path) -> bool:
    """Whether a condition's store was completed: its manifest holds the encoding summary.

    The writer also writes a manifest when the run stops with an error, but the summary is
    added only after the last batch.
    """
    manifest = store / MANIFEST_NAME
    return manifest.exists() and "encoding" in json.loads(manifest.read_text(encoding="utf-8"))


def batches(inputs: pd.DataFrame, batch_tokens: int) -> list[pd.DataFrame]:
    """Consecutive inputs of one length, at most ``batch_tokens`` tokens (at least one input)."""
    out = []
    for length, group in inputs.groupby("input_length", sort=False):
        size = max(1, batch_tokens // (int(length) + SPECIAL_TOKENS))
        out.extend(group.iloc[i : i + size] for i in range(0, len(group), size))
    return out


def encode_condition(model, task, condition, rows, genes, args, description) -> dict:
    """Encode one condition's inputs and write its slices; return the timings and checks."""
    inputs = (
        rows[["gene_id", "input_start", "input_length"]]
        .drop_duplicates()
        .sort_values("input_length", ascending=False, kind="stable")  # out of memory early
    )
    if args.limit_inputs is not None:
        inputs = inputs.head(args.limit_inputs)
        rows = rows.merge(inputs, on=["gene_id", "input_start", "input_length"])
    by_input = {
        key: frame for key, frame in rows.groupby(["gene_id", "input_start", "input_length"])
    }
    too_long = inputs.loc[inputs["input_length"] > args.max_length]
    if len(too_long):  # never truncated
        raise SystemExit(f"{condition}: {len(too_long)} inputs exceed {args.max_length} nt")
    if args.device != "cpu":
        torch.cuda.reset_peak_memory_stats()
    started, encoding, gap, checked = time.perf_counter(), 0.0, 0.0, 0
    fallback, wide = [], None  # inputs encoded in bfloat16; the bfloat16 copy of the model
    out = Path(args.out) / condition
    with RNAStateWriter(out, description) as writer:
        for index, batch in enumerate(batches(inputs, args.batch_tokens)):
            sequences = [
                genes[g][s : s + n]
                for g, s, n in batch[["gene_id", "input_start", "input_length"]].itertuples(
                    index=False
                )
            ]
            if any(len(q) != n for q, n in zip(sequences, batch["input_length"])):
                raise SystemExit(f"{condition}: an input runs past the end of its gene")
            if args.device != "cpu":
                torch.cuda.synchronize()
            tick = time.perf_counter()
            states = encode(model, task, sequences, args.device)
            if args.device != "cpu":
                torch.cuda.synchronize()
            encoding += time.perf_counter() - tick
            length = len(sequences[0])
            if tuple(states.shape[:2]) != (len(sequences), length + SPECIAL_TOKENS):
                raise SystemExit(
                    f"{condition}: states {tuple(states.shape)} for {len(sequences)} x {length} nt"
                )
            broken = (~torch.isfinite(states).flatten(1).all(1)).nonzero().flatten().tolist()
            for row in broken:  # float16 overflow inside HydraRNA (module docstring)
                wide = wide or copy.deepcopy(model).to(torch.bfloat16)
                again = encode(wide, task, [sequences[row]], args.device)[0]
                if not torch.isfinite(again).all():
                    raise SystemExit(f"{condition}: NaN or Inf states, also in bfloat16")
                with torch.inference_mode():
                    states[row] = again.to(states.dtype)
                gene, start, size = batch.iloc[row][["gene_id", "input_start", "input_length"]]
                fallback.append(f"{gene}:{start}+{size}")
            if index < args.check_batches and len(sequences) > 1:
                for row, sequence in enumerate(sequences):
                    if row in broken:
                        continue
                    alone = encode(model, task, [sequence], args.device)[0]
                    gap = max(gap, (alone.float() - states[row].float()).abs().max().item())
                checked += len(sequences) - len(broken)
            nucleotides = states[:, 1:-1].cpu()  # drop <s> and </s>: nucleotide i is row i
            for row, key in enumerate(batch.itertuples(index=False)):
                for piece in by_input[tuple(key)].itertuples(index=False):
                    offset = piece.slice_start - piece.input_start
                    sequence = genes[piece.gene_id][
                        piece.slice_start : piece.slice_start + args.slice_length
                    ]
                    writer.add(
                        piece.state_id,
                        sequence,
                        nucleotides[row, offset : offset + args.slice_length],
                    )
        summary = {
            "condition": condition,
            "inputs": len(inputs),
            "input_nt": int(inputs["input_length"].sum()),
            "slices": len(writer.entries),
            "seconds": round(time.perf_counter() - started, 2),
            "encoding_seconds": round(encoding, 2),
            "peak_gpu_memory_gib": round(torch.cuda.max_memory_allocated() / 2**30, 3)
            if args.device != "cpu"
            else None,
            "batch_check": {"inputs": checked, "max_abs_difference": gap},
            "bfloat16_fallback": fallback,
        }
        writer.extra = {
            "input": {
                "genes": str(args.genes),
                "genes_sha256": sha256_file(args.genes),
                "slices": str(args.slices),
                "slices_sha256": sha256_file(args.slices),
            },
            "encoding": summary,
        }
    return summary


def main() -> None:
    args = parse_args()
    slices = pd.read_csv(args.slices)
    genes = (
        pd.read_csv(args.genes, usecols=["gene_id", "sequence"])
        .set_index("gene_id")["sequence"]
        .to_dict()
    )
    missing = sorted(set(slices["gene_id"]) - set(genes))
    if missing:
        raise SystemExit(f"{len(missing)} genes of {args.slices} are not in {args.genes}")
    model, task, model_cfg = load_encoder(args.checkpoint, args.dict_dir, args.device)
    limit = report_architecture(model, model_cfg, args.checkpoint)
    if args.max_length > limit - SPECIAL_TOKENS:
        raise SystemExit(
            f"--max-length {args.max_length} is above HydraRNA's {limit - SPECIAL_TOKENS} nt"
        )
    if any(p.requires_grad for p in model.parameters()) or model.training:
        raise SystemExit("HydraRNA must be frozen and in eval mode")
    hidden = int(encode(model, task, ["ACGT"], args.device).shape[-1])
    description = {
        "checkpoint": str(args.checkpoint),
        "architecture": "HydraAttRNA12",
        "hidden_size": hidden,
        "max_positions": limit,
        "keep_special_tokens": False,  # <s>/</s> dropped: one state per slice nucleotide
        "precision": "float16" if args.device != "cpu" else "float32",
        "slice_length": args.slice_length,
        "batch_tokens": args.batch_tokens,
        "key": "gene_id:input_start+input_length:slice_start",
    }
    print(
        f"{args.slices}: {len(slices)} slices in {slices['condition'].nunique()} conditions",
        flush=True,
    )
    for condition, rows in slices.groupby("condition", sort=False):
        if args.resume and finished(Path(args.out) / condition):
            print(f"{condition}: already written, kept", flush=True)
            continue
        summary = encode_condition(model, task, condition, rows, genes, args, description)
        print(summary, flush=True)


if __name__ == "__main__":
    main()
