#!/usr/bin/env python3
"""Check HydraRNA before anything is cached with it: dimensions, limits and numerical health.

Runs in the ``coral-hydra-rna`` environment, which cannot import this repository's Hydra
configs (see ``scripts/hydrarna/install_env.sh``), so every path is an argument. The sbatch
wrapper fills them in from ``conf/coral_hydra_rna.yaml``.

What it checks, on short RNAs and on the longest RNA of the fold (5,999 nt):

- the checkpoint is the published architecture (``HydraAttRNA12``, 12 layers, 1,024-d) and
  reports the position limit the sequences are checked against;
- an RNA of N nucleotides gives exactly N+2 token states of width 1,024, so nothing was
  truncated or shifted;
- every state is finite, and its magnitude is reported per length, so a long RNA that quietly
  degenerates is visible;
- the encoder is in eval mode with no gradients, and encoding one RNA twice gives the same
  states (and encoding it in a padded batch gives the same states as alone);
- peak GPU memory per length, to size the caching job.

Usage::

    python scripts/hydrarna/verify_hydra_rna.py --checkpoint ... --dict-dir ... [--fold-dir ...]
"""

from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

import torch

SPECIAL_TOKENS = 2
EXPECTED = {"arch": "HydraAttRNA12", "n_layer": 12, "encoder_embed_dim": 1024}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checkpoint", required=True, help="HydraRNA_model.pt")
    parser.add_argument("--dict-dir", required=True, help="folder holding dict.txt")
    parser.add_argument(
        "--fold-dir",
        help="CORAL fold with train.csv and val.csv; its longest "
        "RNA is encoded. Without it, a random 5,999-mer is.",
    )
    parser.add_argument(
        "--lengths",
        type=int,
        nargs="+",
        default=[1, 15, 101, 1001],
        help="short RNA lengths to check before the longest one",
    )
    parser.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    return parser.parse_args()


def fold_rnas(fold_dir: Path) -> dict[str, str]:
    """Every unique ``RNA_id`` of the fold's train and val files, with its sequence.

    These are the RNAs the cache will hold, so their lengths are what the extraction-time
    estimate is summed over.
    """
    csv.field_size_limit(10**9)
    rnas: dict[str, str] = {}
    for split in ("train", "val"):
        path = fold_dir / f"{split}.csv"
        if not path.exists():
            continue
        with path.open(newline="") as handle:
            for row in csv.DictReader(handle):
                rnas[row["RNA_id"]] = row["RNA_seqs"]
    if not rnas:
        raise SystemExit(f"no RNA found in {fold_dir}")
    return rnas


def load_encoder(checkpoint: str, dict_dir: str, device: str):
    """HydraRNA from its checkpoint, frozen and in eval mode, with its fairseq task."""
    from fairseq import checkpoint_utils, options, tasks

    parser = options.get_generation_parser(default_task="masked_lm_span")
    args = options.parse_args_and_arch(parser, [dict_dir])
    task = tasks.setup_task(args)
    models, loaded = checkpoint_utils.load_model_ensemble([checkpoint], task=task)
    model = models[0]
    model.to(device)
    if device != "cpu":
        model.half()  # HydraRNA's flash-attention MHA accepts only float16/bfloat16
    model.eval()
    for parameter in model.parameters():
        parameter.requires_grad_(False)
    return model, task, _architecture(model, loaded)


def tokenize(task, sequences: list[str]) -> torch.Tensor:
    """HydraRNA's own tokenization: ``<s>`` + one token per nucleotide + ``</s>``, padded."""
    from fairseq import data

    rows = [
        task.source_dictionary.encode_line(
            "<s> " + " ".join(list(sequence.upper())), add_if_not_exist=False
        )
        for sequence in sequences
    ]
    batch = data.monolingual_dataset.collate(
        samples=[{"id": -1, "source": row, "target": row} for row in rows],
        pad_idx=task.source_dictionary.pad(),
        eos_idx=task.source_dictionary.eos(),
    )
    return batch["net_input"]["src_tokens"]


def encode(model, task, sequences: list[str], device: str) -> torch.Tensor:
    """Token states of a batch, ``[batch, tokens, 1024]``; no gradients are built."""
    tokens = tokenize(task, sequences).to(device)
    with torch.inference_mode():
        states, _ = model.encoder.extract_features(src_tokens=tokens)
    return states


def _plain(candidate) -> dict:
    """A config object of any of fairseq's flavours (Namespace, dict, DictConfig) as a dict."""
    if candidate is None:
        return {}
    if isinstance(candidate, argparse.Namespace):
        return vars(candidate)
    try:
        return dict(candidate)
    except (TypeError, ValueError):
        return {}


def _architecture(model, loaded) -> dict:
    """The architecture settings of the model fairseq just built, as a plain dict.

    Read from the loaded model rather than from a second ``torch.load`` of the checkpoint:
    fairseq has already unpickled the file at this point, so a separate read guarded with
    ``weights_only`` protected nothing, and ``torch.serialization.safe_globals`` does not exist
    in the torch 2.3.1 that HydraRNA's environment pins.
    """
    plain = _plain(loaded)
    encoder = getattr(model, "encoder", None)
    for candidate in (
        plain.get("model"),
        loaded,
        getattr(model, "args", None),
        getattr(encoder, "args", None),
    ):
        settings = _plain(candidate)
        if "max_positions" in settings and "encoder_embed_dim" in settings:
            return settings
    raise SystemExit("cannot read the architecture settings of the loaded HydraRNA model")


def report_architecture(model, model_cfg: dict, checkpoint: str) -> int:
    """Print what the loaded model is and return its position limit."""
    print("checkpoint:", checkpoint)
    print(f"  parameters      {sum(p.numel() for p in model.parameters()):,}")
    for key, want in EXPECTED.items():
        got = model_cfg.get(key)
        print(f"  {key:15s} {got!r}" + ("" if got == want else f"  EXPECTED {want!r}"))
        if got != want:
            raise SystemExit(f"{checkpoint} is not the published HydraRNA architecture")
    limit = int(model_cfg["max_positions"])
    print(f"  max_positions   {limit}  -> at most {limit - SPECIAL_TOKENS} nt per sequence")
    return limit


def timed_encode(model, task, sequence: str, device: str, repeats: int = 3) -> tuple:
    """Encode one RNA ``repeats`` times after a warm-up; return the states and the best time."""
    encode(model, task, [sequence], device)  # warm-up: the first call also builds kernels
    best = float("inf")
    states = None
    for _ in range(repeats):
        if device != "cpu":
            torch.cuda.synchronize()
        start = time.perf_counter()
        states = encode(model, task, [sequence], device)
        if device != "cpu":
            torch.cuda.synchronize()
        best = min(best, time.perf_counter() - start)
    return states, best


def check(model, task, name: str, sequence: str, device: str) -> tuple[bool, float]:
    """Encode one RNA and report its shape, magnitude, finiteness, time and peak memory."""
    expected = len(sequence) + SPECIAL_TOKENS
    if device != "cpu":
        torch.cuda.reset_peak_memory_stats()
    states, seconds = timed_encode(model, task, sequence, device)
    peak = torch.cuda.max_memory_allocated() / 1e9 if device != "cpu" else 0.0
    values = states.float()
    finite = bool(torch.isfinite(values).all())
    shape_ok = tuple(states.shape) == (1, expected, EXPECTED["encoder_embed_dim"])
    print(
        f"  {name:>22s} {len(sequence):>5d} nt -> {tuple(states.shape)}"
        f"  {'' if shape_ok else 'WRONG SHAPE '}"
        f"finite={finite} absmax={values.abs().max():.3g} "
        f"rms={values.pow(2).mean().sqrt():.3g} {seconds * 1e3:.1f} ms peak={peak:.2f} GB"
    )
    return shape_ok and finite, seconds


def estimate_cache_time(lengths: list[int], measured: list[tuple[int, float]]) -> None:
    """Extrapolate the time to encode every RNA of the fold from the measured lengths.

    Interpolates linearly in length between the measured points (and extrapolates beyond the
    last one with the throughput of the longest measured sequence), then sums over the fold.
    """
    points = sorted(measured)
    xs = [length for length, _ in points]
    ys = [seconds for _, seconds in points]
    tail = ys[-1] / xs[-1]  # seconds per nucleotide at the longest measured length
    total = 0.0
    for length in lengths:
        if length >= xs[-1]:
            total += length * tail
        elif length <= xs[0]:
            total += ys[0]
        else:
            index = next(i for i in range(1, len(xs)) if xs[i] >= length)
            span = (length - xs[index - 1]) / (xs[index] - xs[index - 1])
            total += ys[index - 1] + span * (ys[index] - ys[index - 1])
    print(
        f"  {len(lengths)} unique RNAs, {sum(lengths):,} nt -> about "
        f"{total / 60:.1f} min of GPU time ({total:.0f} s), model loading and writing excluded"
    )


def main() -> None:
    args = parse_args()
    model, task, model_cfg = load_encoder(args.checkpoint, args.dict_dir, args.device)
    limit = report_architecture(model, model_cfg, args.checkpoint)
    print(
        f"device {args.device}, dtype {next(model.parameters()).dtype}, training={model.training}"
    )
    trainable = [n for n, p in model.named_parameters() if p.requires_grad]
    print(f"frozen: {not trainable} ({len(trainable)} parameters still require grad)")

    fold_lengths: list[int] = []
    if args.fold_dir:
        rnas = fold_rnas(Path(args.fold_dir))
        fold_lengths = [len(sequence) for sequence in rnas.values()]
        rna_id = max(rnas, key=lambda key: len(rnas[key]))
        longest = rnas[rna_id]
        over = [key for key, sequence in rnas.items() if len(sequence) > limit - SPECIAL_TOKENS]
        print(
            f"fold: {len(rnas)} unique RNAs, {min(fold_lengths)}-{max(fold_lengths)} nt, "
            f"{sum(fold_lengths):,} nt in total; {len(over)} above HydraRNA's limit"
        )
        if over:  # never truncate: this would have to be handled, not silently cut
            raise SystemExit(
                f"{len(over)} RNAs exceed {limit - SPECIAL_TOKENS} nt, e.g. {over[:3]}"
            )
    else:
        import random

        rna_id, longest = "random-5999mer", "".join(random.Random(0).choices("ACGT", k=5999))
    if len(longest) > limit - SPECIAL_TOKENS:
        raise SystemExit(f"{rna_id} has {len(longest)} nt, above HydraRNA's limit")

    print("per-sequence checks (shape must be [1, N+2, 1024]):")
    cases = [(f"{n}-mer", "".join("ACGT"[i % 4] for i in range(n))) for n in args.lengths]
    results = [
        (name, sequence, *check(model, task, name, sequence, args.device))
        for name, sequence in [*cases, (rna_id, longest)]
    ]
    ok = all(shape_ok for _, _, shape_ok, _ in results)
    timings = [(len(sequence), seconds) for _, sequence, _, seconds in results]

    print("stability:")
    again = encode(model, task, [longest], args.device)
    first = encode(model, task, [longest], args.device)
    same = torch.equal(first, again)
    print(f"  encoding {rna_id} twice gives the same states: {same}")
    # Reported, not asserted: HydraRNA zeroes padded positions only between layers, while its
    # depthwise conv1d and bidirectional scan still run over them, so a padded batch need not
    # match exactly. This number is why the cache is built one RNA at a time, without padding.
    short = cases[-1][1]
    alone = encode(model, task, [short], args.device)
    padded = encode(model, task, [short, longest], args.device)[0, : len(short) + SPECIAL_TOKENS]
    gap = (alone[0].float() - padded.float()).abs().max().item()
    print(f"  padded beside the longest RNA changes a {len(short)}-mer by at most {gap:.3g}")

    if fold_lengths:
        print("estimated time to encode the whole fold, one RNA at a time:")
        estimate_cache_time(fold_lengths, timings)
    if args.device != "cpu":
        print(
            f"peak GPU memory over all of the above: "
            f"{torch.cuda.max_memory_allocated() / 1e9:.2f} GB"
        )

    print("RESULT:", "ok" if ok and same else "PROBLEM FOUND")
    sys.exit(0 if ok and same else 1)


if __name__ == "__main__":
    main()
