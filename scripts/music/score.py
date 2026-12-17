#!/usr/bin/env python3
"""Score a trained joint MuSIC model on the held-out test split.

This is the only script that reads the ``heldout`` split. Nothing in the training path
touches it: ``train.fa`` trains, ``test.fa`` drives early stopping, and ``heldout.fa`` is
scored once, here. That separation is the reason the numbers this produces are comparable
to the linear probes' and to CORAL's, while the val AUROC printed during training is not -- that one
selected the checkpoint.

Metrics come from ``src.music.train_loop.evaluate`` and ``per_rbp_metrics``, the same functions
training uses, so a number here cannot differ from a number there by an implementation
detail.

Usage:
    python scripts/music/score.py \\
        --data-root "$RNA_BENCHMARK_SCRATCH/music_data/within_species" \\
        --rbp-list  conf/music/rbps.txt \\
        --embedding-dir "$RNA_BENCHMARK_ROOT/protein_embedding_prott5/prot_t5_xl_uniref50/embeddings" \\
        --weights   "$RNA_BENCHMARK_ROOT/checkpoints/music/gpool_5k/model_best.pth" --readout gpool \\
        --out       "$RNA_BENCHMARK_ROOT/results/music/gpool_5k/heldout_scores.json"
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
import time
from pathlib import Path

import numpy as np
import torch
from torch import nn

# isort: off
# importing src.music puts the vendored upstream (external/music) on sys.path,
# so it must come before the model_code import.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import src.music  # noqa: F401
from model_code.model import MuSIC
from src.music.data import load_split_blocks, make_block_loader
from src.music.rbp_embeddings import RbpEmbeddings
from src.music.train_loop import _autocast, per_rbp_metrics, use_amp
# isort: on

LOG = logging.getLogger("music.score")

AMP = {"bf16": torch.bfloat16, "fp16": torch.float16, "off": None}


def threshold_metrics(
    y: np.ndarray,
    p: np.ndarray,
    rbp_ids: np.ndarray,
    rbps: list[str],
    per_rbp: dict[str, dict[str, float]],
    threshold: float = 0.5,
) -> None:
    """Add balanced accuracy and macro F1 per RBP to ``per_rbp``, in place.

    ``p`` holds probabilities, so the decision is ``p > threshold``. An RBP with a single
    class present gets ``nan``, matching how :func:`per_rbp_metrics` reports that case
    rather than hiding it.
    """
    from sklearn.metrics import balanced_accuracy_score, f1_score

    for i, rbp in enumerate(rbps):
        m = rbp_ids == i
        if not m.any() or rbp not in per_rbp:
            continue
        yi, pi = y[m].astype(int), (p[m] > threshold).astype(int)
        if len(np.unique(yi)) < 2:
            per_rbp[rbp]["balanced_accuracy"] = float("nan")
            per_rbp[rbp]["f1_macro"] = float("nan")
            continue
        per_rbp[rbp]["balanced_accuracy"] = float(balanced_accuracy_score(yi, pi))
        per_rbp[rbp]["f1_macro"] = float(f1_score(yi, pi, average="macro", zero_division=0))


def mean_over_rbps(per_rbp: dict[str, dict[str, float]], key: str) -> tuple[float, int]:
    """Mean of ``key`` across RBPs, skipping nan, with the count actually averaged."""
    vals = [v[key] for v in per_rbp.values() if key in v and v[key] == v[key]]
    return (float(np.mean(vals)) if vals else float("nan")), len(vals)


def best_threshold(
    y: np.ndarray, p: np.ndarray, rbp_ids: np.ndarray, rbps: list[str], grid: np.ndarray
) -> dict[str, object]:
    """Sweep the decision threshold, since 0.5 is a guess and the gap says it is a bad one.

    Average balanced accuracy came out 0.630 against AUROC 0.681. A ranking metric that far
    above a thresholded one means the probabilities are ordered well but centred wrong, so
    some of that difference is recoverable for free -- no retraining, just a better cut.

    Two cuts are reported, and they answer different questions. The **shared** threshold is
    one number for all 63 RBPs, which is what a deployed model would use. The **per-RBP**
    threshold is each protein's own best cut, which is an upper bound on what calibration
    can buy and is optimistic: it is chosen on the same data it is scored on, so it is a
    ceiling, not a result to report as the model's accuracy.
    """
    from sklearn.metrics import balanced_accuracy_score, f1_score

    def avg_at(t: float) -> tuple[float, float]:
        baccs, f1s = [], []
        for i in range(len(rbps)):
            m = rbp_ids == i
            if not m.any():
                continue
            yi = y[m].astype(int)
            if len(np.unique(yi)) < 2:
                continue
            pi = (p[m] > t).astype(int)
            baccs.append(balanced_accuracy_score(yi, pi))
            f1s.append(f1_score(yi, pi, average="macro", zero_division=0))
        return float(np.mean(baccs)), float(np.mean(f1s))

    shared = [(t, *avg_at(float(t))) for t in grid]
    t_best, bacc_best, f1_best = max(shared, key=lambda r: r[1])

    per_rbp_t: dict[str, float] = {}
    per_rbp_bacc: list[float] = []
    for i, rbp in enumerate(rbps):
        m = rbp_ids == i
        yi = y[m].astype(int)
        if not m.any() or len(np.unique(yi)) < 2:
            continue
        scores = [(float(t), balanced_accuracy_score(yi, (p[m] > t).astype(int))) for t in grid]
        t_i, b_i = max(scores, key=lambda r: r[1])
        per_rbp_t[rbp] = t_i
        per_rbp_bacc.append(b_i)

    return {
        "shared_threshold": float(t_best),
        "avg_balanced_accuracy_at_shared": bacc_best,
        "avg_f1_macro_at_shared": f1_best,
        "avg_balanced_accuracy_at_per_rbp_optimum": float(np.mean(per_rbp_bacc)),
        "per_rbp_threshold": per_rbp_t,
        "note": "per-RBP thresholds are fitted on the scored data: an upper bound, not a result",
    }


@torch.no_grad()
def score_variants(
    model: nn.Module,
    device: str,
    loader,
    variants: dict[str, RbpEmbeddings],
    amp_dtype: torch.dtype | None,
) -> tuple[np.ndarray, np.ndarray, dict[str, np.ndarray]]:
    """Score several protein-embedding variants in **one** sweep of the loader.

    The variants differ only in which protein each RBP is given; the RNA features, the
    labels and the weights are identical. Reading 265 GB from GPFS once and doing two
    forward passes per batch costs one extra GPU pass -- which is free, since the GPU sat
    at 0% for most of the original scoring run -- instead of a second 265 GB read.

    Mirrors :func:`src.music.train_loop.evaluate` step for step (same autocast, same sigmoid,
    same GPU-side accumulation); the only change is the loop over variants. The caller
    checks the primary variant's AUROC against the recorded value, so a drift here is
    caught rather than assumed away.

    Returns
    -------
    tuple
        Labels, RBP indices, and ``{variant: probabilities}``.
    """
    amp = use_amp(device, amp_dtype)
    model.eval()
    ys, rs = [], []
    ps: dict[str, list[torch.Tensor]] = {name: [] for name in variants}

    for x0, y0, rbp_idx in loader:
        x = x0.to(device, non_blocking=True)
        y = y0.to(device, non_blocking=True).float()
        if not amp:
            x = x.float()
        for name, emb in variants.items():
            rbp_repr, rbp_mask = emb.batch(rbp_idx)
            with _autocast(device, amp_dtype):
                logits = model(x, rbp_repr, rbp_mask).squeeze(1)
            ps[name].append(torch.sigmoid(logits.float()))
        ys.append(y)
        rs.append(rbp_idx.to(device, non_blocking=True))

    return (
        torch.cat(ys).cpu().numpy(),
        torch.cat(rs).cpu().numpy(),
        {name: torch.cat(v).cpu().numpy() for name, v in ps.items()},
    )


def summarise(
    y: np.ndarray, p: np.ndarray, rbp_ids: np.ndarray, rbps: list[str]
) -> dict[str, object]:
    """The per-RBP table, the six headline metrics and the spread, for one variant."""
    from sklearn.metrics import average_precision_score, roc_auc_score

    per_rbp = per_rbp_metrics(y, p, rbp_ids, rbps)
    # per_rbp_metrics gives ranking metrics only (AUROC, AUPRC, support). Balanced accuracy
    # and macro F1 need a decision, so they are added here at p > 0.5. That threshold is
    # defensible because the held-out set is exactly 50/50 per RBP, but it is a choice: a
    # model well ranked yet badly calibrated scores poorly on these two and well on AUROC.
    threshold_metrics(y, p, rbp_ids, rbps, per_rbp)

    # The six headline metrics. An all-one-class RBP is reported as nan by per_rbp_metrics
    # rather than skipped, so every average carries the count it was actually taken over:
    # a mean over 61 of 63 RBPs is not the same claim as a mean over 63.
    auroc_avg, n_auroc = mean_over_rbps(per_rbp, "auroc")
    auprc_avg, n_auprc = mean_over_rbps(per_rbp, "auprc")
    bacc_avg, n_bacc = mean_over_rbps(per_rbp, "balanced_accuracy")
    f1_avg, n_f1 = mean_over_rbps(per_rbp, "f1_macro")
    aurocs = [v["auroc"] for v in per_rbp.values() if v.get("auroc") == v.get("auroc")]
    return {
        "n_windows": len(y),
        "n_positives": int(y.sum()),
        "pooled": {
            "auroc": float(roc_auc_score(y.astype(int), p)),
            "auprc": float(average_precision_score(y.astype(int), p)),
        },
        "per_rbp": per_rbp,
        "headline": {
            "avg_auroc_over_rbps": auroc_avg,
            "auroc_pooled_all_windows": float(roc_auc_score(y.astype(int), p)),
            "avg_auprc_over_rbps": auprc_avg,
            "avg_balanced_accuracy_over_rbps": bacc_avg,
            "avg_f1_macro_over_rbps": f1_avg,
            "windows_scored": len(y),
            "rbps_averaged": {
                "auroc": n_auroc,
                "auprc": n_auprc,
                "balanced_accuracy": n_bacc,
                "f1_macro": n_f1,
                "of": len(rbps),
            },
            "threshold_for_bacc_and_f1": 0.5,
        },
        "per_rbp_spread": {
            "median_auroc": float(np.median(aurocs)),
            "min_auroc": float(np.min(aurocs)),
            "max_auroc": float(np.max(aurocs)),
        },
    }


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data-root", type=Path, required=True)
    ap.add_argument("--rbp-list", type=Path, required=True)
    ap.add_argument("--embedding-dir", type=Path, required=True)
    ap.add_argument("--weights", type=Path, required=True, help="model_best.pth to score")
    ap.add_argument("--out", type=Path, required=True, help="JSON to write")
    ap.add_argument(
        "--split", default="test", help="cache split to read (default: the held-out one)"
    )
    ap.add_argument("--species", default="HUMAN")
    ap.add_argument("--pretrain-rna-model", default="RiNALMo")
    ap.add_argument(
        "--batch-size", type=int, default=256, help="larger than training: no backward pass"
    )
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument(
        "--buffer-blocks",
        type=int,
        default=1,
        help="1 = sequential sweep; order is irrelevant here",
    )
    ap.add_argument("--amp", choices=sorted(AMP), default="bf16")
    ap.add_argument("--gpuid", type=int, default=0)
    ap.add_argument(
        "--shuffle-rbp-embeddings",
        type=int,
        default=1,
        help="0 permutes which protein embedding each RBP gets: the identity control. If the "
        "score barely moves, the model is not using RBP identity and the joint setup earns "
        "nothing over independent models.",
    )
    ap.add_argument(
        "--identity-control",
        action="store_true",
        help="also score the permuted-protein control in the SAME sweep, so both numbers "
        "come from one read of the cache instead of two.",
    )
    ap.add_argument(
        "--readout",
        choices=("gpool", "centre"),
        default="centre",
        help="must match the readout the checkpoint was trained with, or load_state_dict "
        "loads weights for a different graph.",
    )
    ap.add_argument("--control-seed", type=int, default=0)
    ap.add_argument(
        "--calibrate",
        action="store_true",
        help="sweep the decision threshold and report the best shared and per-RBP cuts.",
    )
    ap.add_argument(
        "--save-predictions",
        type=Path,
        default=None,
        help="npz to write labels, RBP indices and each variant's probabilities, so any "
        "further metric is computed without touching the GPU or the cache again.",
    )
    ap.add_argument(
        "--expect-auroc",
        type=float,
        default=None,
        help="fail if the primary variant's pooled AUROC differs from this by more than "
        "1e-3. A regression check on a refactor of the scoring path.",
    )
    return ap.parse_args()


def main() -> None:
    args = parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    device = f"cuda:{args.gpuid}" if torch.cuda.is_available() else "cpu"
    amp_dtype = AMP[args.amp]
    torch.backends.cudnn.benchmark = True
    torch.backends.cuda.matmul.allow_tf32 = True
    torch.backends.cudnn.allow_tf32 = True

    rbps = [r.strip() for r in args.rbp_list.read_text().split() if r.strip()]
    LOG.info(
        "device %s, %d RBPs, split %s, weights %s", device, len(rbps), args.split, args.weights
    )

    # .to(device) matters: MuSIC.forward moves the protein tensors itself, so leaving them
    # on the host silently re-copied 29 MB per batch for all 2,013 batches of the first run.
    rbp_emb = RbpEmbeddings(args.embedding_dir, rbps, args.species).to(device)

    # shuffled() is used rather than permuting in place, because it permutes padding_mask
    # along with embeddings and lengths. An earlier inline version here left padding_mask
    # alone, which would have given each RBP another protein's residues behind its own
    # mask -- real residues masked out, padding attended to -- and quietly invalidated the
    # control it was meant to run.
    variants: dict[str, RbpEmbeddings] = {}
    if args.shuffle_rbp_embeddings:
        variants["real"] = rbp_emb
    if args.identity_control or not args.shuffle_rbp_embeddings:
        LOG.warning("IDENTITY CONTROL: protein embeddings permuted across RBPs")
        variants["identity_control"] = rbp_emb.shuffled(args.control_seed).to(device)
    primary = next(iter(variants))

    dataset = load_split_blocks(
        args.data_root,
        rbps,
        rbp_emb.index,
        args.split,
        args.pretrain_rna_model,
        buffer_blocks=args.buffer_blocks,
    )
    # drop_last off: dropping a partial batch would score a set that quietly differs from
    # the one reported, and silently change the per-RBP denominators.
    loader = make_block_loader(dataset, args.batch_size, args.workers, drop_last=False)

    model = MuSIC(dim=rbp_emb.dim, n_heads=8, readout=args.readout).to(device)
    state = torch.load(args.weights, map_location=device)
    model.load_state_dict(state.get("model", state))
    model.eval()

    t0 = time.time()
    y, rbp_ids, probs = score_variants(model, device, loader, variants, amp_dtype)
    LOG.info("scored %d windows x %d variant(s) in %.0fs", len(y), len(variants), time.time() - t0)

    if args.save_predictions is not None:
        args.save_predictions.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(
            args.save_predictions, y=y, rbp_ids=rbp_ids, rbps=np.array(rbps), **probs
        )
        LOG.info("predictions written to %s", args.save_predictions)

    result: dict[str, object] = {
        "weights": str(args.weights),
        "split": args.split,
        "variants_scored": list(variants),
        "control_seed": args.control_seed,
    }
    for name, p in probs.items():
        result[name] = summarise(y, p, rbp_ids, rbps)
        if args.calibrate:
            result[name]["calibration"] = best_threshold(  # type: ignore[index]
                y, p, rbp_ids, rbps, np.round(np.arange(0.05, 0.96, 0.01), 2)
            )

    # The primary variant is also lifted to the top level, so this JSON stays readable the
    # same way the single-variant output was and the old and new runs stay comparable.
    result.update({k: v for k, v in result[primary].items()})  # type: ignore[arg-type]
    result["shuffle_rbp_embeddings"] = 1 if primary == "real" else 0

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True, default=float))

    for name in variants:
        h = result[name]["headline"]  # type: ignore[index]
        sp = result[name]["per_rbp_spread"]  # type: ignore[index]
        n_auroc = h["rbps_averaged"]["auroc"]
        LOG.info("=== %s | %s ===", args.weights, name)
        LOG.info(
            "average AUROC over RBPs        %.4f  (%d/%d RBPs)",
            h["avg_auroc_over_rbps"],
            n_auroc,
            len(rbps),
        )
        LOG.info("AUROC, all windows pooled      %.4f", h["auroc_pooled_all_windows"])
        LOG.info("average AUPRC over RBPs        %.4f", h["avg_auprc_over_rbps"])
        LOG.info("average balanced accuracy      %.4f", h["avg_balanced_accuracy_over_rbps"])
        LOG.info("average F1 (macro)             %.4f", h["avg_f1_macro_over_rbps"])
        LOG.info("windows scored                 %d", h["windows_scored"])
        LOG.info(
            "per-RBP AUROC spread           median %.4f, min %.4f, max %.4f",
            sp["median_auroc"],
            sp["min_auroc"],
            sp["max_auroc"],
        )
        if args.calibrate:
            c = result[name]["calibration"]  # type: ignore[index]
            LOG.info(
                "calibration: shared t=%.2f -> bacc %.4f, F1 %.4f (was %.4f at 0.50); "
                "per-RBP optimum -> bacc %.4f",
                c["shared_threshold"],
                c["avg_balanced_accuracy_at_shared"],
                c["avg_f1_macro_at_shared"],
                h["avg_balanced_accuracy_over_rbps"],
                c["avg_balanced_accuracy_at_per_rbp_optimum"],
            )

    if len(variants) > 1:
        delta = (
            result["real"]["headline"]["avg_auroc_over_rbps"]  # type: ignore[index]
            - result["identity_control"]["headline"]["avg_auroc_over_rbps"]  # type: ignore[index]
        )
        LOG.info("IDENTITY CONTROL: real - permuted = %+.4f average AUROC over RBPs", delta)

    LOG.info("written to %s", args.out)

    if args.expect_auroc is not None:
        got = float(result[primary]["headline"]["auroc_pooled_all_windows"])  # type: ignore[index]
        if abs(got - args.expect_auroc) > 1e-3:
            raise SystemExit(
                f"pooled AUROC {got:.4f} differs from the expected {args.expect_auroc:.4f}: "
                "the scoring path changed something it should not have"
            )
        LOG.info("regression check passed: pooled AUROC %.4f matches %.4f", got, args.expect_auroc)


if __name__ == "__main__":
    main()
