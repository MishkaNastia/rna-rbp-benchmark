#!/usr/bin/env python3
"""Test whether saved CORAL RNA attention localizes held-out eCLIP sites.

The input profile is final-layer protein-query -> RNA-key attention, stored as
``[head, RNA token]`` after averaging protein-residue queries.  For every
window, this script maps DNABERT-2 BPE tokens back to nucleotide spans and
uses the attention *density* (token attention / number of covered bases) at
``clip_index`` as the score for that candidate nucleotide.

Labels identify the centre candidate nucleotide as an observed eCLIP
crosslink (1) or matched negative (0).  Consequently AUROC/AUPRC answer a
well-defined, conditional question: among these matched test candidates, does
larger attention at the candidate position identify crosslinks?  They are not
an estimate of a genome-wide crosslink probability.

Only the final cross-modality layer was saved by inference, so this evaluates
all saved heads, not multiple model layers.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from sklearn.metrics import average_precision_score, roc_auc_score
from transformers import AutoTokenizer


REQUIRED_COLUMNS = ("label", "seq", "clip_index", "protein_to_rna_profile", "attention_heads")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--rna-encoder", type=Path, required=True)
    parser.add_argument("--batch-size", type=int, default=512)
    parser.add_argument("--calibration-bins", type=int, default=10)
    return parser.parse_args()


def nucleotide_density(profile: np.ndarray, offsets: np.ndarray, length: int) -> np.ndarray:
    """Distribute each token's attention uniformly across its nucleotide span."""
    density = np.zeros(length, dtype=np.float64)
    for score, (start, end) in zip(profile, offsets, strict=True):
        start, end = int(start), int(end)
        if not (0 <= start < end <= length):
            raise ValueError(
                f"Invalid tokenizer offset {(start, end)} for sequence length {length}"
            )
        density[start:end] += float(score) / (end - start)
    return density


def binary_metrics(labels: np.ndarray, scores: np.ndarray) -> dict[str, float]:
    if len(np.unique(labels)) != 2:
        return {"auroc": np.nan, "auprc": np.nan, "brier": np.nan}
    # Min-max calibration is deliberately not reported: attention is a relative
    # allocation over a window, not an already calibrated event probability.
    return {
        "auroc": float(roc_auc_score(labels, scores)),
        "auprc": float(average_precision_score(labels, scores)),
        "brier": np.nan,
    }


def calibration_table(
    labels: np.ndarray, scores: np.ndarray, bins: int, head: int
) -> list[dict[str, float | int]]:
    """Quantile reliability table; empirical rate is conditional on sampled candidates."""
    edges = np.unique(np.quantile(scores, np.linspace(0, 1, bins + 1)))
    if len(edges) < 2:
        return []
    group = np.clip(np.digitize(scores, edges[1:-1], right=True), 0, len(edges) - 2)
    rows = []
    for index in range(len(edges) - 1):
        chosen = group == index
        if not chosen.any():
            continue
        rows.append(
            {
                "head": head,
                "bin": index + 1,
                "n_candidates": int(chosen.sum()),
                "mean_attention_enrichment": float(scores[chosen].mean()),
                "crosslink_rate": float(labels[chosen].mean()),
                "score_low": float(edges[index]),
                "score_high": float(edges[index + 1]),
            }
        )
    return rows


def validate_schema(path: Path) -> None:
    available = set(pq.ParquetFile(path).schema_arrow.names)
    missing = set(REQUIRED_COLUMNS) - available
    if missing:
        raise ValueError(f"{path}: missing columns {sorted(missing)}")


def main() -> None:
    args = parse_args()
    if args.batch_size < 1 or args.calibration_bins < 2:
        raise ValueError("--batch-size must be positive and --calibration-bins must be at least 2")
    rbp_dirs = sorted(path for path in args.results_dir.iterdir() if path.is_dir())
    if not rbp_dirs:
        raise ValueError(f"No RBP directories in {args.results_dir}")
    tokenizer = AutoTokenizer.from_pretrained(args.rna_encoder, trust_remote_code=True)
    if not tokenizer.is_fast:
        raise ValueError("RNA tokenizer must be a fast tokenizer to return nucleotide offsets")

    args.output_dir.mkdir(parents=True, exist_ok=True)
    # Store one score per candidate per head.  At ~1.17M x 12 this is modest
    # compared with the input Parquets and allows pooled + macro summaries.
    scores_by_head: dict[int, list[tuple[str, int, float, float]]] = {}
    profile_sums: dict[tuple[int, int], np.ndarray] = {}
    profile_counts: dict[tuple[int, int], int] = {}

    for rbp_dir in rbp_dirs:
        parts = sorted(rbp_dir.glob("part-*.parquet"))
        if not parts:
            continue
        for part in parts:
            validate_schema(part)
            for batch in pq.ParquetFile(part).iter_batches(
                batch_size=args.batch_size, columns=list(REQUIRED_COLUMNS)
            ):
                rows = batch.to_pydict()
                sequences = rows["seq"]
                encoded = tokenizer(
                    sequences,
                    padding=True,
                    return_offsets_mapping=True,
                    return_special_tokens_mask=True,
                )
                offsets_batch = np.asarray(encoded["offset_mapping"], dtype=np.int64)
                attention_mask = np.asarray(encoded["attention_mask"], dtype=bool)
                special_mask = np.asarray(encoded["special_tokens_mask"], dtype=bool)
                valid_mask = attention_mask & ~special_mask
                for index, sequence in enumerate(sequences):
                    label = int(rows["label"][index])
                    if label not in (0, 1):
                        raise ValueError(f"{part}: non-binary label {label}")
                    clip = int(rows["clip_index"][index])
                    if not 0 <= clip < len(sequence):
                        raise ValueError(
                            f"{part}: clip_index {clip} outside sequence length {len(sequence)}"
                        )
                    heads = int(rows["attention_heads"][index])
                    flat = np.asarray(rows["protein_to_rna_profile"][index], dtype=np.float64)
                    if flat.size % heads:
                        raise ValueError(
                            f"{part}: profile length {flat.size} is not divisible by {heads} heads"
                        )
                    profile = flat.reshape(heads, -1)
                    offsets = offsets_batch[index, valid_mask[index]]
                    if profile.shape[1] != len(offsets):
                        raise ValueError(
                            f"{part}: profile has {profile.shape[1]} RNA tokens but tokenizer produced {len(offsets)}"
                        )
                    for head in range(heads):
                        density = nucleotide_density(profile[head], offsets, len(sequence))
                        # Expected density under uniform attention is 1 / L.
                        enrichment = float(density[clip] * len(sequence))
                        percentile = float(np.mean(density <= density[clip]))
                        scores_by_head.setdefault(head, []).append(
                            (rbp_dir.name, label, enrichment, percentile)
                        )
                        key = (head, label)
                        profile_sums[key] = profile_sums.get(key, np.zeros(len(sequence))) + density
                        profile_counts[key] = profile_counts.get(key, 0) + 1

    per_rbp_rows: list[dict[str, float | int | str]] = []
    aggregate_rows: list[dict[str, float | int | str]] = []
    calibration_rows: list[dict[str, float | int]] = []
    for head, records in sorted(scores_by_head.items()):
        table = pd.DataFrame(
            records, columns=["rbp", "label", "attention_enrichment", "within_window_percentile"]
        )
        for rbp, group in table.groupby("rbp", sort=True):
            labels = group.label.to_numpy(dtype=np.int8)
            scores = group.attention_enrichment.to_numpy(float)
            row: dict[str, float | int | str] = {
                "scope": "per_rbp",
                "rbp": rbp,
                "head": head,
                "n_candidates": len(group),
                "n_crosslinks": int(labels.sum()),
                "n_controls": int((labels == 0).sum()),
                "mean_crosslink_enrichment": float(
                    group.loc[group.label == 1, "attention_enrichment"].mean()
                ),
                "mean_control_enrichment": float(
                    group.loc[group.label == 0, "attention_enrichment"].mean()
                ),
                "mean_crosslink_percentile": float(
                    group.loc[group.label == 1, "within_window_percentile"].mean()
                ),
            }
            row.update(binary_metrics(labels, scores))
            per_rbp_rows.append(row)
        labels = table.label.to_numpy(dtype=np.int8)
        scores = table.attention_enrichment.to_numpy(float)
        pooled: dict[str, float | int | str] = {
            "scope": "pooled_candidates",
            "rbp": "all",
            "head": head,
            "n_candidates": len(table),
            "n_crosslinks": int(labels.sum()),
            "n_controls": int((labels == 0).sum()),
            "mean_crosslink_enrichment": float(
                table.loc[table.label == 1, "attention_enrichment"].mean()
            ),
            "mean_control_enrichment": float(
                table.loc[table.label == 0, "attention_enrichment"].mean()
            ),
            "mean_crosslink_percentile": float(
                table.loc[table.label == 1, "within_window_percentile"].mean()
            ),
        }
        pooled.update(binary_metrics(labels, scores))
        aggregate_rows.append(pooled)
        calibration_rows.extend(calibration_table(labels, scores, args.calibration_bins, head))

    per_rbp = pd.DataFrame(per_rbp_rows)
    macro = (
        per_rbp.groupby("head", as_index=False)
        .mean(numeric_only=True)
        .assign(scope="macro_rbp", rbp="all")
    )
    results = pd.concat([per_rbp, macro, pd.DataFrame(aggregate_rows)], ignore_index=True)
    results.to_csv(args.output_dir / "metrics.csv", index=False)
    pd.DataFrame(calibration_rows).to_csv(args.output_dir / "calibration.csv", index=False)

    profiles = []
    for (head, label), values in sorted(profile_sums.items()):
        mean = values / profile_counts[(head, label)]
        profiles.extend(
            {"head": head, "label": label, "position": pos, "mean_attention_density": value}
            for pos, value in enumerate(mean)
        )
    pd.DataFrame(profiles).to_csv(args.output_dir / "mean_profiles.csv", index=False)

    macro.plot(
        x="head",
        y="auroc",
        marker="o",
        legend=False,
        ylim=(0, 1),
        title="Attention at candidate site: macro-RBP AUROC",
    )
    plt.axhline(0.5, color="black", linestyle="--", linewidth=1)
    plt.ylabel("AUROC")
    plt.tight_layout()
    plt.savefig(args.output_dir / "macro_auroc_by_head.png", dpi=180)
    plt.close()
    calibration = pd.DataFrame(calibration_rows)
    if not calibration.empty:
        plt.figure(figsize=(7, 5))
        for head, group in calibration.groupby("head"):
            plt.plot(
                group["mean_attention_enrichment"],
                group["crosslink_rate"],
                marker="o",
                label=f"head {head}",
            )
        plt.xlabel("Attention enrichment at candidate nucleotide")
        plt.ylabel("Observed crosslink fraction")
        plt.title("Conditional calibration on matched test candidates")
        plt.legend(ncol=3, fontsize=7)
        plt.tight_layout()
        plt.savefig(args.output_dir / "calibration_by_head.png", dpi=180)
        plt.close()
    (args.output_dir / "README.md").write_text(
        "# CORAL attention-site localization\n\n"
        "`metrics.csv` reports per-RBP, macro-RBP, and pooled candidate-site discrimination for each saved final-layer head. "
        "The primary score is attention enrichment at `clip_index`: nucleotide attention density multiplied by window length (1 = uniform attention). "
        "AUROC/AUPRC compare observed eCLIP sites to the benchmark's matched control candidates, so they are conditional evaluation metrics, not genome-wide probabilities. "
        "`calibration.csv` bins that score and gives the empirical crosslink fraction; `mean_profiles.csv` is descriptive only because windows are built around candidate sites.\n",
        encoding="utf-8",
    )
    print(f"Wrote {len(results)} metric rows to {args.output_dir / 'metrics.csv'}")


if __name__ == "__main__":
    main()
