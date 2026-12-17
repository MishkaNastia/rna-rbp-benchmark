"""Compare a rescoring of a MuSIC checkpoint with the reported results.

A rescore writes ``$RNA_BENCHMARK_ROOT/rescored/music/<model>/heldout_scores.json``
(``scripts/slurm/music/score.sbatch``). This script checks it against the reported numbers and
prints the largest difference per block. It writes nothing and never touches the reported files.

Two references, because not everyone has the lab store:

* ``--reference figures`` (default) compares against the CSVs tracked in this repository,
  ``figures/05_music_{headline,per_rbp}.csv``. They are rounded to six decimals, hence the
  looser default tolerance. This is the reference an outside reproducer has.
* ``--reference results`` compares against the full-precision JSON under
  ``$RNA_BENCHMARK_ROOT/results/music/``, and additionally compares the per-window scores in
  ``predictions/music/<model>/heldout_predictions.npz``.

    python scripts/music/compare_rescored.py
    python scripts/music/compare_rescored.py --model centre_20k --reference results

Exits non-zero if any compared value differs by more than the tolerance, so it can gate a
reproduction. Both AUROCs are checked: the average over the 63 RBPs (the headline number) and
the pooled AUROC over all 515,398 windows. See docs/MUSIC.md.
"""

import argparse
import csv
import json
import os
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
MODELS = ("gpool_5k", "centre_5k", "centre_20k")
#: The reported file per model. gpool_5k was scored twice: its first pass wrote
#: heldout_scores.json with no control and a flat layout, and the reported numbers (and the saved
#: predictions) come from the later --identity-control pass. See docs/MUSIC.md, "Determinism".
REPORTED = {
    "gpool_5k": "heldout_scores_control.json",
    "centre_5k": "heldout_scores.json",
    "centre_20k": "heldout_scores.json",
}
#: scoring variant -> the name it carries in the exported CSVs.
VARIANTS = {"real": "real", "identity_control": "permuted"}
#: headline key in the JSON -> column in 05_music_headline.csv.
HEADLINE = {
    "avg_auroc_over_rbps": "auroc",
    "auroc_pooled_all_windows": "auroc_pooled",
    "avg_auprc_over_rbps": "auprc",
    "avg_balanced_accuracy_over_rbps": "balanced_accuracy",
    "avg_f1_macro_over_rbps": "f1_macro",
}
#: per-RBP key in the JSON -> column in 05_music_per_rbp.csv.
PER_RBP = {k: k for k in ("auroc", "auprc", "balanced_accuracy", "f1_macro")}


def parse_args():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument(
        "--root", type=Path, default=None, help="default: $RNA_BENCHMARK_ROOT, else ~/rna_benchmark"
    )
    ap.add_argument(
        "--model", action="append", choices=MODELS, help="repeatable; default: all three"
    )
    ap.add_argument(
        "--reference",
        choices=("figures", "results"),
        default="figures",
        help="what to compare against (default: the CSVs in figures/)",
    )
    ap.add_argument(
        "--tolerance",
        type=float,
        default=None,
        help="largest accepted absolute difference. Default: 1e-6 against figures/ "
        "(six-decimal rounding costs up to 5e-7), 1e-9 against results/ "
        "(scoring is deterministic)",
    )
    return ap.parse_args()


def csv_reference(model: str) -> dict:
    """The tracked CSVs, in the shape of a scores JSON."""
    name = model.replace("_", " ")
    out: dict = {v: {"headline": {}, "per_rbp": {}} for v in VARIANTS.values()}
    with (REPO / "figures" / "05_music_headline.csv").open() as f:
        for row in csv.DictReader(f):
            if row["model"] == name:
                out[row["variant"]]["headline"] = {k: float(row[c]) for k, c in HEADLINE.items()}
    with (REPO / "figures" / "05_music_per_rbp.csv").open() as f:
        for row in csv.DictReader(f):
            if row["model"] == name:
                out[row["variant"]]["per_rbp"][row["rbp"]] = {
                    k: float(row[c]) for k, c in PER_RBP.items()
                }
    missing = [v for v, block in out.items() if not block["headline"]]
    if missing:
        raise SystemExit(f"{model}: no rows for variant(s) {', '.join(missing)} in figures/")
    return out


def json_reference(path: Path) -> dict:
    d = json.loads(path.read_text())
    return {
        VARIANTS[v]: {
            "headline": {k: d[v]["headline"][k] for k in HEADLINE},
            "per_rbp": {r: {k: m[k] for k in PER_RBP} for r, m in d[v]["per_rbp"].items()},
        }
        for v in VARIANTS
        if v in d
    }


def differences(new: dict, old: dict) -> list[tuple[str, float, float]]:
    """(label, rescored, reported) for every metric compared, in reading order."""
    rows = []
    for variant in sorted(set(new) & set(old)):
        for key in HEADLINE:
            rows.append(
                (f"{variant}.{key}", new[variant]["headline"][key], old[variant]["headline"][key])
            )
        shared = sorted(set(new[variant]["per_rbp"]) & set(old[variant]["per_rbp"]))
        if len(shared) != 63:
            raise SystemExit(f"expected 63 RBPs on both sides, matched {len(shared)}")
        for rbp in shared:
            a, b = new[variant]["per_rbp"][rbp], old[variant]["per_rbp"][rbp]
            for key in PER_RBP:
                rows.append((f"{variant}.per_rbp.{rbp}.{key}", a[key], b[key]))
    if not rows:
        raise SystemExit("no variant in common between the rescore and the reference")
    return rows


def compare_predictions(new: Path, old: Path, tol: float) -> list[str]:
    """Per-window scores and labels, which must agree window for window."""
    import numpy as np

    if not new.exists():
        return ["  predictions: not written by the rescore, skipped"]
    if not old.exists():
        return [f"  predictions: no reported file at {old}, skipped"]
    a, b = np.load(new, allow_pickle=True), np.load(old, allow_pickle=True)
    report = []
    for key in sorted(set(a.files) & set(b.files)):
        x, y = a[key], b[key]
        if x.shape != y.shape:
            report.append(f"  predictions[{key}]: shape {x.shape} vs reported {y.shape}  MISMATCH")
        elif x.dtype.kind in "fc" and y.dtype.kind in "fc":
            worst = (
                float(np.max(np.abs(x.astype("float64") - y.astype("float64")))) if x.size else 0.0
            )
            flag = "" if worst <= tol else "  MISMATCH"
            report.append(f"  predictions[{key}]: {x.size:,d} values, max |diff| {worst:.3g}{flag}")
        else:
            same = bool((x == y).all()) if x.size else True
            report.append(
                f"  predictions[{key}]: {x.size:,d} values, identical={same}"
                + ("" if same else "  MISMATCH")
            )
    for key in sorted(set(b.files) - set(a.files)):
        report.append(f"  predictions[{key}]: in the reported file only")
    return report


def main() -> None:
    args = parse_args()
    root = args.root or Path(os.environ.get("RNA_BENCHMARK_ROOT", Path.home() / "rna_benchmark"))
    tol = (
        args.tolerance
        if args.tolerance is not None
        else (1e-6 if args.reference == "figures" else 1e-9)
    )
    print(f"reference: {args.reference}, tolerance {tol:g}")
    failures, compared = 0, 0
    for model in args.model or MODELS:
        new_dir = root / "rescored" / "music" / model
        new_json = new_dir / "heldout_scores.json"
        print(f"\n{model}")
        if not new_json.exists():
            print(f"  no rescoring at {new_json}, skipped")
            continue
        compared += 1
        old = (
            csv_reference(model)
            if args.reference == "figures"
            else json_reference(root / "results" / "music" / model / REPORTED[model])
        )
        rows = differences(json_reference(new_json), old)
        bad = [r for r in rows if abs(r[1] - r[2]) > tol]
        for label, a, b in rows:
            if label.count(".") == 1:  # the headline block, printed in full
                diff = a - b
                flag = "" if abs(diff) <= tol else "  MISMATCH"
                print(f"  {label:44} {a:.10f}  reported {b:.10f}  diff {diff:+.2e}{flag}")
        worst = max(rows, key=lambda r: abs(r[1] - r[2]))
        print(
            f"  largest of {len(rows)} compared values: {worst[0]} "
            f"{worst[1]:.10f} vs {worst[2]:.10f} ({worst[1] - worst[2]:+.2e})"
        )
        if args.reference == "results":
            for line in compare_predictions(
                new_dir / "heldout_predictions.npz",
                root / "predictions" / "music" / model / "heldout_predictions.npz",
                tol,
            ):
                print(line)
                if "MISMATCH" in line:
                    bad.append(("predictions", 0.0, 0.0))
        if bad:
            failures += 1
            print(f"  {len(bad)} value(s) outside the tolerance")
    print()
    if not compared:
        raise SystemExit("No rescoring found to compare: nothing was verified.")
    if failures:
        raise SystemExit(f"{failures} of {compared} model(s) did not reproduce within {tol:g}")
    print(f"All {compared} rescored model(s) agree with the reported results.")


if __name__ == "__main__":
    sys.exit(main())
