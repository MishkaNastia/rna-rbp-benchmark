"""Copy the context comparisons into the tracked result CSVs in ``figures/``. No inference.

Reads the outputs of ``scripts/compare_coral_rna_fm_context.py`` and
``scripts/compare_coral_hydra_rna_context.py`` (lab results tree, not distributed) and writes:

* ``04_context_units.csv``      per RBP x cell line x input: sites, positives, AUROC, AUPRC
* ``04_context_absolute.csv``   per input: mean over RBPs with its interval
* ``04_context_contrasts.csv``  per extended input minus the 201-nt control: paired summary

Only replicate-1 sites of all positives (subset ``all``) and both cell lines pooled are kept.
Run from the repository root::

    python scripts/export_context_results.py [--root $RNA_BENCHMARK_ROOT] [--out figures]
"""

import argparse
import os
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
# cohort label -> comparison folder under the root
COHORTS = {
    "RNA-FM": "results/coral_rna_fm/eclip_context_l1001_test/HepG2_K562",
    "HydraRNA (full gene)": "results/coral_hydra_rna/eclip_context_test/full_length",
    "HydraRNA (to 10 kb)": "results/coral_hydra_rna/eclip_context_test/increasing_context_100k",
}
CONTROLS = {"window", "window_201"}  # the directly encoded 201-nt input of each cohort
UNIT_COLUMNS = [
    "cell_line",
    "rbp",
    "source",
    "sites",
    "positives",
    "auroc",
    "auprc",
    "within_gene_auroc",
]
SUMMARY_COLUMNS = ["units", "rbps", "mean", "median", "ci_low", "ci_high"]
CONTRAST_COLUMNS = [
    "fixed_rbps_ci_low",
    "fixed_rbps_ci_high",
    "rbps_above_0",
    "rbps_ci_above_0",
    "rbps_ci_below_0",
    "wilcoxon_p",
]


def arm(name):
    """Readable description of one input."""
    if name in CONTROLS:
        return "201 nt window (control)"
    if name == "full_context":
        return "201 nt read from the whole pre-mRNA"
    length = 1001 if name == "context" else int(name.rsplit("_", 1)[1])
    return f"201 nt read from {length:,} nt"


def export(root):
    units, absolute, contrasts = [], [], []
    for cohort, folder in COHORTS.items():
        metrics = pd.read_csv(root / folder / "metrics.csv")
        if set(metrics.replicate) != {1}:
            raise ValueError(f"Expected replicate 1 only in {folder}")
        units.append(metrics.loc[metrics.subset == "all", UNIT_COLUMNS].assign(experiment=cohort))
        summary = pd.read_csv(root / folder / "summary.csv")
        pooled = "HepG2_K562" if "HepG2_K562" in set(summary.cell_line) else "all"
        summary = summary[(summary.cell_line == pooled) & (summary.subset == "all")]
        source = summary[summary.kind == "source"]
        absolute.append(
            source[["name", "metric", *SUMMARY_COLUMNS]].assign(
                experiment=cohort, arm=source.name.map(arm)
            )[["experiment", "name", "arm", "metric", *SUMMARY_COLUMNS]]
        )
        diff = summary[summary.kind == "difference"]
        diff = diff[diff.name.str.split(" - ").str[1].isin(CONTROLS)]
        contrasts.append(
            diff[["name", "metric", *SUMMARY_COLUMNS, *CONTRAST_COLUMNS]].assign(experiment=cohort)[
                ["experiment", "name", "metric", *SUMMARY_COLUMNS, *CONTRAST_COLUMNS]
            ]
        )
    return {
        "04_context_units": pd.concat(units, ignore_index=True),
        "04_context_absolute": pd.concat(absolute, ignore_index=True),
        "04_context_contrasts": pd.concat(contrasts, ignore_index=True),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--root",
        type=Path,
        default=Path(os.environ.get("RNA_BENCHMARK_ROOT", Path.home() / "rna_benchmark")),
    )
    parser.add_argument("--out", type=Path, default=REPO / "figures")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    for name, frame in export(args.root).items():
        frame.to_csv(args.out / f"{name}.csv", index=False)
        print(f"{name}.csv: {len(frame)} rows")
