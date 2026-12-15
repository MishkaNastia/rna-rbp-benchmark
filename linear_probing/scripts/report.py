"""Step 5 of the linear probing experiment: evaluate the probes and write the summary.

Run from the repository root in the project (pixi) environment, after step 4::

    python linear_probing/scripts/report.py           # the first 15 RBPs -> <summary_dir>
    python linear_probing/scripts/report.py --all63   # all 63 (extension.yaml summary_dir)

Reads ``<results_dir>``; writes tables, figures and ``report.md`` to ``<summary_dir>``
(``linear_probing/probe.yaml``). Finished probes are summarised even if some are missing; the
missing ones are listed in ``report.md`` and ``summary.json``.
"""

import argparse
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

import pandas as pd

from linear_probing.config import CONFIG_FILE, load_config
from linear_probing.extension import extension_rbps, load_extension
from linear_probing.probe import PROBE_CONFIG_FILE, load_probe_config
from linear_probing.report import summarise


def main() -> None:
    """Build the step-5 summary."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--config", default=str(CONFIG_FILE), help="shared config YAML")
    parser.add_argument("--probe-config", default=str(PROBE_CONFIG_FILE), help="probe YAML")
    parser.add_argument(
        "--all63", action="store_true", help="the first 15 and the extension's 48 together"
    )
    args = parser.parse_args()
    cfg = load_config(args.config)
    pcfg = load_probe_config(cfg, args.probe_config)
    rbps = (REPO / pcfg["selected_rbps"]).read_text().split()
    overlaps_file = REPO / "linear_probing" / "selection" / "split_overlaps.csv"
    overlaps = pd.read_csv(overlaps_file) if overlaps_file.exists() else None
    if args.all63:
        ext = load_extension(cfg)
        others = extension_rbps(ext)
        info = summarise(
            [pcfg["results_dir"], ext["paths"]["results_dir"]],
            ext["paths"]["summary_dir"],
            sorted(rbps + others),
            pcfg["feature_sets"],
            pcfg["bootstrap"],
            overlaps,
            subsets={"first 15": rbps, "other 48": others},
            title="Linear probing of frozen encoders on HepG2 eCLIP: all 63 RBPs",
        )
        summary_dir = ext["paths"]["summary_dir"]
    else:
        info = summarise(
            pcfg["results_dir"],
            pcfg["summary_dir"],
            rbps,
            pcfg["feature_sets"],
            pcfg["bootstrap"],
            overlaps,
            title="Linear probing of frozen encoders on HepG2 eCLIP: the 15 selected RBPs",
        )
        summary_dir = pcfg["summary_dir"]
    print(
        f"{info['probes_finished']} of {info['probes_expected']} probes summarised "
        f"({info['probes_converged']} converged); missing: {info['missing'] or 'none'}; "
        f"written to {summary_dir}"
    )


if __name__ == "__main__":
    main()
