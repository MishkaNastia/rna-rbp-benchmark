"""Step 4 of the linear probing experiment: one probe (RBP x feature set).

Run from the repository root in the project (pixi) environment::

    python linear_probing/scripts/probe.py --task-index 0          # task i: RBP i // 10, set i % 10
    python linear_probing/scripts/probe.py --rbp QKI --feature-set onehot
    python linear_probing/scripts/probe.py --extension --task-index 0  # the other 48 RBPs

Writes ``<results_dir>/<RBP>/<feature set>/``: ``sweep.csv`` (every fitted C),
``predictions.parquet`` (test windows: score and leakage flags) and, last, ``metrics.json``.
A task whose ``metrics.json`` exists is skipped unless ``--overwrite``.
"""

import argparse
import json
import platform
import sys
import time
from datetime import datetime
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

import numpy as np
import pandas as pd
import sklearn

from linear_probing.config import CONFIG_FILE, load_config
from linear_probing.embed import table_hash
from linear_probing.extension import extension_rbps, group_config, group_of, load_extension
from linear_probing.leakage import train_overlap
from linear_probing.probe import (
    PROBE_CONFIG_FILE,
    feature_matrix,
    load_probe_config,
    run_probe,
    task,
)

COLUMNS = [
    "site_id",
    "RBP",
    "split",
    "label",
    "gene_id",
    "clip_index",
    "seq",
    "chrom_col",
    "start_col",
    "strand_col",
]
SPLITS = ("train", "val", "test")


def main() -> None:
    """Fit, select, score and write one probe."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--task-index", type=int, help="probe task (RBP-major order)")
    parser.add_argument("--rbp")
    parser.add_argument("--feature-set")
    parser.add_argument("--overwrite", action="store_true", help="replace a finished task")
    parser.add_argument(
        "--extension", action="store_true", help="the 48 RBPs of extension.yaml (480 tasks)"
    )
    parser.add_argument("--config", default=str(CONFIG_FILE), help="shared config YAML")
    parser.add_argument("--probe-config", default=str(PROBE_CONFIG_FILE), help="probe YAML")
    args = parser.parse_args()

    cfg = load_config(args.config)
    pcfg = load_probe_config(cfg, args.probe_config)
    if args.extension:
        ext = load_extension(cfg)
        rbps = extension_rbps(ext)
    else:
        rbps = (REPO / pcfg["selected_rbps"]).read_text().split()
    if args.task_index is not None:
        rbp, feature_set = task(args.task_index, rbps, pcfg["feature_sets"])
    elif args.rbp and args.feature_set:
        rbp, feature_set = args.rbp, args.feature_set
    else:
        parser.error("give --task-index, or --rbp and --feature-set")
    if rbp not in rbps or feature_set not in pcfg["feature_sets"]:
        parser.error(f"unknown RBP or feature set: {rbp}, {feature_set}")
    if args.extension:
        group = group_of(ext, rbp)
        cfg = group_config(cfg, ext, group)
        table_rbps, results_dir = ext["groups"][group], ext["paths"]["results_dir"]
    else:
        table_rbps, results_dir = rbps, pcfg["results_dir"]
    out = Path(results_dir) / rbp / feature_set
    if (out / "metrics.json").exists() and not args.overwrite:
        print(f"{rbp} {feature_set}: done already ({out}); skipped")
        return

    began = time.perf_counter()
    sites_dir = Path(cfg["paths"]["sites_dir"])
    manifest = json.loads((sites_dir / "manifest.json").read_text())
    sites = pd.read_parquet(sites_dir / "sites.parquet", columns=COLUMNS)
    digest = table_hash(sites)
    if digest != manifest["table_hash"] or len(sites) != manifest["sites"]:
        raise SystemExit("the site table differs from its manifest")
    if sorted(manifest["rbps"]) != sorted(table_rbps):
        raise SystemExit("the site table's RBPs differ from the expected ones")
    rows = np.flatnonzero((sites["RBP"] == rbp).to_numpy())
    mine = sites.iloc[rows]
    features = feature_matrix(
        feature_set,
        rows,
        mine["seq"].tolist(),
        cfg["paths"]["embedding_dir"],
        digest,
        len(sites),
    )
    x = {s: features[(mine["split"] == s).to_numpy()] for s in SPLITS}
    y = {s: mine.loc[mine["split"] == s, "label"].to_numpy() for s in SPLITS}
    loaded = time.perf_counter() - began
    print(f"{rbp} {feature_set}: " + ", ".join(f"{s} {x[s].shape}" for s in SPLITS), flush=True)

    metrics, sweep, test_scores = run_probe(x, y, pcfg["probe"])
    out.mkdir(parents=True, exist_ok=True)
    sweep.to_csv(out / "sweep.csv", index=False)
    if test_scores is not None:
        test = mine[mine["split"] == "test"]
        flags = train_overlap(mine, cfg["data"]["length"])
        predictions = test[["site_id", "gene_id", "label"]].assign(score=test_scores)
        predictions = predictions.join(flags)
        predictions.to_parquet(out / "predictions.parquet", index=False)
    record = {
        "rbp": rbp,
        "feature_set": feature_set,
        **metrics,
        "table_hash": digest,
        "created": datetime.now().astimezone().isoformat(timespec="seconds"),
        "seconds": {"load": round(loaded, 1), "total": round(time.perf_counter() - began, 1)},
        "versions": {
            "python": platform.python_version(),
            "sklearn": sklearn.__version__,
            "numpy": np.__version__,
        },
        "settings": pcfg["probe"],
    }
    (out / "metrics.json").write_text(json.dumps(record, indent=2, default=str) + "\n")
    print(
        f"{rbp} {feature_set}: C={metrics['C']:g} (extended {metrics['C_extended']}, at limit "
        f"{metrics['C_at_limit']}), converged {metrics['converged']}, val AUROC "
        f"{metrics['val_auroc']:.4f}, test AUROC {metrics['test_auroc']}, "
        f"{record['seconds']['total']:.0f} s",
        flush=True,
    )


if __name__ == "__main__":
    main()
