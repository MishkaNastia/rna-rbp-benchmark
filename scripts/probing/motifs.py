"""Exploratory follow-up: 4-mer enrichment at crosslink sites vs matched negatives, all 63 RBPs.

Run from the repository root in the project (pixi) environment::

    python scripts/probing/motifs.py                       # all 63 -> <motifs_dir>
    python scripts/probing/motifs.py --rbps QKI RBFOX2 --out /tmp/x   # a quick check

Reads the five site tables (the first 15's and the extension's four groups), each checked
against its manifest, and counts only the ``split`` windows (``conf/probing/motifs.yaml``).
Writes tables, figures and ``report.md`` (see :mod:`src.probing.motifs`). Specific
enrichment is relative to the RBPs analysed together, so a run on a few RBPs is a check only.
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

from src.probing.config import CONFIG_FILE, load_config
from src.probing.embed import table_hash
from src.probing.extension import extension_rbps, group_config, load_extension
from src.probing.motifs import (
    MOTIF_CONFIG_FILE,
    add_specific,
    analyse_rbp,
    load_motif_config,
    plot_profile_grid,
    plot_rbp_profiles,
    plot_shared,
    rbp_summary,
    shared_kmers,
    top_kmers,
    write_report,
)
from src.probing.report import rbp_seed
from src.probing.selection import load_selection_config

COLUMNS = ["site_id", "RBP", "split", "label", "gene_id", "clip_index", "seq"]


def site_tables(cfg: dict, selected: list[str]) -> list[tuple[str, dict, list[str]]]:
    """The five site tables: name, config with its ``sites_dir``, its RBPs."""
    ext = load_extension(cfg)
    tables = [("first 15", cfg, selected)]
    for group, rbps in sorted(ext["groups"].items()):
        tables.append((f"group {group}", group_config(cfg, ext, group), list(rbps)))
    if sorted(r for _, _, rbps in tables for r in rbps) != sorted(selected + extension_rbps(ext)):
        raise SystemExit("the tables' RBPs differ from the first 15 + the extension's 48")
    return tables


def main() -> None:
    """Count, test and report the 4-mer enrichment."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--config", default=str(CONFIG_FILE), help="shared config YAML")
    parser.add_argument("--motif-config", default=str(MOTIF_CONFIG_FILE), help="motifs YAML")
    parser.add_argument("--rbps", nargs="+", help="only these RBPs (a check; default: all 63)")
    parser.add_argument("--out", help="output folder (default: motifs_dir of the YAML)")
    args = parser.parse_args()
    began = time.perf_counter()
    cfg = load_config(args.config)
    settings = load_motif_config(cfg, args.motif_config)
    out = Path(args.out or settings["motifs_dir"])
    selected = (REPO / load_selection_config()["selected_file"]).read_text().split()
    tables = site_tables(cfg, selected)
    wanted = set(args.rbps) if args.rbps else {r for _, _, rbps in tables for r in rbps}
    unknown = wanted - {r for _, _, rbps in tables for r in rbps}
    if unknown:
        raise SystemExit(f"unknown RBPs: {sorted(unknown)}")

    enrichment, positional, infos, inputs = [], [], [], []
    for name, table_cfg, table_rbps in tables:
        todo = sorted(wanted & set(table_rbps))
        if not todo:
            continue
        sites_dir = Path(table_cfg["paths"]["sites_dir"])
        manifest = json.loads((sites_dir / "manifest.json").read_text())
        sites = pd.read_parquet(sites_dir / "sites.parquet", columns=COLUMNS)
        digest = table_hash(sites)
        if digest != manifest["table_hash"] or len(sites) != manifest["sites"]:
            raise SystemExit(f"{name}: the site table differs from its manifest")
        inputs.append({"table": name, "sites_dir": str(sites_dir), "table_hash": digest})
        sites = sites[sites["split"] == settings["split"]]
        for rbp in todo:
            mine = sites[sites["RBP"] == rbp]
            table, profile, info = analyse_rbp(
                rbp, mine, settings, rbp_seed(settings["bootstrap"]["seed"], rbp)
            )
            enrichment.append(table)
            positional.append(profile)
            infos.append(info)
            print(
                f"{rbp}: {info['windows_pos']} positive and {info['windows_neg']} negative "
                f"{settings['split']} windows, {info['genes']} genes "
                f"({time.perf_counter() - began:.0f} s)",
                flush=True,
            )
        del sites

    fdr = float(settings["fdr"])
    table = add_specific(pd.concat(enrichment, ignore_index=True))
    profiles = pd.concat(positional, ignore_index=True)
    shared = shared_kmers(table, fdr)
    top = top_kmers(table, fdr, int(settings["top"]))
    rbps = rbp_summary(table, infos, fdr)

    figures = out / "figures"
    (figures / "positional").mkdir(parents=True, exist_ok=True)
    table.to_csv(out / "enrichment.csv", index=False)
    profiles.to_parquet(out / "positional.parquet", index=False)
    pd.concat([i["offset_windows"] for i in infos]).to_csv(out / "offset_windows.csv", index=False)
    shared.to_csv(out / "shared_kmers.csv", index=False)
    top.to_csv(out / "top_kmers.csv", index=False)
    rbps.to_csv(out / "rbps.csv", index=False)

    smooth, near = int(settings["smooth"]), int(settings["near_site"])
    plot_shared(table, shared, figures / "shared_kmers.png")
    plot_profile_grid(profiles, top, figures / "positional_top.png", smooth, near)
    for rbp in sorted(wanted):
        plot_rbp_profiles(profiles, top, rbp, figures / "positional" / f"{rbp}.png", smooth, near)
    write_report(out, rbps, shared, top, settings)

    manifest = {
        "created": datetime.now().astimezone().isoformat(timespec="seconds"),
        "rbps": sorted(wanted),
        "settings": settings,
        "inputs": inputs,
        "seconds": round(time.perf_counter() - began, 1),
        "versions": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "pandas": pd.__version__,
        },
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=1) + "\n", encoding="utf-8")
    print(f"{len(wanted)} RBPs written to {out} ({manifest['seconds']:.0f} s)")


if __name__ == "__main__":
    main()
