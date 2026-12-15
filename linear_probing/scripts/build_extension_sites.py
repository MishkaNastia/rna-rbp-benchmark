"""Extension: the site table of one group of the other 48 HepG2 RBPs (``extension.yaml``).

Run from the repository root in the project (pixi) environment::

    python linear_probing/scripts/build_extension_sites.py --group 0

Same rules and checks as the first 15's table (``scripts/select_sites.py``), for the group's
RBPs instead of a random draw. Writes ``<output_dir>/extension/sites/group_<k>/``; the first
15's table is not touched.
"""

import argparse
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from linear_probing.config import CONFIG_FILE, load_config
from linear_probing.extension import (
    EXTENSION_FILE,
    build_group_table,
    check_groups,
    group_config,
    load_extension,
)
from linear_probing.sites import write_site_table


def main() -> None:
    """Build and write one group's site table."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--group", type=int, required=True)
    parser.add_argument("--overwrite", action="store_true", help="replace an existing table")
    parser.add_argument("--config", default=str(CONFIG_FILE), help="shared config YAML")
    parser.add_argument("--extension", default=str(EXTENSION_FILE), help="extension YAML")
    args = parser.parse_args()

    cfg = load_config(args.config)
    ext = load_extension(cfg, args.extension)
    selection = json.loads((REPO / "linear_probing" / "selection" / "selection.json").read_text())
    selected = (REPO / "linear_probing" / "selected_rbps.txt").read_text().split()
    check_groups(ext, selection["eligible"], selected)
    gcfg = group_config(cfg, ext, args.group)
    rbps = ext["groups"][args.group]
    table = build_group_table(gcfg, rbps)
    out_dir = write_site_table(table, gcfg, gcfg["paths"]["sites_dir"], overwrite=args.overwrite)

    print(f"group {args.group} ({len(rbps)} RBPs): {rbps}")
    totals = table.report.groupby("split", sort=False)[
        ["rows_selected", "dropped_alphabet", "kept", "dup_in_earlier_split", "dup_in_train"]
    ].sum()
    print(totals.to_string())
    print(f"{len(table.sites):,} windows; table hash {table.table_hash}")
    print(f"written to {out_dir}")
    if table.disrupted:
        print(f"NOTE: balance or matching beyond the limits in {table.disrupted} (as in step 1)")
    else:
        print("balance and matching within limits in every split")


if __name__ == "__main__":
    main()
