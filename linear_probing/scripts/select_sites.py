"""Step 1 of the linear probing experiment: draw the RBPs and build the site table.

Run from the repository root in the project (pixi) environment::

    python linear_probing/scripts/select_sites.py               # linear_probing/config.yaml
    python linear_probing/scripts/select_sites.py --overwrite   # replace an existing table

Writes ``paths.sites_dir`` (see :func:`linear_probing.sites.write_site_table`). A split whose
class balance or matching moved beyond ``balance`` is listed at the end; review it before the
embeddings are made.
"""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from linear_probing.config import CONFIG_FILE, load_config
from linear_probing.sites import build_site_table, write_site_table


def main() -> None:
    """Build, write and summarise the site table."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--config", default=str(CONFIG_FILE), help="config YAML")
    parser.add_argument("--overwrite", action="store_true", help="replace an existing table")
    args = parser.parse_args()

    cfg = load_config(args.config)
    table = build_site_table(cfg)
    out_dir = write_site_table(table, cfg, cfg["paths"]["sites_dir"], overwrite=args.overwrite)

    print(f"selected RBPs ({len(table.selection['selected'])}): {table.selection['selected']}")
    totals = table.report.groupby("split", sort=False)[
        ["rows_selected", "dropped_alphabet", "kept", "dup_in_earlier_split", "dup_in_train"]
    ].sum()
    print(totals.to_string())
    print(f"table hash {table.table_hash}")
    print(f"written to {out_dir}")
    if table.disrupted:
        print(f"WARNING: balance or matching disrupted in {table.disrupted}; review before step 2")
    else:
        print("balance and matching within limits in every split")


if __name__ == "__main__":
    main()
