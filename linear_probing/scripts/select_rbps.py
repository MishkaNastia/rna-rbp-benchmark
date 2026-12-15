"""Step 1 of the linear probing experiment: draw the RBPs and check their splits.

Run from the repository root in the project (pixi) environment::

    python linear_probing/scripts/select_rbps.py               # selection.yaml + config.yaml
    python linear_probing/scripts/select_rbps.py --overwrite   # replace existing outputs

Writes ``linear_probing/selected_rbps.txt`` and, in ``linear_probing/selection/``,
``selection.json``, ``split_counts.csv`` and ``split_overlaps.csv``
(see :func:`linear_probing.selection.write_selection`). It also compares the draw with the
site table's ``selection.json`` when that exists. It exits with status 1 if a check fails.
"""

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from linear_probing.config import CONFIG_FILE, load_config
from linear_probing.selection import (
    SELECTION_CONFIG_FILE,
    load_selection_config,
    run_selection,
    write_selection,
)


def main() -> int:
    """Draw, check, write and summarise; return the exit status."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--config", default=str(CONFIG_FILE), help="shared config YAML")
    parser.add_argument(
        "--selection-config", default=str(SELECTION_CONFIG_FILE), help="step 1 config YAML"
    )
    parser.add_argument("--overwrite", action="store_true", help="replace existing outputs")
    args = parser.parse_args()

    cfg = load_config(args.config)
    sel = load_selection_config(args.selection_config)
    result = run_selection(cfg, sel)
    files = write_selection(result, cfg, sel, overwrite=args.overwrite)

    info = result.selection
    print(f"candidates {len(info['candidates'])}, eligible {len(info['eligible'])}")
    print(f"not eligible: {sorted(set(info['candidates']) - set(info['eligible']))}")
    print(f"drawn order: {info['drawn_order']}")
    print(f"selected ({len(info['selected'])}): {info['selected']}")

    earlier = Path(cfg["paths"]["sites_dir"]) / "selection.json"
    if earlier.exists():
        same = json.loads(earlier.read_text())["selected"] == info["selected"]
        print(f"same RBPs as the site table ({earlier}): {same}")

    for name, passed in result.checks.items():
        print(f"{'PASS' if passed else 'FAIL'}  {name}")
    for name, path in files.items():
        print(f"{name}: {path}")
    return 0 if all(result.checks.values()) else 1


if __name__ == "__main__":
    sys.exit(main())
