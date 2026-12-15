"""Stage 3: performance, protein, RNA and assay characteristics in one experiment table.

Run from the repository root, in the pixi environment (``conf/heterogeneity.yaml``)::

    python scripts/heterogeneity/master_table.py

The work is :func:`src.heterogeneity.master_table.master_table`; this script only adds Hydra
(overrides, run folder, log).
"""

import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.heterogeneity.master_table import master_table


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="heterogeneity")
def main(cfg: DictConfig) -> None:
    """Stage 3: performance, protein, RNA and assay characteristics in one experiment table."""
    master_table(cfg)


if __name__ == "__main__":
    main()
