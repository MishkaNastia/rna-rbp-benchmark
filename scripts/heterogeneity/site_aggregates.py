"""Stage 2: per-experiment aggregates of the site-level features on the P2 population.

Run from the repository root, in the pixi environment (``conf/heterogeneity.yaml``)::

    python scripts/heterogeneity/site_aggregates.py

The work is :func:`src.heterogeneity.aggregates.site_aggregates`; this script only adds Hydra
(overrides, run folder, log).
"""

import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.heterogeneity.aggregates import site_aggregates


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="heterogeneity")
def main(cfg: DictConfig) -> None:
    """Stage 2: per-experiment aggregates of the site-level features on the P2 population."""
    site_aggregates(cfg)


if __name__ == "__main__":
    main()
