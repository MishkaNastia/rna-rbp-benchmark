"""Stage 5: the matched pairs and the cross-stratification of each named confounder pair.

Run from the repository root, in the pixi environment (``conf/heterogeneity.yaml``)::

    python scripts/heterogeneity/confounding.py

The work is :func:`src.heterogeneity.confounding.confounding`; this script only adds Hydra
(overrides, run folder, log).
"""

import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.heterogeneity.confounding import confounding


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="heterogeneity")
def main(cfg: DictConfig) -> None:
    """Stage 5: the matched pairs and the cross-stratification of each named confounder pair."""
    confounding(cfg)


if __name__ == "__main__":
    main()
