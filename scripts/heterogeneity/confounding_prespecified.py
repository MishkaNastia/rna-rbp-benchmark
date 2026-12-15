"""Stage 5b: confounder survival with contrast levels fixed in advance.

Run from the repository root, in the pixi environment (``conf/heterogeneity.yaml``)::

    python scripts/heterogeneity/confounding_prespecified.py

The work is :func:`src.heterogeneity.confounding_prespecified.confounding_prespecified`;
this script only adds Hydra (overrides, run folder, log).
"""

import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.heterogeneity.confounding_prespecified import confounding_prespecified


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="heterogeneity")
def main(cfg: DictConfig) -> None:
    """Stage 5b: confounder survival with contrast levels fixed in advance."""
    confounding_prespecified(cfg)


if __name__ == "__main__":
    main()
