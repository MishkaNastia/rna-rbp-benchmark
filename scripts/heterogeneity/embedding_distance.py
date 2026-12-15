"""Stage 7: distance from each RBP to CORAL's training proteins in CORAL's own ESM-2 space.

Needs torch, so run it from the repository root in the CORAL conda environment
(``docs/CORAL.md``), not in the pixi environment (``conf/heterogeneity.yaml``)::

    python scripts/heterogeneity/embedding_distance.py

The work is :func:`src.heterogeneity.embedding_distance.embedding_distance`; this script only
adds Hydra (overrides, run folder, log).
"""

import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.heterogeneity.embedding_distance import embedding_distance


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="heterogeneity")
def main(cfg: DictConfig) -> None:
    """Pool both protein-state caches and summarise the distances."""
    embedding_distance(cfg)


if __name__ == "__main__":
    main()
