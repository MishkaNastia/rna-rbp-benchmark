"""Train the full-length HydraRNA CORAL variant on one CORAL fold (``conf/coral_hydra_rna.yaml``).

Run from the repository root, in the ``rna-rbp-benchmark`` environment (the RNA states are read
from the cache, so HydraRNA's own environment is not needed here)::

    python scripts/train_coral_hydra_rna.py
    python scripts/train_coral_hydra_rna.py train.epochs=1 rna.use_special_tokens=false

The work is :func:`src.coral_pipeline.train_hydra_rna.train_hydra_rna`; this script only adds
Hydra (overrides, run folder, log).
"""

import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="coral_hydra_rna")
def main(cfg: DictConfig) -> None:
    """Run ``train_hydra_rna(cfg)``."""
    from src.coral_pipeline.train_hydra_rna import train_hydra_rna

    train_hydra_rna(cfg)


if __name__ == "__main__":
    main()
