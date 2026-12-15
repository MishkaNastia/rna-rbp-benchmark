"""Score a fold's validation pairs with a HydraRNA CORAL checkpoint (``conf/coral_hydra_rna.yaml``).

Run from the repository root, in the ``rna-rbp-benchmark`` environment::

    python scripts/evaluate_coral_hydra_rna.py
    python scripts/evaluate_coral_hydra_rna.py evaluate.checkpoint=/path/to/epoch-4.pt

The work is :func:`src.coral_pipeline.train_hydra_rna.evaluate_hydra_rna`; this script only adds
Hydra (overrides, run folder, log).
"""

import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="coral_hydra_rna")
def main(cfg: DictConfig) -> None:
    """Run ``evaluate_hydra_rna(cfg)``."""
    from src.coral_pipeline.train_hydra_rna import evaluate_hydra_rna

    evaluate_hydra_rna(cfg)


if __name__ == "__main__":
    main()
