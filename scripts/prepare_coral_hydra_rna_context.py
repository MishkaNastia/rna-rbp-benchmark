"""Write HydraRNA's inputs and the slices to cut for one HydraRNA context experiment.

Run from the repository root, in the pixi environment (``conf/coral_hydra_rna_context.yaml``)::

    python scripts/prepare_coral_hydra_rna_context.py
    python scripts/prepare_coral_hydra_rna_context.py "preprocessing.files=[{rbp: QKI}]"

The work is :func:`src.coral_pipeline.hydra_rna_context.prepare_context_inputs`; this script only
adds Hydra (overrides, run folder, log).
"""

import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.coral_pipeline.hydra_rna_context import prepare_context_inputs


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="coral_hydra_rna_context")
def main(cfg: DictConfig) -> None:
    """Run ``prepare_context_inputs(cfg)``."""
    prepare_context_inputs(cfg)


if __name__ == "__main__":
    main()
