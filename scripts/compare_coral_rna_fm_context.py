"""Compare the inputs of the RNA-FM context experiment and earlier runs on the same sites.

Run from the repository root, in the pixi environment (``conf/coral_rna_fm_context.yaml``),
after ``scripts/predict_coral_rna_fm_context.py``::

    python scripts/compare_coral_rna_fm_context.py "data.cell_lines=[HepG2,K562]"

The work is :func:`src.coral_pipeline.rna_fm_context_compare.compare_context`; this script only
adds Hydra (overrides, run folder, log).
"""

import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.coral_pipeline.rna_fm_context_compare import compare_context


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="coral_rna_fm_context")
def main(cfg: DictConfig) -> None:
    """Run ``compare_context(cfg)``."""
    compare_context(cfg)


if __name__ == "__main__":
    main()
