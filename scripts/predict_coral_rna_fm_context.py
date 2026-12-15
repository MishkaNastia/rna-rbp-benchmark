"""Score eCLIP sites with the RNA-FM CORAL variant, with and without window context.

Run from the repository root, in the ``coral-rna-fm`` environment (``conf/coral_rna_fm_context.yaml``)::

    PYTHONPATH=. python scripts/predict_coral_rna_fm_context.py context.file_index=0
    PYTHONPATH=. python scripts/predict_coral_rna_fm_context.py "preprocessing.files=[{rbp: QKI}]"
    PYTHONPATH=. python scripts/predict_coral_rna_fm_context.py "data.cell_lines=[K562]"

The work is :func:`src.coral_pipeline.rna_fm_context.predict_context`; this script only adds
Hydra (overrides, run folder, log).
"""

import os

import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.coral_pipeline.loading import add_coral_repo


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="coral_rna_fm_context")
def main(cfg: DictConfig) -> None:
    """Run ``predict_context(cfg)``."""
    os.environ.setdefault("HF_HOME", cfg.paths.hf_cache_dir)  # read before transformers loads
    add_coral_repo(cfg.model.repo)  # the module imports CORAL's code
    from src.coral_pipeline.rna_fm_context import predict_context

    predict_context(cfg)


if __name__ == "__main__":
    main()
