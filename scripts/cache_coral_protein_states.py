"""Save the protein token states of CORAL's fine-tuned ESM-2 (``conf/coral.yaml``).

Run from the repository root, in the CORAL environment::

    python scripts/cache_coral_protein_states.py protein_states.output=<new file>.pt

The work is :func:`src.coral_pipeline.proteins.save_protein_states`; this script only adds
Hydra.
"""

import os

import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.coral_pipeline.loading import add_coral_repo


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="coral")
def main(cfg: DictConfig) -> None:
    """Encode ``cfg.protein_states.fasta`` and write ``cfg.protein_states.output``."""
    os.environ.setdefault("HF_HOME", cfg.paths.hf_cache_dir)  # read before transformers loads
    add_coral_repo(cfg.model.repo)
    from src.coral_pipeline.proteins import save_protein_states

    save_protein_states(cfg)


if __name__ == "__main__":
    main()
