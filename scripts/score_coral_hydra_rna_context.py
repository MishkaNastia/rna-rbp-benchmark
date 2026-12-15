"""Score the saved HydraRNA slices of one context experiment with the HydraRNA CORAL variant.

Run from the repository root, in the ``coral-rna-fm`` environment
(``conf/coral_hydra_rna_context.yaml``), after ``scripts/encode_hydra_rna_context.py``::

    PYTHONPATH=. python scripts/score_coral_hydra_rna_context.py context.experiment=full_length
    PYTHONPATH=. python scripts/score_coral_hydra_rna_context.py \
        context.experiment=increasing_context context.file_index=0 context.states_dir=$TMPDIR/x

The work is :func:`src.coral_pipeline.hydra_rna_context_score.score_context`; this script only
adds Hydra (overrides, run folder, log).
"""

import os

import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.coral_pipeline.loading import add_coral_repo


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="coral_hydra_rna_context")
def main(cfg: DictConfig) -> None:
    """Run ``score_context(cfg)``."""
    os.environ.setdefault("HF_HOME", cfg.paths.hf_cache_dir)  # read before transformers loads
    add_coral_repo(cfg.model.coral_repo)  # the module imports CORAL's code
    from src.coral_pipeline.hydra_rna_context_score import score_context

    score_context(cfg)


if __name__ == "__main__":
    main()
