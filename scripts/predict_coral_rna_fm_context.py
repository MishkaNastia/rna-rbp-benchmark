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
