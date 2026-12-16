import os

import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="coral_rna_fm")
def main(cfg: DictConfig) -> None:
    """Run ``train_rna_fm(cfg)``."""
    os.environ.setdefault("HF_HOME", cfg.paths.hf_cache_dir)  # read before transformers loads
    from src.coral_pipeline.train_rna_fm import train_rna_fm

    train_rna_fm(cfg)


if __name__ == "__main__":
    main()
