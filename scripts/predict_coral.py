import os

import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.coral_pipeline.loading import add_coral_repo


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="coral")
def main(cfg: DictConfig) -> None:
    """Score the windows of ``cfg.predict.rbp``."""
    os.environ.setdefault("HF_HOME", cfg.paths.hf_cache_dir)  # read before transformers loads
    add_coral_repo(cfg.model.repo)
    from src.coral_pipeline.predict import predict_windows

    predict_windows(cfg)


if __name__ == "__main__":
    main()
