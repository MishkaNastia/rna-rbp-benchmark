from pathlib import Path

import hydra
from hydra.core.hydra_config import HydraConfig
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.data.prepare import prepare_sequences


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="prepare")
def main(cfg: DictConfig) -> None:
    """Build, validate and save the sequence set; its report gets this run's log lines."""
    hydra_cfg = HydraConfig.get()
    prepare_sequences(cfg, Path(hydra_cfg.runtime.output_dir) / f"{hydra_cfg.job.name}.log")


if __name__ == "__main__":
    main()
