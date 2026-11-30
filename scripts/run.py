"""Entry point: compose the Hydra config and run the pipeline."""

import logging

import hydra
from omegaconf import DictConfig, OmegaConf

log = logging.getLogger(__name__)


@hydra.main(version_base="1.3", config_path="../conf", config_name="config")
def main(cfg: DictConfig) -> None:
    log.info("Config:\n%s", OmegaConf.to_yaml(cfg, resolve=True))
    # TODO: load data -> model -> inference -> evaluation


if __name__ == "__main__":
    main()
