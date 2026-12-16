import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.proteins.registry import prepare_proteins


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="proteins")
def main(cfg: DictConfig) -> None:
    """Run the steps named in ``cfg.proteins.steps``."""
    prepare_proteins(cfg)


if __name__ == "__main__":
    main()
