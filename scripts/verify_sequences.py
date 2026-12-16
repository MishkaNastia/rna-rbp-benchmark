import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.verify.run import verify_sequences


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="verify")
def main(cfg: DictConfig) -> None:
    """Run the independent checks on the set the config names."""
    verify_sequences(cfg)


if __name__ == "__main__":
    main()
