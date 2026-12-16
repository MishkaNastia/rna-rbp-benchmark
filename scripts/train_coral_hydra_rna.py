import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="coral_hydra_rna")
def main(cfg: DictConfig) -> None:
    """Run ``train_hydra_rna(cfg)``."""
    from src.coral_pipeline.train_hydra_rna import train_hydra_rna

    train_hydra_rna(cfg)


if __name__ == "__main__":
    main()
