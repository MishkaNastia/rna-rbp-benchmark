import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR
from src.coral_pipeline.hydra_rna_context import prepare_context_inputs


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="coral_hydra_rna_context")
def main(cfg: DictConfig) -> None:
    """Run ``prepare_context_inputs(cfg)``."""
    prepare_context_inputs(cfg)


if __name__ == "__main__":
    main()
