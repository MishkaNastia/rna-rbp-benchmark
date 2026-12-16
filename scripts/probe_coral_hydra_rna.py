import hydra
from omegaconf import DictConfig

from src.config import CONF_DIR


@hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="coral_hydra_rna")
def main(cfg: DictConfig) -> None:
    """Run ``probe_memory(cfg)`` and print one line per pair."""
    from src.coral_pipeline.train_hydra_rna import probe_memory

    for row in probe_memory(cfg):
        print(
            f"rna_tokens={row['rna_tokens']} protein_tokens={row['protein_tokens']} "
            f"peak={row['peak_gb']} GB step={row['seconds']} s"
        )


if __name__ == "__main__":
    main()
