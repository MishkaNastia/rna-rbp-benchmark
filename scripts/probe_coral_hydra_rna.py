"""Measure forward+backward GPU memory of the heaviest pairs (``conf/coral_hydra_rna.yaml``).

Run from the repository root, in the ``rna-rbp-benchmark`` environment, on a GPU. It uses random
states of the real shapes, so it needs no embedding cache and can size the training job first::

    python scripts/probe_coral_hydra_rna.py
    python scripts/probe_coral_hydra_rna.py probe.pairs=5

The work is :func:`src.coral_pipeline.train_hydra_rna.probe_memory`; this script only adds Hydra
(overrides, run folder, log) and prints the rows.
"""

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
