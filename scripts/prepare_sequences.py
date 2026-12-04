"""Make data: the RNA sequence set of ``data.split`` for one ``data.length`` (``conf/prepare.yaml``).

Run from the repository root::

    python scripts/prepare_sequences.py                       # data.length from conf/data/
    python scripts/prepare_sequences.py data.length=101
    python scripts/prepare_sequences.py -m data.length=21,51,101,201,301,601,1001
    python scripts/prepare_sequences.py data.length=201 --cfg job --resolve   # config only

The work is :func:`src.data.prepare.prepare_sequences`; this script only adds Hydra (overrides,
run folder, log). Outputs: one ``<RBP>/<split>.parquet`` per RBP in ``paths.rbp_sequences_dir``
(``<root>/sequences/L<length>``) and the run's records, with this run's part of Hydra's log, in
``paths.sequence_report_dir`` (``<root>/sequences/reports/L<length>/<split>``).
"""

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
