"""Check a prepared sequence set without the pipeline code (``conf/verify.yaml``).

Run from the repository root, with the overrides of the prepare run that wrote the set::

    python scripts/verify_sequences.py data.length=201 data.split=test
    python scripts/verify_sequences.py paths.sequences_dir=/storage/scratch/dbmr_luisierlab/$USER/try2
    python scripts/verify_sequences.py data.length=201 'verify.checks=[rebuild,values]'

Every check is logged PASS or FAIL; the run exits with an error if any failed. The work is
:func:`src.verify.run.verify_sequences`; this script only adds Hydra (overrides, run folder,
log).
"""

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
