"""Print the arguments of one HydraRNA context job, for ``scripts/slurm/hydra_rna_context.sbatch``.

The HydraRNA environment cannot read this repository's configs, so the job resolves its
arguments with this script first, in ours. Takes the job's Hydra overrides and prints, on one
line: ``complete`` (every selected file already scored) or ``todo``, the HydraRNA checkpoint
and dictionary, ``genes.csv``, the slice table (all files, or the ``context.file_index`` file),
the store folder, and the encoding settings (slice length, maximum length, batch tokens,
checked batches, input limit or ``none``). Run from the repository root::

    python scripts/hydra_rna_context_job.py context.experiment=full_length
"""

import sys

import pandas as pd

from src.config import load_config
from src.coral_pipeline.hydra_rna_context import inputs_dir, output_dir, states_dir, unit_name


def main() -> None:
    cfg = load_config("coral_hydra_rna_context", sys.argv[1:])
    inputs = inputs_dir(cfg)
    if not (inputs / "summary.json").exists():
        raise SystemExit(
            f"{inputs} holds no finished inputs: run prepare_coral_hydra_rna_context.py"
        )
    coverage = pd.read_csv(inputs / "coverage.csv").to_dict("records")
    index = cfg.context.file_index
    rows = coverage if index is None else [coverage[index]]
    unit = None if index is None else unit_name(rows[0])
    done = all(
        (output_dir(cfg, r["cell_line"], r["rbp"], r["replicate"]) / "complete.json").exists()
        for r in rows
        if r["eligible_sites"] > 0
    )
    slices = inputs / ("slices.csv" if unit is None else f"slices/{unit}.csv")
    values = [
        "complete" if done else "todo",
        cfg.model.checkpoint,
        cfg.model.dictionary,
        inputs / "genes.csv",
        slices,
        states_dir(cfg, unit),
        cfg.context.slice_length,
        cfg.rna.max_length,
        cfg.encode.batch_tokens,
        cfg.encode.check_batches,
        "none" if cfg.encode.limit_inputs is None else cfg.encode.limit_inputs,
    ]
    print(*values)


if __name__ == "__main__":
    main()
