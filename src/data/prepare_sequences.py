"""Prepare the RNA sequence dataset for one sequence length (Step 9 entry point).

Run from the repository root::

    python -m src.data.prepare_sequences                       # data.length from conf/data/
    python -m src.data.prepare_sequences data.length=101
    python -m src.data.prepare_sequences -m data.length=21,51,101,201,301,601,1001

Each run checks ``data.length`` and derives the window radius, discovers the rbpkit split
files of ``data.split`` (``data.protocol`` x ``data.cell_lines``), processes them one at a
time with :func:`src.data.pipeline.process_file` (the same functions as the notebook),
appends every file's sites to a Parquet file, validates the written dataset, and only then
moves the outputs into ``paths.sequence_set_dir``:

- ``sequences.parquet``: the site table (:data:`src.data.schema.FINAL_DTYPES`)
- ``summary.csv``: one row per source file (counts, exclusions, checks, time, memory)
- ``excluded.parquet``: sites removed because their gene is shorter than ``data.length``
- ``sources.csv``: size, modification time and SHA-256 of every source file, taken before
  processing; the run checks that the files are unchanged afterwards
- ``config.yaml`` (resolved configuration) and ``prepare_sequences.log``

Before processing, every selected source file is checked to be a readable rbpkit split
file (:func:`src.data.validation.check_source_files`), so a bad file stops the run early.

Hydra also keeps the configuration and log in its run folder (``hydra.run.dir``).
:func:`prepare_sequences` itself does not need Hydra: tests and notebooks call it with a
config from :func:`src.config.load_config`.
"""

from __future__ import annotations

import logging
import os
import shutil
import time
from dataclasses import dataclass
from pathlib import Path

import pandas as pd
from omegaconf import DictConfig, OmegaConf
from omegaconf.errors import InterpolationResolutionError

from src.config import CONF_DIR
from src.data.checks import check_files_unchanged, check_sequences_file, require_checks
from src.data.discover import dataset_dirs, discover_split_files, select_files
from src.data.pipeline import file_fingerprints, write_site_tables
from src.data.sequence_set import (
    CONFIG_FILE,
    EXCLUDED_FILE,
    LOG_FILE,
    OUTPUT_FILES,
    SEQUENCES_FILE,
    SOURCES_FILE,
    SUMMARY_FILE,
)
from src.data.validation import check_source_files
from src.data.windows import window_radius

log = logging.getLogger(__name__)

__all__ = [
    "OUTPUT_FILES",
    "PreparedSequences",
    "prepare_sequences",
    "resolved_config_yaml",
    "select_source_files",
]


@dataclass(frozen=True)
class PreparedSequences:
    """Result of :func:`prepare_sequences`.

    Attributes
    ----------
    out_dir : Path
        Folder with the outputs (``paths.sequence_set_dir``).
    summary : pandas.DataFrame
        Per-file summary (also in ``summary.csv``).
    checks : dict of str to bool
        Validation of the written dataset (all passed, otherwise nothing was written).
    issues : pandas.DataFrame
        Missing or unexpected source files reported by discovery.
    seconds : float
        Wall-clock time of the run.
    """

    out_dir: Path
    summary: pd.DataFrame
    checks: dict[str, bool]
    issues: pd.DataFrame
    seconds: float

    @property
    def sequences(self) -> Path:
        """Path of ``sequences.parquet``."""
        return self.out_dir / SEQUENCES_FILE


def resolved_config_yaml(cfg: DictConfig) -> str:
    """The configuration as YAML with interpolations resolved.

    ``paths.output_dir`` points to the Hydra run folder and only resolves inside a Hydra
    run; outside one it is saved as null.

    Parameters
    ----------
    cfg : DictConfig
        Composed configuration.

    Returns
    -------
    str
        YAML text.
    """
    try:
        return OmegaConf.to_yaml(cfg, resolve=True)
    except InterpolationResolutionError:
        copy = OmegaConf.create(OmegaConf.to_container(cfg, resolve=False))
        OmegaConf.update(copy, "paths.output_dir", None, force_add=True)
        return OmegaConf.to_yaml(copy, resolve=True)


def select_source_files(cfg: DictConfig) -> tuple[pd.DataFrame, pd.DataFrame]:
    """The source files a run processes: discovered files of ``data.split``, then selected.

    Discovery covers ``data.protocol`` x ``data.cell_lines`` under ``paths.clip_dir``; then
    ``preprocessing.files`` (selectors) and ``preprocessing.max_files`` apply.

    Parameters
    ----------
    cfg : DictConfig
        Full configuration.

    Returns
    -------
    files : pandas.DataFrame
        Selected files (discovery table rows, with ``path``).
    issues : pandas.DataFrame
        Missing or unexpected files reported by discovery.
    """
    datasets = dataset_dirs(cfg.data.protocol, cfg.data.cell_lines)
    found = discover_split_files(cfg.paths.clip_dir, datasets, cfg.data.splits, cfg.data.replicates)
    files = select_files(found.files, cfg.data.split, cfg.preprocessing.files)
    if cfg.preprocessing.max_files is not None:
        files = files.head(int(cfg.preprocessing.max_files))
    return files, found.issues


def prepare_sequences(cfg: DictConfig, log_file: str | Path | None = None) -> PreparedSequences:
    """Build, validate and save the sequence dataset for ``cfg.data.length``.

    Parameters
    ----------
    cfg : DictConfig
        Full configuration (``paths``, ``data``, ``preprocessing``).
    log_file : str or Path, optional
        Log file of this run, copied next to the outputs at the end.

    Returns
    -------
    PreparedSequences
        Where the outputs are, the per-file summary and the validation results.

    Raises
    ------
    ValueError
        If ``data.length`` is invalid, no file is selected, a file fails a step check,
        or the written dataset fails validation (then nothing is moved into place).
    FileExistsError
        If outputs exist in ``paths.sequence_set_dir`` and ``preprocessing.overwrite`` is
        false.
    """
    start = time.perf_counter()
    length = cfg.data.length
    window = window_radius(length)
    out_dir = Path(cfg.paths.sequence_set_dir)
    existing = [name for name in OUTPUT_FILES if (out_dir / name).exists()]
    if existing and not cfg.preprocessing.overwrite:
        raise FileExistsError(
            f"{out_dir} already has {existing}; set preprocessing.overwrite=true to replace"
        )
    log.info("sequence length %d (window radius %d), split %s", length, window, cfg.data.split)
    log.info("output folder %s", out_dir)

    files, issues = select_source_files(cfg)
    for issue in issues.itertuples(index=False):
        where = "/".join(str(v) for v in (issue.dataset, issue.rbp) if pd.notna(v))
        log.warning(
            "discovery: %s %s%s: %s",
            issue.kind,
            issue.item,
            f" in {where}" if where else "",
            issue.detail,
        )
    if files.empty:
        raise ValueError(f"No {cfg.data.split} files selected under {cfg.paths.clip_dir}")
    log.info(
        "%d %s files: %s",
        len(files),
        cfg.data.split,
        files.groupby("cell_line")["rbp"].nunique().to_dict() | {"files": len(files)},
    )

    readiness = check_source_files(files["path"])
    for name, passed in readiness.items():
        log.info("source check %s: %s", "PASS" if passed else "FAIL", name)
    require_checks(readiness)

    staging = out_dir.parent / f".{out_dir.name}.staging-{os.getpid()}"
    if staging.exists():
        shutil.rmtree(staging)
    staging.mkdir(parents=True)
    try:
        sources = file_fingerprints(files["path"])
        sources.to_csv(staging / SOURCES_FILE, index=False)
        log.info(
            "fingerprinted %d source files (%.1f GB)", len(sources), sources["size"].sum() / 1e9
        )
        summary = write_site_tables(
            files["path"],
            window,
            staging / SEQUENCES_FILE,
            staging / EXCLUDED_FILE,
            drop_columns=cfg.preprocessing.drop_columns,
            splits=cfg.data.splits,
            validate=cfg.preprocessing.validate,
        )
        summary.to_csv(staging / SUMMARY_FILE, index=False)
        checks = check_sequences_file(staging / SEQUENCES_FILE, summary, length)
        unchanged = check_files_unchanged(sources, file_fingerprints(files["path"]))
        checks.update({f"source files: {name}": passed for name, passed in unchanged.items()})
        for name, passed in checks.items():
            log.info("validation %s: %s", "PASS" if passed else "FAIL", name)
        require_checks(checks)
        (staging / CONFIG_FILE).write_text(resolved_config_yaml(cfg))

        out_dir.mkdir(parents=True, exist_ok=True)
        for name in (SEQUENCES_FILE, SUMMARY_FILE, EXCLUDED_FILE, SOURCES_FILE, CONFIG_FILE):
            os.replace(staging / name, out_dir / name)
    finally:
        shutil.rmtree(staging, ignore_errors=True)

    seconds = time.perf_counter() - start
    log.info(
        "wrote %d sites from %d files to %s in %.0f s (peak memory %.1f GB per file)",
        int(summary["final sites"].sum()),
        len(summary),
        out_dir / SEQUENCES_FILE,
        seconds,
        summary["peak_gb"].max(),
    )
    if log_file is not None and Path(log_file).exists():
        shutil.copyfile(log_file, out_dir / LOG_FILE)
    return PreparedSequences(out_dir, summary, checks, issues, seconds)


def main() -> None:
    """Hydra entry point: ``python -m src.data.prepare_sequences [overrides]``."""
    import hydra
    from hydra.core.hydra_config import HydraConfig

    @hydra.main(version_base="1.3", config_path=str(CONF_DIR), config_name="config")
    def run(cfg: DictConfig) -> None:
        hydra_cfg = HydraConfig.get()
        prepare_sequences(cfg, Path(hydra_cfg.runtime.output_dir) / f"{hydra_cfg.job.name}.log")

    run()


if __name__ == "__main__":
    main()
