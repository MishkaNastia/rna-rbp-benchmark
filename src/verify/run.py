"""Task ``verify``: check a prepared sequence set without the pipeline code (``conf/verify.yaml``).

The entry point is ``scripts/verify_sequences.py``, a Hydra wrapper around
:func:`verify_sequences`. Name the set with the overrides of the prepare run that wrote it::

    python scripts/verify_sequences.py paths.sequences_dir=<...> data.length=201 data.split=test

Tests and notebooks call :func:`verify_sequences` with a config from
:func:`src.config.load_config`.
"""

from __future__ import annotations

import logging
import time
from pathlib import Path

from omegaconf import DictConfig, OmegaConf

from src.verify.common import Check, CheckList, VerificationError, failed_checks, read_report_csv
from src.verify.genome import check_genome
from src.verify.rbpkit import Reference, read_references
from src.verify.rebuild import check_rebuild, path_meta, set_problem
from src.verify.values import check_values

log = logging.getLogger(__name__)

__all__ = ["GROUPS", "verify_sequences"]

#: Groups of checks, in the order they run.
GROUPS = ("rebuild", "genome", "values")


def _log_checks(checks: list[Check]) -> None:
    """One line per check; a failed one with what differed."""
    for check in checks:
        if check.passed:
            log.info("PASS %s", check.name)
        else:
            log.error("FAIL %s%s", check.name, f"\n{check.detail}" if check.detail else "")


def verify_sequences(cfg: DictConfig) -> list[Check]:
    """Check the set of ``cfg.data.length`` and ``cfg.data.split`` with the groups of ``cfg.verify.checks``.

    Parameters
    ----------
    cfg : DictConfig
        Config of the task (``paths``, ``data``, ``verify``): ``paths.rbp_sequences_dir`` and
        ``paths.sequence_report_dir`` name the set. Everything else about the set (length,
        split, cell lines, replicates, files) comes from its own ``config.yaml``, and each
        source file's genome and regions from its rbpkit report.

    Returns
    -------
    list of Check
        Every check that ran, all passed. Names start with their group (``rebuild:``,
        ``rbpkit:``, ``genome:``, ``values:``).

    Raises
    ------
    ValueError
        If ``verify.checks`` is empty or names an unknown group.
    FileNotFoundError
        If there is no finished set at those paths (the message says what to do).
    VerificationError
        If a check failed; its message lists the failed checks, its ``checks`` all of them.
    """
    groups = [str(group) for group in cfg.verify.checks]
    unknown = sorted(set(groups) - set(GROUPS))
    if not groups or unknown:
        raise ValueError(f"verify.checks must name some of {list(GROUPS)}, got {groups}")
    rbp_dir = Path(cfg.paths.rbp_sequences_dir)
    report_dir = Path(cfg.paths.sequence_report_dir)
    problem = set_problem(rbp_dir, report_dir, str(cfg.data.split))
    if problem is not None:
        raise FileNotFoundError(problem)
    saved = OmegaConf.load(report_dir / "config.yaml")
    summary = read_report_csv(report_dir / "summary.csv")
    length, split = int(saved.data.length), str(saved.data.split)
    files = {rbp: rbp_dir / rbp / f"{split}.parquet" for rbp in sorted(set(summary["rbp"]))}
    log.info(
        "verify %s: %s/<RBP>/%s.parquet (%d RBPs, %d source files), report %s",
        ", ".join(groups), rbp_dir, split, len(files), len(summary), report_dir,
    )  # fmt: skip
    checks: list[Check] = []

    def run(group: str, found: list[Check], started: float) -> None:
        _log_checks(found)
        passed = len(found) - len(failed_checks(found))
        log.info(
            "%s: %d of %d checks passed (%.0f s)",
            group,
            passed,
            len(found),
            time.perf_counter() - started,
        )
        checks.extend(found)

    if "rebuild" in groups:
        started = time.perf_counter()
        run("rebuild", check_rebuild(rbp_dir, report_dir), started)

    if "genome" in groups or "values" in groups:
        started = time.perf_counter()
        sources = [Path(path) for path in summary["path"]]
        found, problems = read_references(sources)
        rbpkit = CheckList("rbpkit")
        rbpkit.add(
            f"every source file has an rbpkit report with its genome and regions "
            f"({len(found)} of {len(sources)})",
            not problems,
            "\n".join(problems[:5]),
        )
        genomes = sorted({str(reference.fasta) for reference in found.values()})
        one_genome = rbpkit.add(
            f"one reference genome for the whole set ({len(genomes)} found)",
            len(genomes) == 1,
            f"genomes: {genomes}",
        )
        fasta = Path(genomes[0]) if one_genome else None
        if fasta is not None:
            rbpkit.add(f"the reference genome exists ({fasta})", fasta.is_file())
        run("rbpkit", rbpkit.checks, started)
        references: dict[tuple, Reference] = {}
        for source, reference in found.items():
            meta = path_meta(source, str(saved.data.protocol))
            if meta is not None:
                references[(meta["cell_line"], meta["rbp"], meta["replicate"], meta["split"])] = (
                    reference
                )

        if "genome" in groups:
            started = time.perf_counter()
            if fasta is not None and fasta.is_file():
                run(
                    "genome",
                    check_genome([p for p in files.values() if p.is_file()], fasta),
                    started,
                )
            else:
                log.error("genome: not run, no single reference genome to compare with")

        if "values" in groups:
            started = time.perf_counter()
            found_values = check_values(
                files,
                length=length,
                split=split,
                cell_lines=[str(c) for c in saved.data.cell_lines],
                replicates=[int(r) for r in saved.data.replicates],
                gene_id_pattern=str(cfg.verify.gene_id_pattern),
                references=references or None,
            )
            run("values", found_values, started)

    failed = failed_checks(checks)
    if failed:
        raise VerificationError(checks)
    log.info("ALL OK: %d checks passed", len(checks))
    return checks
