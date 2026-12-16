"""Stage ``check``: the audit against its sources, and the document against the audit.

Three things can drift apart and all three are checked here: the table of claims, the source
tables it was derived from, and ``docs/RESEARCH_AUDIT.md``. A number that changed upstream, a
claim the document stopped quoting and a value the document states differently all fail.
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import TYPE_CHECKING, Any

import pandas as pd

from src.analysis.audit.claims import CLAIMS_FILE
from src.analysis.audit.declared import CLAIMS
from src.analysis.audit.registry import SOURCES, format_value, present, resolve

if TYPE_CHECKING:
    from omegaconf import DictConfig

#: Written by this stage.
CHECKS_FILE = "audit_checks.csv"

#: How a claim is cited in the document.
CITATION = re.compile(r"\[([DE][0-9]?-[A-Za-z0-9_-]+)\]")


def run(cfg: DictConfig) -> None:
    """Write ``audit_checks.csv`` to ``audit.dir`` and fail if any check failed.

    Parameters
    ----------
    cfg : omegaconf.DictConfig
        ``conf/audit.yaml``.

    Raises
    ------
    FileNotFoundError
        If the ``claims`` stage has not run.
    ValueError
        If any check failed. The table is written first, so the failures can be read.
    """
    conf = cfg.audit
    root = Path(conf.root)
    out = Path(conf.dir)
    table = out / CLAIMS_FILE
    if not table.exists():
        raise FileNotFoundError(f"{table} is missing: run `python scripts/audit.py` first")

    claims = pd.read_csv(table).set_index("id")
    checks = _sources(root) + _values(claims, root, float(conf.tolerance))
    if conf.check_document:
        checks += _document(claims, Path(conf.document))

    frame = pd.DataFrame(checks)
    frame.to_csv(out / CHECKS_FILE, index=False)
    failed = frame[~frame.passed]
    print(f"{CHECKS_FILE:<22} {len(frame):>4} checks, {len(failed)} failed")
    for _, row in failed.iterrows():
        print(f"  FAILED  {row.check}: {row.detail}")
    if not failed.empty:
        raise ValueError(f"{len(failed)} of {len(frame)} audit checks failed, see {CHECKS_FILE}")


def _check(check: str, scope: str, passed: bool, detail: str = "") -> dict[str, Any]:
    """One row of ``audit_checks.csv``."""
    return {"check": check, "scope": scope, "passed": bool(passed), "detail": detail}


def _sources(root: Path) -> list[dict[str, Any]]:
    """Every source table the audit cites is where the registry says it is."""
    cited = {claim.source for claim in CLAIMS}
    rows = [
        _check(
            "source exists",
            SOURCES[key].path,
            (root / SOURCES[key].path).exists(),
            "" if (root / SOURCES[key].path).exists() else "not on this machine",
        )
        for key in sorted(cited)
    ]
    ids = [claim.id for claim in CLAIMS]
    rows.append(
        _check(
            "claim ids are unique",
            "src/analysis/audit/declared.py",
            len(set(ids)) == len(ids),
            f"{len(ids) - len(set(ids))} repeated",
        )
    )
    return rows


def _values(claims: pd.DataFrame, root: Path, tolerance: float) -> list[dict[str, Any]]:
    """Each claim's value, re-derived from its source and compared with the table."""
    rows = []
    for claim in CLAIMS:
        if claim.id not in claims.index:
            rows.append(_check("claim in the table", claim.id, False, "not in audit_claims.csv"))
            continue
        stated = claims.loc[claim.id, "value"]
        if not present(claim, root):
            rows.append(_check("claim reproduces", claim.id, False, "source not on this machine"))
            continue
        try:
            value = resolve(claim, root)
        except (KeyError, TypeError, ValueError) as error:
            # The source is there but no longer holds what the claim asks of it: a failure to
            # report, not an exception to stop on.
            rows.append(_check("claim reproduces", claim.id, False, str(error)))
            continue
        difference = abs(value - float(stated))
        rows.append(
            _check(
                "claim reproduces",
                claim.id,
                difference <= tolerance,
                "" if difference <= tolerance else f"{value!r} vs {stated!r} in the table",
            )
        )
    return rows


def _document(claims: pd.DataFrame, document: Path) -> list[dict[str, Any]]:
    """The document cites every claim it must, quotes each value, and invents none."""
    if not document.exists():
        return [_check("document exists", str(document), False, "not written yet")]
    lines = document.read_text(encoding="utf-8").splitlines()
    rows = []
    for claim in CLAIMS:
        if claim.id not in claims.index:
            continue
        cited = [line for line in lines if f"[{claim.id}]" in line]
        if not cited:
            # Claims the document must quote are checked; the rest may stay in the table alone.
            if claim.document:
                rows.append(
                    _check("document cites the claim", claim.id, False, "no [id] in the text")
                )
            continue
        written = format_value(float(claims.loc[claim.id, "value"]), claim.fmt)
        quoted = any(written in line for line in cited)
        rows.append(
            _check(
                "document quotes the value",
                claim.id,
                quoted,
                "" if quoted else f"{written} is on no line citing [{claim.id}]",
            )
        )
    known = {claim.id for claim in CLAIMS}
    unknown = sorted({found for line in lines for found in CITATION.findall(line)} - known)
    rows.append(
        _check(
            "document cites no unknown claim",
            str(document.name),
            not unknown,
            ", ".join(unknown),
        )
    )
    return rows
