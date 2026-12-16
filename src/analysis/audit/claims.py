"""Stage ``claims``: re-derive every claim of the audit and write it with its provenance."""

from __future__ import annotations

import hashlib
from pathlib import Path
from typing import TYPE_CHECKING, Any

import pandas as pd

from src.analysis.audit.declared import CLAIMS
from src.analysis.audit.registry import SOURCES, Claim, format_value, resolve

if TYPE_CHECKING:
    from omegaconf import DictConfig

#: Written by this stage, and read by the ``check`` stage.
CLAIMS_FILE = "audit_claims.csv"

#: Written by this stage: one row per table the audit is allowed to read.
SOURCES_FILE = "audit_sources.csv"


def run(cfg: DictConfig) -> None:
    """Write ``audit_claims.csv`` and ``audit_sources.csv`` to ``audit.dir``.

    Parameters
    ----------
    cfg : omegaconf.DictConfig
        ``conf/audit.yaml``.
    """
    root = Path(cfg.audit.root)
    out = Path(cfg.audit.dir)
    out.mkdir(parents=True, exist_ok=True)

    claims = pd.DataFrame([_row(claim, root) for claim in CLAIMS])
    _write(claims, out / CLAIMS_FILE)
    _write(_sources(root), out / SOURCES_FILE)

    missing = claims[claims.status != "derived"]
    if not missing.empty:
        print(f"audit: {len(missing)} claims could not be derived: {sorted(missing.id)}")


def describe_rows(where: dict[str, Any]) -> str:
    """Write a claim's row filters the way a reader would check them by hand.

    Parameters
    ----------
    where : dict
        The filters of one claim.

    Returns
    -------
    str
        e.g. ``panel=A, model=RNA-FM, metric=mcc``; ``every row`` when there is no filter.
    """
    if not where:
        return "every row"
    parts = []
    for column, condition in where.items():
        if isinstance(condition, tuple):
            operator, value = condition
            parts.append(f"{column} {operator} {value}")
        else:
            parts.append(f"{column}={condition}")
    return ", ".join(parts)


def _row(claim: Claim, root: Path) -> dict[str, Any]:
    """Resolve one claim into its row of ``audit_claims.csv``."""
    source = SOURCES[claim.source]
    column = claim.column if isinstance(claim.column, str) else " / ".join(claim.column)
    row: dict[str, Any] = {
        "id": claim.id,
        "section": claim.section,
        "statement": claim.statement,
        "value": float("nan"),
        "written": "",
        "unit": claim.unit,
        "source": source.path,
        "rows": describe_rows(claim.where),
        "column": column,
        "reduce": claim.reduce,
        "format": claim.fmt,
        "tracked": source.tracked,
        "in_document": claim.document,
        "produced_by": source.produced_by,
        "status": "derived",
    }
    if not (root / source.path).exists():
        row["status"] = "source missing"
        return row
    try:
        value = resolve(claim, root)
    except (KeyError, ValueError) as error:  # a filter or a column the source does not have
        row["status"] = f"failed: {error}"
        return row
    row["value"] = value
    row["written"] = format_value(value, claim.fmt)
    return row


def _sources(root: Path) -> pd.DataFrame:
    """Describe every source table: its size, its checksum and how many claims cite it."""
    cited = pd.Series([SOURCES[claim.source].path for claim in CLAIMS]).value_counts()
    rows = []
    for key, source in SOURCES.items():
        path = root / source.path
        exists = path.exists()
        frame = pd.read_csv(path) if exists else None
        rows.append(
            {
                "source": key,
                "path": source.path,
                "what": source.what,
                "produced_by": source.produced_by,
                "tracked": source.tracked,
                "exists": exists,
                "rows": len(frame) if frame is not None else 0,
                "columns": len(frame.columns) if frame is not None else 0,
                "sha256": _sha256(path) if exists else "",
                "claims": int(cited.get(source.path, 0)),
            }
        )
    return pd.DataFrame(rows)


def _sha256(path: Path) -> str:
    """Checksum of one source table, so a reader can tell which version was audited."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _write(frame: pd.DataFrame, path: Path) -> None:
    """Write one table and say what it holds."""
    frame.to_csv(path, index=False)
    print(f"{path.name:<22} {len(frame):>4} rows")
