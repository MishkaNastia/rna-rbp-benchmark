"""Columns and dtypes of the final site table (output of Step 8)."""

from __future__ import annotations

import pandas as pd
import pyarrow as pa

#: Columns and dtypes of the final site table, in order.
FINAL_DTYPES: dict[str, str] = {
    "gene_id": "str",
    "pos_col": "int64",
    "chrom_col": "str",
    "start_col": "int64",
    "end_col": "int64",
    "strand_col": "str",
    "region_col": "str",
    "RBP": "str",
    "is_crosslinked": "bool",
    "seq": "str",
    "clip_index": "int64",
    "window": "int64",
    "length": "int64",
    "label": "int64",
    "cell_line": "str",
    "replicate": "int64",
    "split": "str",
    "site_id": "str",
    "seq_id": "str",
}


def empty_site_table() -> pd.DataFrame:
    """A site table with no rows and the final columns and dtypes."""
    return pd.DataFrame({col: pd.Series(dtype=dtype) for col, dtype in FINAL_DTYPES.items()})


def schema_matches(sites: pd.DataFrame) -> bool:
    """True if ``sites`` has exactly the final columns, in order, with the final dtypes."""
    return list(sites.columns) == list(FINAL_DTYPES) and all(
        str(sites[col].dtype) == dtype for col, dtype in FINAL_DTYPES.items()
    )


_ARROW_TYPES = {"str": pa.string(), "int64": pa.int64(), "bool": pa.bool_()}


def arrow_schema() -> pa.Schema:
    """Parquet schema of the final site table: same columns, no missing values allowed.

    Returns
    -------
    pyarrow.Schema
        One non-nullable field per column of :data:`FINAL_DTYPES`; writing a table with a
        missing value fails instead of storing it.
    """
    return pa.schema(
        [pa.field(col, _ARROW_TYPES[dtype], nullable=False) for col, dtype in FINAL_DTYPES.items()]
    )
