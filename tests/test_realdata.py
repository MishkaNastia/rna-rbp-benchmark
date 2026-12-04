"""Opt-in: the pipeline and the independent checks on real rbpkit files (UBELIX only).

Plain ``pytest`` deselects these tests; run them with ``pytest -m realdata`` (1 to 2 min,
about 3 GB). The five source files of ``preprocessing.integration_files`` (two cell lines,
three RBPs, replicates 1 and 2; test split) are prepared at L = 21 and L = 1001 into pytest's
temporary folder (``/tmp/pytest-of-<user>/``, the last three runs are kept); nothing is
written under ``paths.root``. Each set is then checked by:

- the pipeline's own validation (``result.checks`` and :func:`check_sequence_set`);
- its Parquet files: the 19 output columns, in order, with their types and no missing value;
- every group of the independent checks of ``src.verify``: ``rebuild`` (redo every row from
  its source file), ``genome`` (every window against the reference genome of the rbpkit
  reports) and ``values`` (every value of every column).
"""

from pathlib import Path

import pyarrow.parquet as pq
import pytest

from src.config import load_config
from src.data.prepare import PreparedSequences, prepare_sequences
from src.data.validation import check_sequence_set
from src.verify.common import OUTPUT_COLUMNS, OUTPUT_TYPES, type_ok
from src.verify.run import GROUPS, verify_sequences

pytestmark = pytest.mark.realdata

#: Shortest useful window and the longest of the benchmark: the edges of genes differ most.
LENGTHS = [21, 1001]
INTEGRATION_FILES = "preprocessing.files=${preprocessing.integration_files}"

Prepared = tuple[list[str], PreparedSequences]


@pytest.fixture(scope="module", params=LENGTHS, ids=lambda length: f"L{length}")
def prepared(request: pytest.FixtureRequest, tmp_path_factory: pytest.TempPathFactory) -> Prepared:
    """The integration files prepared at one length; the overrides that name the set."""
    clip_dir = Path(load_config("prepare").paths.clip_dir)
    if not clip_dir.is_dir():
        pytest.skip(f"no rbpkit files at {clip_dir}")
    length = request.param
    common = [
        f"paths.sequences_dir={tmp_path_factory.mktemp(f'sequences_L{length}')}",
        f"data.length={length}",
        "data.split=test",
        "data.replicates=[1,2]",
    ]
    return common, prepare_sequences(load_config("prepare", [*common, INTEGRATION_FILES]))


def test_the_integration_files_are_prepared(prepared: Prepared) -> None:
    common, result = prepared
    wanted = load_config("prepare", common).preprocessing.integration_files
    found = result.summary[["cell_line", "rbp", "replicate", "split"]].itertuples(index=False)
    assert sorted((c, r, int(n), s) for c, r, n, s in found) == sorted(
        (f.cell_line, f.rbp, int(f.replicate), "test") for f in wanted
    )
    assert set(result.files) == {f.rbp for f in wanted}
    assert (result.summary["final sites"] > 0).all()


def test_the_pipeline_checks_pass(prepared: Prepared) -> None:
    common, result = prepared
    length = load_config("prepare", common).data.length
    assert result.checks and [name for name, ok in result.checks.items() if not ok] == []
    again = check_sequence_set(result.rbp_dir, result.report_dir, result.summary["path"], length)
    assert again and [name for name, ok in again.items() if not ok] == []


def test_every_rbp_file_has_the_output_columns_without_missing_values(prepared: Prepared) -> None:
    _, result = prepared
    for rbp, path in result.files.items():
        table = pq.read_table(path)
        assert table.num_rows > 0, rbp
        assert table.schema.names == OUTPUT_COLUMNS, rbp
        wrong = [f.name for f in table.schema if not type_ok(f.type, OUTPUT_TYPES[f.name])]
        assert wrong == [], f"{rbp}: wrong types {wrong}"
        nulls = {name: table.column(name).null_count for name in OUTPUT_COLUMNS}
        assert {name: n for name, n in nulls.items() if n} == {}, rbp


@pytest.mark.parametrize("group", GROUPS)
def test_the_independent_checks_pass(prepared: Prepared, group: str) -> None:
    """A failure raises VerificationError, whose message lists the failed checks."""
    common, _ = prepared
    checks = verify_sequences(load_config("verify", [*common, f"verify.checks=[{group}]"]))
    assert checks and all(check.passed for check in checks)
    assert any(check.name.startswith(f"{group}: ") for check in checks)
