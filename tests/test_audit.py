"""The research audit of the released results (`src.analysis.audit`)."""

from pathlib import Path

import pandas as pd
import pytest
from omegaconf import DictConfig, OmegaConf

from src.analysis.audit import STAGES, check, claims, run_stage
from src.analysis.audit.declared import CLAIMS
from src.analysis.audit.registry import SOURCES, Claim, format_value, resolve
from src.config import load_config

# ---------------------------------------------------------------------------------------
# registry.py: selecting rows and reducing them to one number
# ---------------------------------------------------------------------------------------


@pytest.fixture
def table(tmp_path: Path) -> Path:
    """A repository root holding one source table, under the path the registry expects."""
    path = tmp_path / SOURCES["fig1_folds"].path
    path.parent.mkdir(parents=True)
    pd.DataFrame(
        {
            "fold": [256, 2161, 2161],
            "val_pairs": [10, 20, 30],
            "positives_seen_fraction": [0.25, 0.5, 0.5],
            "negatives_seen_as_training_positives": [0, 0, 1],
        }
    ).to_csv(path, index=False)
    return tmp_path


def _claim(**changes: object) -> Claim:
    """A claim against the fixture's table, with one field changed per test."""
    fields: dict = {
        "id": "T-1",
        "section": "test",
        "statement": "a value",
        "source": "fig1_folds",
        "column": "val_pairs",
        "where": {"fold": 256},
    }
    fields.update(changes)
    return Claim(**fields)  # type: ignore[arg-type]


def test_single_takes_the_one_matching_value(table: Path) -> None:
    assert resolve(_claim(), table) == 10.0


def test_single_refuses_two_different_values(table: Path) -> None:
    with pytest.raises(ValueError, match="expected one value"):
        resolve(_claim(where={"fold": 2161}), table)


def test_single_accepts_a_repeated_value(table: Path) -> None:
    # Two rows, one distinct value: a claim may be stated from a column that repeats it.
    assert resolve(_claim(column="positives_seen_fraction", where={"fold": 2161}), table) == 0.5


def test_reductions_over_several_rows(table: Path) -> None:
    assert resolve(_claim(where={}, reduce="sum"), table) == 60.0
    assert resolve(_claim(where={}, reduce="mean"), table) == 20.0
    assert resolve(_claim(where={}, reduce="min"), table) == 10.0
    assert resolve(_claim(where={}, reduce="max"), table) == 30.0
    assert resolve(_claim(where={}, reduce="count"), table) == 3.0
    assert resolve(_claim(column="fold", where={}, reduce="nunique"), table) == 2.0
    assert resolve(_claim(where={}, reduce="sd"), table) == pytest.approx(10.0)


def test_sum_adds_every_named_column(table: Path) -> None:
    columns = ("val_pairs", "negatives_seen_as_training_positives")
    assert resolve(_claim(column=columns, where={}, reduce="sum"), table) == 61.0


def test_ratio_divides_the_two_sums(table: Path) -> None:
    columns = ("negatives_seen_as_training_positives", "val_pairs")
    assert resolve(_claim(column=columns, where={}, reduce="ratio"), table) == pytest.approx(1 / 60)


def test_comparison_filters_select_rows(table: Path) -> None:
    assert resolve(_claim(where={"fold": (">", 1000)}, reduce="count"), table) == 2.0
    assert resolve(_claim(where={"fold": ("in", [256])}, reduce="count"), table) == 1.0
    assert resolve(_claim(where={"fold": ("!=", 256)}, reduce="count"), table) == 2.0


def test_a_count_of_nothing_is_zero_not_an_error(table: Path) -> None:
    assert resolve(_claim(where={"fold": 7}, reduce="count"), table) == 0.0


def test_other_reductions_refuse_an_empty_selection(table: Path) -> None:
    with pytest.raises(ValueError, match="no row"):
        resolve(_claim(where={"fold": 7}, reduce="mean"), table)


def test_a_filter_on_a_missing_column_is_an_error(table: Path) -> None:
    with pytest.raises(KeyError, match="not a column"):
        resolve(_claim(where={"nonsense": 1}), table)


@pytest.mark.parametrize(
    ("value", "fmt", "written"),
    [
        (0.61699, "f4", "0.6170"),
        (-0.0000364, "f5", "-0.00004"),
        (3744.0, "comma", "3,744"),
        (63.0, "int", "63"),
        (4.0e-05, "sci", "4.0e-05"),
    ],
)
def test_values_are_written_as_the_document_writes_them(
    value: float, fmt: str, written: str
) -> None:
    assert format_value(value, fmt) == written  # type: ignore[arg-type]


# ---------------------------------------------------------------------------------------
# declared.py: the audit's scope is the registry, enforced here
# ---------------------------------------------------------------------------------------


def test_every_claim_has_a_unique_id() -> None:
    ids = [claim.id for claim in CLAIMS]
    assert len(set(ids)) == len(ids)


def test_every_claim_reads_a_declared_source() -> None:
    assert {claim.source for claim in CLAIMS} <= set(SOURCES)


def test_every_source_is_inside_figures_or_results() -> None:
    # The scope of the audit: a table outside these two trees cannot be cited at all.
    assert all(source.path.startswith(("figures/", "results/")) for source in SOURCES.values())


def test_every_claim_id_matches_the_citation_pattern() -> None:
    assert all(check.CITATION.fullmatch(f"[{claim.id}]") for claim in CLAIMS)


def test_the_document_cites_only_declared_claims() -> None:
    document = Path(__file__).resolve().parents[1] / "docs" / "RESEARCH_AUDIT.md"
    cited = {
        found
        for line in document.read_text(encoding="utf-8").splitlines()
        for found in check.CITATION.findall(line)
    }
    assert cited <= {claim.id for claim in CLAIMS}


# ---------------------------------------------------------------------------------------
# The task itself
# ---------------------------------------------------------------------------------------


def test_run_stage_rejects_an_unknown_stage() -> None:
    cfg = load_config("audit", ["audit.stage=nonsense"])
    with pytest.raises(ValueError, match="choose all or one of"):
        run_stage(cfg)
    assert STAGES == ("claims", "check")


def test_the_config_keeps_the_audit_inside_the_repository() -> None:
    cfg = load_config("audit")
    # No path of this task may depend on the storage root: the audit runs from a clone.
    for key in ("root", "dir", "figures_dir", "results_dir", "document"):
        assert "paths.root" not in OmegaConf.to_yaml(cfg.audit).split(f"{key}:")[1].split("\n")[0]


def _cfg(root: Path, document: Path | None = None) -> DictConfig:
    """The task's config pointed at a temporary repository root."""
    return OmegaConf.create(
        {
            "audit": {
                "stage": "all",
                "root": str(root),
                "dir": str(root / "results" / "audit"),
                "document": str(document or root / "docs" / "RESEARCH_AUDIT.md"),
                "tolerance": 1.0e-9,
                "check_document": document is not None,
            }
        }
    )


def test_a_claim_whose_source_is_absent_is_reported_not_silently_dropped(table: Path) -> None:
    # The fixture holds one of the 18 sources, so every other claim must say so.
    claims.run(_cfg(table))
    written = pd.read_csv(table / "results" / "audit" / claims.CLAIMS_FILE)
    assert len(written) == len(CLAIMS)
    assert (written.status == "source missing").any()
    assert (written.status == "derived").any()


def test_check_fails_when_a_source_changed_under_the_table(table: Path) -> None:
    claims.run(_cfg(table))
    path = table / SOURCES["fig1_folds"].path
    frame = pd.read_csv(path)
    frame.loc[frame.fold == 256, "val_pairs"] = 99
    frame.to_csv(path, index=False)
    with pytest.raises(ValueError, match="audit checks failed"):
        check.run(_cfg(table))
    report = pd.read_csv(table / "results" / "audit" / check.CHECKS_FILE)
    assert not report[report.check == "claim reproduces"].passed.all()


def test_check_reads_the_document_and_fails_on_a_wrong_value(tmp_path: Path) -> None:
    root = tmp_path / "repo"
    source = root / SOURCES["fig1_folds"].path
    source.parent.mkdir(parents=True)
    pd.DataFrame({"fold": [256, 2161], "val_pairs": [3744, 4196]}).to_csv(source, index=False)
    document = root / "docs" / "RESEARCH_AUDIT.md"
    document.parent.mkdir(parents=True)
    document.write_text("fold 256 holds 9,999 [E1-pairs-256] pairs\n", encoding="utf-8")
    claims.run(_cfg(root, document))
    with pytest.raises(ValueError, match="audit checks failed"):
        check.run(_cfg(root, document))
    report = pd.read_csv(root / "results" / "audit" / check.CHECKS_FILE)
    quoted = report[report.check == "document quotes the value"]
    assert not quoted[quoted.scope == "E1-pairs-256"].passed.all()

    document.write_text("fold 256 holds 3,744 [E1-pairs-256] pairs\n", encoding="utf-8")
    report = check._document(  # the document check alone, without the source checks
        pd.read_csv(root / "results" / "audit" / claims.CLAIMS_FILE).set_index("id"), document
    )
    assert all(row["passed"] for row in report if row["scope"] == "E1-pairs-256")
