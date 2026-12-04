"""The independent checks of a sequence set (`src.verify`), on synthetic data.

The synthetic rbpkit files of tests/helpers.py put every gene at chr1:1000. At L = 7 only g1
(+ strand, 20 nt) has windows (g2 is shorter than L, g3 has no sites), so a genome with g1 at
chr1:1000 matches every window. Each source file gets an rbpkit report naming that genome.
"""

import ast
import json
import os
import shutil
import subprocess
import sys
from collections.abc import Callable
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from omegaconf import DictConfig

import src
from src.config import load_config
from src.data.prepare import prepare_sequences
from src.verify.common import Check, VerificationError
from src.verify.genome import COMPLEMENT, check_genome
from src.verify.run import verify_sequences
from src.verify.values import check_values
from tests.helpers import DATA_OVERRIDES, SEQS, write_split_file

REPO = Path(src.__file__).resolve().parents[1]
#: Train files (dataset, RBP, replicate), unshifted: their genes agree on coordinates.
SOURCES = [
    ("eCLIP_HepG2", "AUH", 1),
    ("eCLIP_HepG2", "AUH", 2),
    ("eCLIP_K562", "AUH", 1),
    ("eCLIP_K562", "QKI", 1),
]
REGIONS = ["CDS", "five_prime_UTR", "three_prime_UTR", "intron"]
L = 7
#: Synthetic gene IDs are g1, g2, g3; quoted, because [ starts a list in Hydra's overrides.
GENE_PATTERN = "verify.gene_id_pattern='g[0-9]+'"


def write_fasta(path: Path, sequences: dict[str, str], width: int) -> Path:
    """Write a FASTA file with ``width`` bases per line, and its ``.fai`` index."""
    index = []
    with path.open("wb") as handle:
        for name, seq in sequences.items():
            handle.write(f">{name}\n".encode())
            offset = handle.tell()
            for i in range(0, len(seq), width):
                handle.write(f"{seq[i : i + width]}\n".encode())
            index.append(f"{name}\t{len(seq)}\t{offset}\t{width}\t{width + 1}\n")
    Path(f"{path}.fai").write_text("".join(index))
    return path


@pytest.fixture
def root(tmp_path: Path) -> Path:
    """A storage root with synthetic rbpkit files and reports, a genome, and the L7 train set."""
    genome = {"chr1": "N" * 1000 + SEQS["g1"] + "N" * 100, "chr2": "ACGT" * 10}
    fasta = write_fasta(tmp_path / "genome.fa", genome, width=7)  # windows cross line breaks
    report = json.dumps({"active_regions": REGIONS, "run": {"reference": {"fasta": str(fasta)}}})
    for dataset, rbp, replicate in SOURCES:
        for split in ["train", "val", "test"]:
            path = write_split_file(tmp_path / "clip_processed", dataset, rbp, replicate, split)
        (path.parent / f"rep{replicate}_report.json").write_text(report)
    overrides = [f"paths.root={tmp_path}", *DATA_OVERRIDES, f"data.length={L}"]
    prepare_sequences(load_config("prepare", overrides))
    return tmp_path


def config(root: Path, *overrides: str) -> DictConfig:
    return load_config(
        "verify",
        [f"paths.root={root}", *DATA_OVERRIDES, f"data.length={L}", GENE_PATTERN, *overrides],
    )


def rbp_file(root: Path, rbp: str = "AUH") -> Path:
    return root / "sequences" / f"L{L}" / rbp / "train.parquet"


def rewrite(path: Path, change: Callable[[pd.DataFrame], None]) -> None:
    """Apply ``change`` to the rows of a Parquet file and write it back with its schema."""
    table = pq.read_table(path)
    frame = table.to_pandas(ignore_metadata=True)
    change(frame)
    pq.write_table(pa.Table.from_pandas(frame, schema=table.schema, preserve_index=False), path)


def failed(cfg: DictConfig) -> list[Check]:
    """The failed checks of a run that must fail."""
    with pytest.raises(VerificationError) as caught:
        verify_sequences(cfg)
    return [check for check in caught.value.checks if not check.passed]


def names(checks: list[Check]) -> list[str]:
    return [check.name for check in checks]


def set_first(column: str, value: object) -> Callable[[pd.DataFrame], None]:
    """A change that sets ``column`` of the first row to ``value``."""

    def change(frame: pd.DataFrame) -> None:
        frame.loc[0, column] = value

    return change


def copy_first_ids_to_second(frame: pd.DataFrame) -> None:
    """Give the second row the IDs of the first: a repeated site_id, nothing else broken."""
    frame.loc[1, ["site_id", "seq_id"]] = frame.loc[0, ["site_id", "seq_id"]].to_list()


def move_first_site(frame: pd.DataFrame) -> None:
    """Move the first site 5 nt along the chromosome (pos_col unchanged): its gene start moves."""
    frame.loc[0, ["start_col", "end_col"]] += 5


# The whole set


def test_a_correct_set_passes_every_check(root: Path) -> None:
    checks = verify_sequences(config(root))
    assert checks and all(check.passed for check in checks)
    groups = {check.name.split(":")[0] for check in checks}
    assert groups == {"rebuild", "rbpkit", "genome", "values"}
    assert "genome: window = genome (24 of 24)" in names(checks)  # 4 files x 6 sites of g1


def test_only_the_groups_asked_for_run(root: Path) -> None:
    checks = verify_sequences(config(root, "verify.checks=[rebuild]"))
    assert {check.name.split(":")[0] for check in checks} == {"rebuild"}


def test_shifted_coordinates_are_found_by_every_group(root: Path) -> None:
    """QKI's sites moved 50 nt along the chromosome: rows, genome and gene starts all differ."""

    def shift(frame: pd.DataFrame) -> None:
        frame["start_col"] += 50
        frame["end_col"] += 50

    rewrite(rbp_file(root, "QKI"), shift)
    found = names(failed(config(root)))
    assert any(name.startswith("rebuild: K562 QKI rep1 train: rows = rebuild") for name in found)
    assert "genome: window = genome (18 of 24)" in found
    assert any(name.startswith("values: one chromosome, strand and gene start") for name in found)


# Values: one broken value per rule


VALUE_CASES = [
    (set_first("gene_id", "x1"), "gene_id matches verify.gene_id_pattern"),
    (set_first("pos_col", -1), "pos_col >= 0"),
    (set_first("chrom_col", "chrZ"), "chrom_col is a sequence of the file's reference genome"),
    (set_first("start_col", 10**6), "0 <= start_col < length of the chromosome"),
    (set_first("end_col", 0), "end_col = start_col + 1"),
    (set_first("strand_col", "*"), "strand_col is + or -"),
    (set_first("region_col", "exon"), "region_col is one of the file's rbpkit active_regions"),
    (set_first("RBP", "QKI"), "RBP = the RBP folder of its file"),
    (set_first("seq", "ACGTXCG"), "seq has 7 letters A, C, G, T or N"),
    (set_first("seq", "ACGTACGTA"), "seq has 7 letters A, C, G, T or N"),
    (set_first("clip_index", 7), "0 <= clip_index < 7"),
    (set_first("window", 2), "window = 3"),
    (set_first("length", 9), "length = 7"),
    (set_first("label", 5), "label = 1 if is_crosslinked else 0"),
    (set_first("cell_line", "HeLa"), "cell_line is one of ['HepG2', 'K562']"),
    (set_first("replicate", 3), "replicate is one of [1, 2]"),
    (set_first("split", "test"), "split = train"),
    (set_first("site_id", "Z" * 64), "site_id is 64 lowercase hex characters"),
    (set_first("seq_id", "x"), "seq_id = site_id + '_L7'"),
    (copy_first_ids_to_second, "site_id unique in the set"),
    (move_first_site, "one chromosome, strand and gene start per gene_id"),
]


@pytest.mark.parametrize(("change", "rule"), VALUE_CASES, ids=[rule for _, rule in VALUE_CASES])
def test_values_find_a_broken_value(
    root: Path, change: Callable[[pd.DataFrame], None], rule: str
) -> None:
    rewrite(rbp_file(root), change)
    found = names(failed(config(root, "verify.checks=[values]")))
    assert any(name.startswith(f"values: {rule}") for name in found), found


def test_values_accept_genes_on_the_minus_strand(root: Path) -> None:
    """g1 as a - strand gene: start_col = gene end - 1 - pos_col, the same gene start for every site."""

    def to_minus(frame: pd.DataFrame) -> None:
        frame["strand_col"] = "-"
        frame["start_col"] = 1000 + len(SEQS["g1"]) - 1 - frame["pos_col"]
        frame["end_col"] = frame["start_col"] + 1

    for rbp in ["AUH", "QKI"]:
        rewrite(rbp_file(root, rbp), to_minus)
    checks = verify_sequences(config(root, "verify.checks=[values]"))
    assert all(check.passed for check in checks)
    rewrite(rbp_file(root), move_first_site)
    found = names(failed(config(root, "verify.checks=[values]")))
    assert any(name.startswith("values: one chromosome, strand and gene start") for name in found)


def test_values_check_sequences_longer_than_1000(root: Path) -> None:
    """pyarrow's regex engine (RE2) refuses a repeat over 1000, as in [ACGTN]{1001}: L = 1001 works."""
    long = 1001

    def lengthen(frame: pd.DataFrame) -> None:
        frame["seq"] = "ACGTN" * 200 + "A"
        frame.loc[0, "seq"] = "A" * (long - 1)  # one letter short

    rewrite(rbp_file(root), lengthen)
    checks = check_values(
        {"AUH": rbp_file(root)},
        length=long,
        split="train",
        cell_lines=["HepG2", "K562"],
        replicates=[1, 2],
        gene_id_pattern="g[0-9]+",
        references=None,
    )
    rows = pq.read_metadata(rbp_file(root)).num_rows
    [seq] = [check for check in checks if check.name.startswith(f"values: seq has {long} letters")]
    assert not seq.passed and f"({rows - 1} of {rows} rows)" in seq.name


def test_values_report_a_file_without_the_output_columns(root: Path) -> None:
    """Its rules are skipped (no KeyError); the other files are still checked."""
    table = pq.read_table(rbp_file(root))
    pq.write_table(table.drop_columns(["region_col"]), rbp_file(root))
    found = failed(config(root, "verify.checks=[values]"))
    assert names(found) == [
        "values: every RBP file has the 19 output columns in order, with the pipeline's types"
    ]
    assert "AUH/train.parquet" in found[0].detail


def test_a_source_file_without_rbpkit_report(root: Path) -> None:
    (root / "clip_processed" / "eCLIP_K562" / "QKI" / "rep1_report.json").unlink()
    found = names(failed(config(root, "verify.checks=[values]")))
    assert (
        "rbpkit: every source file has an rbpkit report with its genome and regions (3 of 4)"
        in found
    )
    assert any(name.startswith("values: every row comes from a source file") for name in found)


# Rebuild


def test_rebuild_names_the_column_that_differs(root: Path) -> None:
    rewrite(rbp_file(root), set_first("seq", "AAAAAAA"))
    found = failed(config(root, "verify.checks=[rebuild]"))
    rows = [check for check in found if "rows = rebuild" in check.name]
    assert [check.name.split(":")[1] for check in rows] == [" HepG2 AUH rep1 train"]
    assert "differs in seq" in rows[0].detail


def test_rebuild_finds_a_wrong_summary_count(root: Path) -> None:
    summary_path = root / "sequences" / "reports" / f"L{L}" / "train" / "summary.csv"
    summary = pd.read_csv(summary_path)
    summary.loc[0, "final sites"] += 1
    summary.to_csv(summary_path, index=False)
    found = names(failed(config(root, "verify.checks=[rebuild]")))
    assert any("summary.csv counts = rebuild" in name for name in found)


def test_rebuild_finds_an_rbp_file_outside_the_set(root: Path) -> None:
    shutil.copytree(rbp_file(root).parent, rbp_file(root, "ZZZ").parent)
    found = names(failed(config(root, "verify.checks=[rebuild]")))
    assert "rebuild: no train.parquet of an RBP outside the set in L7/" in found


# Genome, on hand-made rows

GENOME = "ACGTTGCAAGGCTTACGATC"
GENOME_COLUMNS = ["gene_id", "pos_col", "chrom_col", "start_col", "end_col", "strand_col", "RBP"]


def genome_row(strand: str, start: int, clip: int, length: int = 5) -> dict:
    """A row whose window is the genome's at ``start`` with the site at ``clip``."""
    a = start - clip if strand == "+" else start + clip + 1 - length
    window = GENOME[a : a + length]
    seq = window if strand == "+" else window.translate(COMPLEMENT)[::-1]
    values = ["g1", 0, "chrA", start, start + 1, strand, "AUH"]
    return {
        **dict(zip(GENOME_COLUMNS, values, strict=True)),
        "seq": seq,
        "clip_index": clip,
        "length": length,
    }


def genome_check(tmp_path: Path, rows: list[dict], width: int = 6) -> list[Check]:
    fasta = write_fasta(tmp_path / "genome.fa", {"chrA": GENOME}, width)
    path = tmp_path / "AUH" / "train.parquet"
    path.parent.mkdir(exist_ok=True)
    pd.DataFrame(rows).to_parquet(path)
    return check_genome([path], fasta)


@pytest.mark.parametrize("width", [4, 6, 60])
def test_genome_matches_both_strands_across_line_breaks(tmp_path: Path, width: int) -> None:
    rows = [
        genome_row("+", 5, 2),
        genome_row("-", 10, 1),
        genome_row("+", 2, 2),
        genome_row("-", 17, 0),
    ]
    checks = genome_check(tmp_path, rows, width)
    assert all(check.passed for check in checks), checks
    assert "genome: window = genome (4 of 4)" in names(checks)


@pytest.mark.parametrize(
    ("change", "rule"),
    [
        ({"strand_col": "-"}, "genome: window = genome (0 of 1)"),
        ({"seq": "AAAAA"}, "genome: window = genome (0 of 1)"),
        ({"chrom_col": "chrZ"}, "genome: every chrom_col is a sequence of the genome (0 of 1)"),
        (
            {"start_col": 1, "end_col": 2},
            "genome: window = genome (0 of 1)",
        ),  # starts before the chromosome
        ({"clip_index": 9}, "genome: site base = genome base (0 of 1)"),
        ({"end_col": 9}, "genome: end_col = start_col + 1 (0 of 1)"),
    ],
)
def test_genome_finds_a_broken_row_without_crashing(
    tmp_path: Path, change: dict, rule: str
) -> None:
    checks = genome_check(tmp_path, [{**genome_row("+", 5, 2), **change}])
    assert rule in [check.name for check in checks if not check.passed]


# The task


def test_an_unfinished_set_is_refused(root: Path) -> None:
    (root / "sequences" / "reports" / f"L{L}" / "train" / "config.yaml").unlink()
    with pytest.raises(FileNotFoundError, match="incomplete"):
        verify_sequences(config(root))


def test_no_set_is_refused(root: Path) -> None:
    with pytest.raises(FileNotFoundError, match="No sequence set"):
        verify_sequences(config(root, "data.length=5"))


def test_unknown_groups_are_refused(root: Path) -> None:
    with pytest.raises(ValueError, match="verify.checks"):
        verify_sequences(config(root, "verify.checks=[rebuild,spelling]"))


def test_verify_never_imports_the_pipeline() -> None:
    """src.verify writes the rules again, so a mistake in src.data is not repeated there."""
    for path in sorted((REPO / "src" / "verify").glob("*.py")):
        for node in ast.walk(ast.parse(path.read_text())):
            if isinstance(node, ast.Import):
                modules = [alias.name for alias in node.names]
            elif isinstance(node, ast.ImportFrom):
                base = node.module or ""
                modules = [base, *(f"{base}.{alias.name}" for alias in node.names)]
            else:
                continue
            pipeline = [
                m for m in modules if m.split(".")[:2] in (["src", "data"], ["src", "analysis"])
            ]
            assert not pipeline, f"{path.name} imports {pipeline}"


def test_cli(root: Path) -> None:
    """Exit 0 and ALL OK for a correct set; an error exit naming the failed check otherwise."""

    def run() -> subprocess.CompletedProcess:
        path = os.pathsep.join(filter(None, [str(REPO), os.environ.get("PYTHONPATH")]))
        args = [f"paths.root={root}", *DATA_OVERRIDES, f"data.length={L}", GENE_PATTERN]
        return subprocess.run(
            [
                sys.executable,
                str(REPO / "scripts" / "verify_sequences.py"),
                *args,
                f"hydra.run.dir={root}/run",
            ],
            cwd=REPO,
            env={**os.environ, "PYTHONPATH": path},
            capture_output=True,
            text=True,
            check=False,
        )

    done = run()
    assert done.returncode == 0, done.stderr
    assert "ALL OK" in done.stdout + done.stderr
    rewrite(rbp_file(root), set_first("strand_col", "*"))
    done = run()
    assert done.returncode != 0
    assert "FAIL values: strand_col is + or -" in done.stdout + done.stderr
