"""Small synthetic rbpkit-like tables shared by the tests."""

from pathlib import Path

import pandas as pd

from src.data import WINDOW_LIST_COLS

#: Dataset settings the synthetic split files are written for. Tests that run the pipeline
#: pass them, so the defaults in conf/data/default.yaml can change without breaking tests.
DATA_OVERRIDES = ["data.split=train", "data.replicates=[1,2]"]

W = 3
L = 2 * W + 1
SEQS = {
    "g1": "ACGTACGTTGCAACGGTTAA",  # 20 nt: windows centred or shifted
    "g2": "ACGTA",  # 5 nt < L: no window possible
    "g3": "GGGCCCAAATTT",  # 12 nt: only empty rows
}


def gene_row(gene: str, strand: str, positions: list[int], positive: bool, dataset: str) -> dict:
    """One rbpkit row: site lists for ``positions`` of ``gene``, genomic coordinates made up."""
    gene_start, gene_end = 1000, 1000 + len(SEQS[gene])
    starts = [gene_start + p if strand == "+" else gene_end - 1 - p for p in positions]
    n = len(positions)
    return {
        "gene_id": gene,
        "seq_col": SEQS[gene],
        "pos_col": positions,
        "chrom_col": ["chr1"] * n,
        "start_col": starts,
        "end_col": [s + 1 for s in starts],
        "strand_col": [strand] * n,
        "region_col": ["intron"] * n,
        "RBP": ["AUH"] * n,
        "is_crosslinked": [positive] * n,
        "dataset": dataset,
    }


def make_rows() -> pd.DataFrame:
    """Positive and negative row per gene, like rbpkit; both rows of g3 are empty."""
    return pd.DataFrame(
        [
            gene_row("g1", "+", [0, 10, 19], True, "A"),
            gene_row("g1", "+", [1, 5, 17], False, "A"),
            gene_row("g2", "-", [2], True, "B"),
            gene_row("g2", "-", [4], False, "B"),
            gene_row("g3", "+", [], True, "C"),
            gene_row("g3", "+", [], False, "C"),
        ]
    )


def make_input_rows() -> pd.DataFrame:
    """:func:`make_rows` with the five rbpkit annotation columns, as a split file is loaded."""
    rows = make_rows()
    return rows.assign(
        full_coordinates=[f"chr1:1000:{1000 + len(SEQS[g])}:+" for g in rows["gene_id"]],
        utr3_coordinates=[[] for _ in range(len(rows))],
        utr5_coordinates=[[] for _ in range(len(rows))],
        exon_coordinates=[[[1000, 1000 + len(SEQS[g])]] for g in rows["gene_id"]],
        intron_coordinates=[[] for _ in range(len(rows))],
    )


def flatten(rows: pd.DataFrame) -> list[dict]:
    """Expected site records, built with plain loops (independent of pandas explode)."""
    records = []
    for _, row in rows.iterrows():
        for k in range(len(row["pos_col"])):
            record = {col: row[col] for col in rows.columns if col not in WINDOW_LIST_COLS}
            record.pop("seq_col", None)
            record.update({col: row[col][k] for col in WINDOW_LIST_COLS})
            records.append(record)
    return records


def write_split_file(
    clip_dir: Path, dataset: str, rbp: str, replicate: int, split: str, shift: int = 0
) -> Path:
    """Write a synthetic rbpkit split file; ``shift`` moves every site to make files differ."""
    rows = make_input_rows().drop(columns="dataset")
    n_sites = rows["pos_col"].map(len)
    rows["RBP"] = [[rbp] * n for n in n_sites]
    if shift:
        rows["start_col"] = [[s + shift for s in starts] for starts in rows["start_col"]]
        rows["end_col"] = [[e + shift for e in ends] for ends in rows["end_col"]]
    path = clip_dir / dataset / rbp / f"rep{replicate}_{split}.parquet"
    path.parent.mkdir(parents=True, exist_ok=True)
    rows.to_parquet(path)
    return path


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
