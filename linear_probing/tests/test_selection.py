"""Tests of step 1's RBP selection and split checks, on small synthetic files."""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
import pytest

from linear_probing import selection as S
from linear_probing.selection import SELECTION_CONFIG_FILE, load_selection_config
from linear_probing.sites import draw_rbps

SPLITS = ["train", "val", "test"]
LENGTH = 5


# ---------------------------------------------------------------- counting


def test_count_sites_counts_distinct_genes():
    # rbpkit's layout: each gene twice, a row of positives and a row of negatives.
    genes = pd.DataFrame(
        {
            "gene_id": ["g1", "g2", "g3", "g1", "g2", "g3"],
            "is_crosslinked": [
                np.array([True, True]),
                np.array([], dtype=bool),
                [True],
                np.array([False, False]),
                np.array([], dtype=bool),
                [False],
            ],
        }
    )
    assert S.count_sites(genes) == {
        "rows": 6,
        "genes": 3,
        "genes_with_sites": 2,
        "positives": 3,
        "negatives": 3,
    }


def test_count_windows():
    windows = pd.DataFrame({"gene_id": ["a", "a", "b"], "label": [1, 0, 0]})
    assert S.count_windows(windows) == {"genes": 2, "positives": 1, "negatives": 2}


def row(rbpkit=(True, 3, 3), window=(True, 3, 3)):
    """A counts row: (file exists, positives, negatives) per source."""
    out = {}
    for name, (exists, pos, neg) in (("rbpkit", rbpkit), ("window", window)):
        out[f"{name}_file_exists"] = exists
        if exists:
            out[f"{name}_positives"], out[f"{name}_negatives"] = pos, neg
    return out


@pytest.mark.parametrize(
    "case, expected",
    [
        (row(), True),
        (row(rbpkit=(True, 0, 3)), False),
        (row(rbpkit=(True, 3, 0)), False),
        (row(window=(True, 3, 0)), False),
        (row(window=(False, 0, 0)), False),
        (row(rbpkit=(False, 0, 0)), False),
    ],
)
def test_split_ok(case, expected):
    assert S.split_ok(case, 1, 1) is expected


def test_split_ok_uses_the_minimums():
    assert S.split_ok(row(rbpkit=(True, 4, 5)), 5, 5) is False
    assert S.split_ok(row(rbpkit=(True, 5, 5), window=(True, 5, 5)), 5, 5) is True


def test_eligible_needs_every_split():
    counts = pd.DataFrame(
        {
            "RBP": ["B"] * 3 + ["A"] * 3 + ["C"] * 2,
            "split": SPLITS + SPLITS + ["train", "val"],
            "split_ok": [True, True, True, True, False, True, True, True],
        }
    )
    assert S.eligible_rbps(counts, SPLITS) == ["B"]


def test_draw_is_order_independent_and_without_replacement():
    names = [f"R{i:02d}" for i in range(63)]
    drawn = draw_rbps(names, 15, 42)
    assert drawn == draw_rbps(list(reversed(names)), 15, 42)
    assert len(set(drawn)) == 15
    expected = np.random.default_rng(42).choice(sorted(names), size=15, replace=False)
    assert drawn == [str(name) for name in expected]


# ---------------------------------------------------------------- overlaps


def test_shared_gene_ids_with_and_without_versions():
    a, b = ["ENSG1.2", "ENSG2.1"], ["ENSG1.3", "ENSG3.1"]
    assert S.shared_gene_ids(a, b) == 0
    assert S.shared_gene_ids(a, b, versioned=False) == 1
    assert S.strip_version(["ENSG9.15_PAR_Y"]) == {"ENSG9_PAR_Y"}


def test_parse_coordinates():
    parsed = S.parse_coordinates(pd.Series(["chr1:10:20:-", "chrX:5:6:+"]))
    assert parsed.to_dict("list") == {
        "chrom": ["chr1", "chrX"],
        "start": [10, 5],
        "end": [20, 6],
        "strand": ["-", "+"],
    }


def genes(*intervals):
    """Gene intervals from (chrom, start, end, strand) tuples."""
    return pd.DataFrame(intervals, columns=["chrom", "start", "end", "strand"])


def test_overlapping_gene_pairs():
    first = genes(("chr1", 0, 100, "+"), ("chr1", 200, 300, "-"), ("chr2", 0, 50, "+"))
    second = genes(
        ("chr1", 50, 150, "+"),  # overlaps the first gene, same strand
        ("chr1", 250, 260, "+"),  # inside the second, opposite strand
        ("chr1", 100, 200, "+"),  # touches both ends only (half-open): no overlap
        ("chr3", 0, 50, "+"),  # other chromosome
    )
    assert S.overlapping_gene_pairs(first, second) == {
        "same_strand": 1,
        "opposite_strand": 1,
        "genes_same_strand": 1,
    }


def sites(*entries):
    """Windows from (chrom, site, strand, label) tuples."""
    return pd.DataFrame(entries, columns=["chrom_col", "start_col", "strand_col", "label"])


def test_nearby_sites_distance_and_strand():
    first = sites(("chr1", 100, "+", 1), ("chr1", 1000, "+", 0))
    second = sites(
        ("chr1", 100, "+", 1),  # same position
        ("chr1", 100 + LENGTH - 1, "+", 0),  # windows share 1 nt
        ("chr1", 1000 + LENGTH, "+", 1),  # just apart: no shared sequence
        ("chr1", 100, "-", 1),  # other strand
        ("chr2", 100, "+", 1),  # other chromosome
    )
    assert S.nearby_sites(first, second, LENGTH) == {
        "same_position": 1,
        "same_position_positives": 1,
        "shared_sequence": 2,
        "shared_sequence_positives": 1,
    }


def test_pair_checks_counts_shared_genes_and_homologues():
    # g2.1 (train) has no sites: it counts for shared ids, not for overlapping intervals.
    gene_frames = {
        "train": pd.DataFrame({"gene_id": ["g1.1", "g2.1"], "has_sites": [True, False]}).join(
            genes(("chr1", 0, 10, "+"), ("chr1", 20, 30, "+"))
        ),
        "val": pd.DataFrame({"gene_id": ["g3.1", "g4.1"], "has_sites": [True, True]}).join(
            genes(("chr1", 5, 8, "+"), ("chr1", 22, 25, "+"))
        ),
        "test": pd.DataFrame({"gene_id": ["g2.2"], "has_sites": [True]}).join(
            genes(("chr2", 0, 10, "+"))
        ),
    }
    window_frames = {
        split: sites(("chr1", 1, "+", 1)).assign(gene_id=f"{split}.1") for split in SPLITS
    }
    report = {"split_leakage": {"genes_with_homolog_in_train": {"test": {"n": 2, "of": 9}}}}
    rows = {
        (r["earlier"], r["later"]): r
        for r in S.pair_checks(gene_frames, window_frames, report, SPLITS, LENGTH)
    }
    assert list(rows) == [("train", "val"), ("train", "test"), ("val", "test")]
    assert rows["train", "test"]["rbpkit_shared_genes"] == 0
    assert rows["train", "test"]["rbpkit_shared_genes_unversioned"] == 1
    assert rows["train", "val"]["gene_pairs_same_strand"] == 1
    assert rows["train", "val"]["later_windows_same_position"] == 1
    assert rows["train", "test"]["later_genes_with_homolog_in_train"] == 2
    assert "later_genes_with_homolog_in_train" not in rows["val", "test"]


# ---------------------------------------------------------------- end to end


def write_rbp(tmp_path, rbp, split, n_pos, n_neg, gene_prefix, window_split=True):
    """One RBP's rbpkit file, report entry and windows for one split."""
    dataset = tmp_path / "clip" / "eCLIP_HepG2" / rbp
    dataset.mkdir(parents=True, exist_ok=True)
    gene = f"{gene_prefix}.1"
    offset = {"train": 0, "val": 10_000, "test": 20_000}[split]
    # rbpkit's layout: each gene twice, a row of positives and a row of negatives; the
    # second gene has no sites.
    empty = f"{gene_prefix}x.1"
    coords = {gene: f"chr1:{offset}:{offset + 5000}:+", empty: f"chr2:{offset}:{offset + 10}:+"}
    pd.DataFrame(
        {
            "gene_id": [gene, empty, gene, empty],
            "is_crosslinked": [[True] * n_pos, [], [False] * n_neg, []],
            "full_coordinates": [coords[gene], coords[empty], coords[gene], coords[empty]],
        }
    ).to_parquet(dataset / f"rep1_{split}.parquet")
    report_path = dataset / "rep1_report.json"
    report = json.loads(report_path.read_text()) if report_path.exists() else {"splits": {}}
    report["splits"][split] = {"n_genes": 2, "n_positives": n_pos, "n_negatives": n_neg}
    report_path.write_text(json.dumps(report))
    if not window_split:
        return
    folder = tmp_path / f"{split}_windows" / rbp
    folder.mkdir(parents=True, exist_ok=True)
    n = n_pos + n_neg
    windows = pd.DataFrame(
        {
            "gene_id": [gene] * n,
            "label": [1] * n_pos + [0] * n_neg,
            "cell_line": "HepG2",
            "replicate": 1,
            "chrom_col": "chr1",
            "start_col": offset + 100 + 50 * np.arange(n),
            "strand_col": "+",
        }
    )
    other = windows.assign(cell_line="K562", gene_id="k562.1")  # other cell line: ignored
    pd.concat([windows, other]).to_parquet(folder / f"{split}.parquet")


@pytest.fixture()
def fake(tmp_path):
    """Five candidates: A, B, C eligible; D lacks test negatives; E lacks val windows."""
    for i, rbp in enumerate("ABC"):
        for split in SPLITS:
            write_rbp(tmp_path, rbp, split, 3, 3, f"{rbp}{split}{i}")
    for split in SPLITS:
        write_rbp(tmp_path, "D", split, 3, 0 if split == "test" else 3, f"D{split}")
        write_rbp(tmp_path, "E", split, 3, 3, f"E{split}", window_split=split != "val")
    cfg = {
        "paths": {
            "clip_dir": str(tmp_path / "clip"),
            "sites_dir": str(tmp_path / "sites"),
            **{f"{split}_windows": str(tmp_path / f"{split}_windows") for split in SPLITS},
        },
        "data": {"cell_line": "HepG2", "replicate": 1, "splits": SPLITS, "length": 201},
        "selection": {"n_rbps": 2, "seed": 42},
    }
    sel = {
        "protocol": "eCLIP",
        "min_positives": 1,
        "min_negatives": 1,
        "selected_file": "lp/selected_rbps.txt",
        "output_dir": "lp/selection",
    }
    return tmp_path, cfg, sel


def test_run_selection_end_to_end(fake):
    tmp_path, cfg, sel = fake
    result = S.run_selection(cfg, sel)
    info = result.selection
    assert info["candidates"] == list("ABCDE")
    assert info["eligible"] == list("ABC")
    assert info["drawn_order"] == draw_rbps(list("ABC"), 2, 42)
    assert info["selected"] == sorted(info["drawn_order"])
    assert all(result.checks.values())

    counts = result.counts.set_index(["RBP", "split"])
    assert counts.loc[("A", "train"), "rbpkit_rows"] == 4
    assert counts.loc[("A", "train"), "rbpkit_genes"] == 2
    assert counts.loc[("A", "train"), "rbpkit_genes_with_sites"] == 1
    assert counts.loc[("A", "train"), "window_positives"] == 3  # K562 rows left out
    assert counts.loc[("A", "train"), "window_positive_share"] == 0.5
    assert not counts.loc[("D", "test"), "split_ok"]
    assert not counts.loc[("E", "val"), "window_file_exists"]
    assert bool(counts.loc[("A", "val"), "matches_report"])
    assert set(result.overlaps["RBP"]) == set("ABCDE")
    assert (result.overlaps["rbpkit_shared_genes"].dropna() == 0).all()

    files = S.write_selection(result, cfg, sel, repo=tmp_path)
    assert files["selected"].read_text().split() == info["selected"]
    written = json.loads(files["selection"].read_text())
    assert written["selected"] == info["selected"]
    assert written["checks"] == result.checks
    assert len(pd.read_csv(files["counts"])) == 15
    assert len(pd.read_csv(files["overlaps"])) == 15
    with pytest.raises(FileExistsError):
        S.write_selection(result, cfg, sel, repo=tmp_path)
    S.write_selection(result, cfg, sel, repo=tmp_path, overwrite=True)


def test_shared_gene_fails_the_check(fake):
    tmp_path, cfg, sel = fake
    for rbp in "ABC":  # the same gene in train and test of every eligible RBP
        write_rbp(tmp_path, rbp, "test", 3, 3, f"{rbp}train{'ABC'.index(rbp)}")
    result = S.run_selection(cfg, sel)
    assert not result.checks["selected: no gene id shared by two splits"]
    pair = result.overlaps.set_index(["RBP", "earlier", "later"]).loc[("A", "train", "test")]
    assert pair["rbpkit_shared_genes"] == 2
    assert pair["window_shared_genes"] == 1


def test_report_mismatch_fails_the_check(fake):
    tmp_path, cfg, sel = fake
    for rbp in "ABC":
        path = tmp_path / "clip" / "eCLIP_HepG2" / rbp / "rep1_report.json"
        report = json.loads(path.read_text())
        report["splits"]["val"]["n_positives"] = 99
        path.write_text(json.dumps(report))
    result = S.run_selection(cfg, sel)
    assert not result.checks["selected: rbpkit counts equal rbpkit's report"]


def test_shipped_selection_config():
    sel = load_selection_config(SELECTION_CONFIG_FILE)
    assert sel["protocol"] == "eCLIP"
    assert sel["min_positives"] >= 1 and sel["min_negatives"] >= 1
    assert sel["selected_file"].startswith("linear_probing/")
    assert sel["output_dir"].startswith("linear_probing/")
