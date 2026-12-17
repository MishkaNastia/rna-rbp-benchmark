"""Tests of P3 (similarity to CORAL's training sets) on synthetic inputs: no data, no BLAST."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from omegaconf import OmegaConf

from appendix.failure_analysis import similarity as sim
from appendix.failure_analysis import similarity_sites as ss
from appendix.failure_analysis import training as tr


def test_clean_and_key() -> None:
    assert tr.clean_rna(" acgu\nnxF ") == "ACGTNNN"
    assert tr.clean_protein("mkv*\n") == "MKV"
    assert tr.sequence_key("ACGT") == tr.sequence_key(tr.clean_rna("acgu"))
    assert len(tr.sequence_key("ACGT")) == 16
    assert tr.rna_source("ENST00000656527") == "human transcript"
    assert tr.rna_source("ENSMUST0000015") == "mouse transcript"
    assert tr.rna_source("MIMAT0000062") == "mature miRNA"
    assert tr.rna_source("1VS8-B") == "structure chain"
    assert tr.rna_source("weird") == "other"
    assert tr.rna_source("FBTR0329887") == "fly transcript"  # upper case in the fold CSVs


def _write_csv(path: Path, rows: list[tuple[str, str, int, str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows, columns=list(tr.CSV_COLUMNS)).to_csv(path, index=False)


def test_training_sets_and_counts(tmp_path: Path) -> None:
    root = tmp_path / "datasets"
    _write_csv(
        root / "split_a" / "fold_1" / "train.csv",
        [
            ("ENST1", "P1", 1, "ACGU", "MKV"),
            ("ENST2", "P1", 0, "GGGG", "MKV"),
            ("ENST1b", "P2", 0, "acgt", "MKW"),  # same RNA sequence as ENST1
        ],
    )
    _write_csv(root / "split_b" / "fold_2" / "train.csv", [("ENST2", "P2", 1, "GGGG", "MKW")])
    _write_csv(root / "split_b" / "fold_2" / "val.csv", [("ENST3", "P1", 0, "CCCC", "MKV")])
    cfg = OmegaConf.create(
        {
            "paths": {
                "models": {"coral": {"datasets": str(root)}},
                "failure_analysis_dir": str(tmp_path / "out"),
            },
            "unify": {
                "arms": {
                    "a1": {"training": {"split": "split_a", "fold": 1, "files": ["train.csv"]}},
                    "a2": {"training": {"split": "split_a", "fold": 1, "files": ["train.csv"]}},
                    "b": {
                        "training": {
                            "split": "split_b",
                            "fold": 2,
                            "files": ["train.csv", "val.csv"],
                        }
                    },
                }
            },
        }
    )
    sets = tr.training_sets(cfg)
    assert list(sets) == ["fold1_train", "fold2_train_val"]
    assert sets["fold1_train"].arms == ["a1", "a2"]
    assert tr.arm_training(cfg) == {
        "a1": "fold1_train",
        "a2": "fold1_train",
        "b": "fold2_train_val",
    }
    tables = tr.write_training(cfg)
    rnas = pd.read_parquet(tables["rnas"])
    assert len(rnas) == 3  # ACGT (two ids), GGGG, CCCC
    assert rnas.loc[rnas["sequence"] == "ACGT", "ids"].item() == "ENST1;ENST1b"
    counts = pd.read_parquet(tables["protein_counts"]).set_index(["training", "key"])
    key = tr.sequence_key("MKV")
    row = counts.loc[("fold1_train", key)]
    assert (row["n_pos"], row["n_neg"], row["n_pairs"]) == (1, 1, 2)
    assert counts.loc[("fold2_train_val", key), "n_neg"] == 1
    rna_counts = pd.read_parquet(tables["rna_counts"]).set_index(["training", "key"])
    assert rna_counts.loc[("fold1_train", tr.sequence_key("ACGT")), "n_partners"] == 2
    text = tables["rna_fasta"].read_text()
    assert text.count(">") == 3
    # a rerun with unchanged inputs keeps the files
    stamp = tables["pairs"].stat().st_mtime_ns
    tr.write_training(cfg)
    assert tables["pairs"].stat().st_mtime_ns == stamp


def test_interval_helpers() -> None:
    assert sim.union_length(np.array([0, 5, 2]), np.array([3, 8, 4])) == 7
    s, e = sim.merge_intervals(np.array([10, 0, 2]), np.array([12, 3, 5]))
    assert s.tolist() == [0, 10] and e.tolist() == [5, 12]
    x = np.array([0, 1, 5, 11, 20])
    assert sim.covered_before(s, e, x).tolist() == [0, 1, 5, 6, 7]
    assert sim.covered_before(np.zeros(0, int), np.zeros(0, int), x).tolist() == [0] * 5


def test_soft_mask_and_chunks() -> None:
    assert sim.soft_mask("ACGTNACGT", np.array([1, 3]), np.array([2, 6])) == "AcGtnaCGT"
    chunks = sim.assign_chunks(np.array([10, 9, 1, 1, 8]), 2)
    totals = np.bincount(chunks, weights=[10, 9, 1, 1, 8])
    # longest first to the lighter chunk: 10 | 9, then 8 joins 9 and both 1s join 10
    assert sorted(totals.tolist()) == [12.0, 17.0]


def test_identity_group() -> None:
    bounds = [30.0, 60.0, 80.0, 95.0]
    assert sim.identity_group(0.0, False, bounds) == "<30"
    assert sim.identity_group(30.0, False, bounds) == "30-60"
    assert sim.identity_group(94.9, False, bounds) == "80-95"
    assert sim.identity_group(100.0, False, bounds) == "95-100"
    assert sim.identity_group(10.0, True, bounds) == "exact"


def test_gene_repeats_strands() -> None:
    genes = pd.DataFrame(
        {
            "gene_id": ["g+", "g-"],
            "chrom": ["chr1", "chr1"],
            "start": [100, 100],
            "end": [200, 200],
            "strand": ["+", "-"],
        }
    )
    repeats = pd.DataFrame(
        {"chrom": ["chr1", "chr1"], "start": [90, 150], "end": [110, 160], "name": ["AluY", "L1"]}
    )
    out = sim.gene_repeats(genes, repeats).sort_values(["gene_id", "start"])
    plus = out[out["gene_id"] == "g+"]
    assert plus[["start", "end"]].values.tolist() == [[0, 10], [50, 60]]
    minus = out[out["gene_id"] == "g-"]
    # genomic [150, 160) of a minus-strand gene [100, 200) is offset [40, 50); [100, 110) is [90, 100)
    assert minus[["start", "end"]].values.tolist() == [[40, 50], [90, 100]]


def _hits(rows: list[dict]) -> pd.DataFrame:
    base = {
        "identity": 100.0,
        "nident": 0,
        "gaps": 0,
        "bitscore": 100.0,
        "slen": 100,
        "minus": False,
        "evalue": 1e-20,
    }
    out = pd.DataFrame([base | r for r in rows])
    out["length"] = out["qe"] - out["qs"]
    out["nident"] = np.where(
        out["nident"] == 0, (out["length"] * out["identity"] / 100).round(), out["nident"]
    ).astype(int)
    return out


def test_pair_alignments_and_protein_features() -> None:
    hits = _hits(
        [
            {
                "query": "R1",
                "subject": "k1",
                "qs": 0,
                "qe": 90,
                "ss": 0,
                "se": 95,
                "identity": 70.0,
                "bitscore": 200,
                "qlen": 100,
                "slen": 100,
            },
            {
                "query": "R1",
                "subject": "k2",
                "qs": 0,
                "qe": 20,
                "ss": 0,
                "se": 20,
                "identity": 99.0,
                "bitscore": 50,
                "qlen": 100,
                "slen": 300,
            },
            {
                "query": "R1",
                "subject": "k2",
                "qs": 50,
                "qe": 70,
                "ss": 100,
                "se": 120,
                "identity": 99.0,
                "bitscore": 40,
                "qlen": 100,
                "slen": 300,
            },
            {  # R2's own training sequence (exact match): its self hit
                "query": "R2",
                "subject": "k3",
                "qs": 0,
                "qe": 50,
                "ss": 0,
                "se": 50,
                "identity": 100.0,
                "bitscore": 100,
                "qlen": 50,
                "slen": 50,
            },
        ]
    )
    pairs = sim.pair_alignments(hits).set_index("subject")
    assert pairs.loc["k1", "qcov"] == pytest.approx(0.9)
    assert pairs.loc["k2", "qcov"] == pytest.approx(0.2)  # best HSP only
    assert pairs.loc["k2", "qcov_all"] == pytest.approx(0.4)
    proteins = pd.DataFrame(
        {
            "rbp": ["R1", "R2"],
            "uniprot": ["Q1", "Q2"],
            "key": ["kx", "k3"],
            "length": [100, 50],
            "sequence": ["", ""],
        }
    )
    counts = pd.DataFrame(
        {
            "training": "t",
            "key": ["k1", "k2", "k3"],
            "n_pos": [5, 1, 2],
            "n_neg": [1, 1, 0],
            "n_pairs": [6, 2, 2],
        }
    )
    training_proteins = pd.DataFrame({"key": ["k1", "k2", "k3"], "ids": ["Q9", "Q1-2", "P7"]})
    cfg = OmegaConf.create(
        {
            "similarity": {
                "protein": {
                    "coverage": 0.6,
                    "familiar_identity": 60,
                    "identity_bins": [30, 60, 80, 95],
                }
            }
        }
    )
    out = sim.protein_features(
        cfg, proteins, sim.pair_alignments(hits), pd.DataFrame(), counts, training_proteins
    ).set_index("rbp")
    r1 = out.loc["R1"]
    # k2 is 99 % identical but covers 20 % of R1: not a similar protein; k1 is (70 % at 90 %)
    assert r1["max_identity"] == pytest.approx(70.0)
    assert r1["identity_group"] == "60-80"
    assert bool(r1["familiar"]) and not bool(r1["exact_sequence"])
    assert bool(r1["same_accession"])  # Q1-2 is an isoform of Q1
    assert r1["closest_key"] == "k1"
    assert (r1["family_n_pos"], r1["family_n_neg"]) == (5, 1)
    assert r1["any_hit_max_identity"] == pytest.approx(99.0)
    r2 = out.loc["R2"]
    assert bool(r2["exact_sequence"]) and r2["identity_group"] == "exact"
    assert (r2["exact_n_pos"], r2["exact_n_neg"]) == (2, 0)
    assert r2["exact_pos_fraction"] == 1.0
    assert r2["n_similar_30"] == 1  # the self hit is the exact match, counted once


def test_gene_level_features_window_and_gene() -> None:
    # one gene, training RNAs a (100 nt) and b (50 nt); a: two exon-like alignments, b: exact
    hits = _hits(
        [
            {
                "subject": "a",
                "qs": 100,
                "qe": 160,
                "ss": 0,
                "se": 60,
                "identity": 90.0,
                "bitscore": 80,
                "slen": 100,
            },
            {
                "subject": "a",
                "qs": 300,
                "qe": 340,
                "ss": 60,
                "se": 100,
                "identity": 85.0,
                "bitscore": 60,
                "slen": 100,
            },
            {
                "subject": "b",
                "qs": 500,
                "qe": 550,
                "ss": 0,
                "se": 50,
                "identity": 100.0,
                "bitscore": 99,
                "slen": 50,
            },
            {
                "subject": "c",
                "qs": 120,
                "qe": 130,
                "ss": 0,
                "se": 10,
                "identity": 70.0,
                "bitscore": 5,
                "slen": 400,
            },
        ]
    )
    counts = pd.DataFrame(
        {"key": ["a", "b", "c"], "n_pos": [3, 0, 1], "n_neg": [0, 2, 1]}
    ).set_index("key")
    pairs_by_rna = {"a": [("p1", 1), ("p2", 0)], "b": [("p1", 0)]}
    windows = np.array([[100, 150], [90, 190], [500, 550], [600, 650], [110, 160]])
    out = ss.gene_level_features(
        hits, windows[:, 0], windows[:, 1], "window_50", 80.0, 0.6, counts, pairs_by_rna, {"p1"}
    )
    assert out["cov_identity"].tolist() == pytest.approx([1.0, 0.6, 1.0, 0.0, 1.0])
    assert out["familiar"].tolist() == [True, True, True, False, True]
    assert out["exact"].tolist() == [False, False, True, False, False]
    assert out["closest_class"].tolist() == ["pos", "pos", "neg", "", "pos"]
    assert out["joint"].tolist() == ["pos", "pos", "neg", "none", "pos"]
    assert out["best_identity"][0] == pytest.approx(90.0)  # best bit score overlapping
    assert out["best_overlap"][1] == 60
    gene = ss.gene_level_features(
        hits,
        np.array([0, 0]),
        np.array([1000, 1000]),
        "gene",
        80.0,
        0.6,
        counts,
        pairs_by_rna,
        {"p2"},
    )
    # gene level: a is fully aligned inside (100 %), b too; c is below the identity
    assert gene["best_rna_coverage"].tolist() == [1.0, 1.0]
    assert gene["n_familiar"].tolist() == [2, 2]
    assert gene["exact"].tolist() == [True, True]  # b aligned end to end at 100 %
    assert gene["joint"].tolist() == ["neg", "neg"]  # only a pairs with p2, negatively
    context = ss.gene_level_features(
        hits, np.array([0]), np.array([200]), "context", 80.0, 0.6, counts, pairs_by_rna, set()
    )
    # the context holds a's first alignment only: 60 % of a
    assert context["best_rna_coverage"][0] == pytest.approx(0.6)
    assert context["familiar"][0] and context["joint"][0] == "none"
    # a region reaching 30 nt into that alignment counts those 30 nt of a, not all 60
    edge = ss.gene_level_features(
        hits, np.array([0]), np.array([130]), "context", 80.0, 0.6, counts, pairs_by_rna, set()
    )
    assert edge["best_rna_coverage"][0] == pytest.approx(0.3)
    assert not edge["familiar"][0]


def test_gene_level_features_empty() -> None:
    out = ss.gene_level_features(
        _hits([{"subject": "a", "qs": 0, "qe": 10, "ss": 0, "se": 10}]).iloc[0:0],
        np.array([0]),
        np.array([10]),
        "gene",
        80.0,
        0.6,
        pd.DataFrame(columns=["n_pos", "n_neg"]),
        {},
        set(),
    )
    assert not out["familiar"][0] and out["cov_any"][0] == 0.0


def test_identity_aucs() -> None:
    """In-sample and leave-one-out identity baselines on hand-checkable pairs."""
    from appendix.failure_analysis.similarity_combine import identity_aucs

    # every molecule has one positive and one negative pair: identity carries nothing in sample
    # (all shares 0.5), and leave one out a positive always scores 0 and a negative 1
    keys = pd.Series(["a", "a", "b", "b", "c", "c"])
    label = np.array([1, 0, 1, 0, 0, 1])
    assert identity_aucs(keys, label) == (0.5, 0.0)
    # one all-positive and one all-negative molecule: identity separates the classes both ways
    keys = pd.Series(["a", "a", "a", "b", "b"])
    label = np.array([1, 1, 1, 0, 0])
    assert identity_aucs(keys, label) == (1.0, 1.0)
    # a molecule seen once has no leave-one-out score; its class may then be empty
    keys = pd.Series(["a", "b", "b"])
    label = np.array([1, 0, 0])
    in_sample, loo = identity_aucs(keys, label)
    assert in_sample == 1.0 and np.isnan(loo)
    # the keys' index does not need to match the labels' positions. In sample: shares 1, 1,
    # 0.5, 0.5, so the negative (0.5) is below two positives and ties one: 2.5 / 3. Leave one
    # out: 1, 1, 1 (negative), 0, so the negative ties two positives and beats one: 1 / 3
    keys = pd.Series(["a", "a", "b", "b"], index=[10, 11, 12, 13])
    in_sample, loo = identity_aucs(keys, np.array([1, 1, 0, 1]))
    assert in_sample == pytest.approx(5 / 6) and loo == pytest.approx(1 / 3)


def test_kmer_values_and_training_kmers() -> None:
    assert ss.base_codes("ACGTUacgtuN-").tolist() == [0, 1, 2, 3, 3, 0, 1, 2, 3, 3, 4, 4]
    values, valid = ss.kmer_values(ss.base_codes("ACGT"), 2)
    assert values.tolist() == [0b0001, 0b0110, 0b1011] and valid.all()  # AC, CG, GT
    _, valid = ss.kmer_values(ss.base_codes("ACNGT"), 2)
    assert valid.tolist() == [True, False, False, True]
    values, valid = ss.kmer_values(ss.base_codes("ACGT").reshape(1, -1), 5)  # shorter than k
    assert values.shape == (1, 0) and valid.shape == (1, 0)
    # rows of a 2-D array as separate sequences
    two_d, _ = ss.kmer_values(ss.base_codes("ACGTTGCA").reshape(2, 4), 3)
    one_d = [ss.kmer_values(ss.base_codes(s), 3)[0].tolist() for s in ("ACGT", "TGCA")]
    assert two_d.tolist() == one_d
    # a 32-mer uses all 64 bits
    values, _ = ss.kmer_values(ss.base_codes("T" * 32), 32)
    assert values.tolist() == [2**64 - 1]
    with pytest.raises(ValueError, match="k=33"):
        ss.kmer_values(ss.base_codes("A" * 40), 33)
    # distinct and sorted; none spans two sequences (GT would join ACG and TTA)
    kmers = ss.training_kmers(["ACG", "TTA", "ACG"], 2)
    assert kmers.tolist() == [0b0001, 0b0110, 0b1100, 0b1111]  # AC, CG, TA, TT
    assert ss.training_kmers([], 4).size == 0


def test_verbatim_coverage() -> None:
    kmers = ss.training_kmers(["ACGTACGTAA", "GGGGTTTT"], 4)
    windows = [
        "ACGTAC",  # inside the first RNA
        "CCCCCC",  # nowhere
        "ACGTCC",  # its first 4 bases only
        "ACG",  # shorter than k
        "ACGNAC",  # every k-mer holds an N
        "GTAAGGGG",  # end of one RNA, start of the other: bases covered, not verbatim
    ]
    coverage, verbatim = ss.verbatim_coverage(windows, kmers, 4)
    np.testing.assert_allclose(coverage, [1.0, 0.0, 4 / 6, np.nan, 0.0, 1.0])
    np.testing.assert_array_equal(verbatim, [1.0, 0.0, 0.0, np.nan, 0.0, 0.0])
    # windows encoded one at a time give the same
    again = ss.verbatim_coverage(windows, kmers, 4, chunk=1)
    np.testing.assert_array_equal(again[0], coverage)
    np.testing.assert_array_equal(again[1], verbatim)
    # no training k-mers
    coverage, verbatim = ss.verbatim_coverage(["ACGTAC"], np.zeros(0, np.uint64), 4)
    assert coverage.tolist() == [0.0] and verbatim.tolist() == [0.0]
