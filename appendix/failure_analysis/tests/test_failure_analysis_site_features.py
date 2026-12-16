"""Tests of the P4 per-site feature helpers on synthetic inputs."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from appendix.failure_analysis import site_features as sf

MEME = """MEME version 4

ALPHABET= ACGT

MOTIF QKI_test1
letter-probability matrix: alength= 4 w= 3 nsites= 20 E= 0
 1.0 0.0 0.0 0.0
 0.0 1.0 0.0 0.0
 0.0 0.0 1.0 0.0

MOTIF OTHER_x
letter-probability matrix: alength= 4 w= 2 nsites= 20 E= 0
 0.25 0.25 0.25 0.25
 0.25 0.25 0.25 0.25
"""


def test_read_meme_and_rbp_motifs(tmp_path: Path) -> None:
    path = tmp_path / "motifs.meme"
    path.write_text(MEME)
    motifs = sf.read_meme(path)
    assert sorted(motifs) == ["OTHER_x", "QKI_test1"]
    assert motifs["QKI_test1"].shape == (3, 4)
    assert list(sf.rbp_motifs(motifs, "QKI")) == ["QKI_test1"]
    assert sf.rbp_motifs(motifs, "QK") == {}


def test_motif_track_scores_exact_match_at_its_centre(tmp_path: Path) -> None:
    path = tmp_path / "motifs.meme"
    path.write_text(MEME)
    motif = sf.rbp_motifs(sf.read_meme(path), "QKI")
    codes = sf.encode(["TTACGTT", "TTTTTTT"], 7)
    track = sf.motif_track(codes, motif)
    # ACG starts at 2, its centre (width 3 // 2 = 1) is position 3: the best possible score
    assert track[0, 3] == pytest.approx(1.0)
    assert track[0].argmax() == 3
    assert track[1].max() == pytest.approx(0.0, abs=1e-6)  # TTT: the worst possible score
    assert (track[:, 0] == -1).all()  # no motif centred at the first position


def test_kmer_counts_and_composition() -> None:
    codes = sf.encode(["ACGT", "ACNT"], 4)
    counts = sf.kmer_counts(codes, 2)
    assert counts[0].sum() == 3 and counts[1].sum() == 1  # AC only: CN and NT hold an N
    comp = sf.composition(["AAAAACCCCC", "ACGUACGU"], 10)
    assert comp.loc[0, "gc"] == pytest.approx(0.5)
    assert comp.loc[0, "entropy"] == pytest.approx(1.0)
    assert comp.loc[0, "longest_homopolymer"] == 5
    assert comp.loc[0, "homopolymer_fraction"] == pytest.approx(1.0)
    assert comp.loc[1, "t"] == pytest.approx(0.25)  # U read as T
    assert comp.loc[1, "n_fraction"] == pytest.approx(0.0)  # shorter than the length: padding
    assert comp.loc[1, "entropy"] == pytest.approx(2.0)


def test_gene_coordinates_and_interval_helpers() -> None:
    # gene [100, 200) on each strand; interval [110, 120)
    assert [a.tolist() for a in sf.to_gene(np.array([110]), np.array([120]), 100, 200, "+")] == [
        [10],
        [20],
    ]
    assert [a.tolist() for a in sf.to_gene(np.array([110]), np.array([120]), 100, 200, "-")] == [
        [80],
        [90],
    ]
    starts, ends = np.array([0, 50]), np.array([10, 60])
    assert sf.overlaps(
        starts, ends, np.array([5, 10, 55, 70]), np.array([6, 50, 56, 80])
    ).tolist() == [
        True,
        False,
        True,
        False,
    ]
    assert np.allclose(
        sf.containing_length(starts, ends, np.array([3, 20, 59])), [10, np.nan, 10], equal_nan=True
    )
    assert sf.nearest_distance(np.array([10, 50]), np.array([0, 30, 49])).tolist() == [10, 20, 1]
    n, reads = sf.count_in(
        np.array([5, 10, 15]), np.array([1.0, 2.0, 3.0]), np.array([5]), np.array([10])
    )
    assert n.tolist() == [2] and reads.tolist() == [3.0]


def test_repeat_family_from_classes(tmp_path: Path) -> None:
    path = tmp_path / "classes.tsv"
    path.write_text(
        "name\tclass\tfamily\n"
        "AluSx1\tSINE\tAlu\n"
        "L1PA2\tLINE\tL1\n"
        "MER41B\tLTR\tERV1\n"
        "MER20\tDNA\thAT-Charlie\n"
        "HERVH-int\tLTR\tERV1\n"
        "FLAM_A\tSINE\tAlu\n"
        "(CA)n\tSimple_repeat\tSimple_repeat\n"
        "tRNA-Ala\ttRNA\ttRNA\n"
        "Eutr18\tLTR?\tLTR?\n"
        "Eutr18\tLTR\tLTR\n"
        "MER124\tDNA?\tDNA?\n"
    )
    classes = sf.read_repeat_classes(path)
    assert classes["Eutr18"] == ("LTR", "LTR")  # the certain class wins
    family = {name: sf.repeat_family(name, classes) for name in classes}
    assert family == {
        "(CA)n": "simple/low complexity",
        "AluSx1": "Alu",
        "Eutr18": "LTR/ERV",
        "FLAM_A": "Alu",  # a name prefix would miss it
        "HERVH-int": "LTR/ERV",
        "L1PA2": "L1",
        "MER124": "DNA",  # uncertain call, '?' dropped
        "MER20": "DNA",  # MER* is not always an LTR
        "MER41B": "LTR/ERV",
        "tRNA-Ala": "other",
    }
    assert sf.repeat_family("unknown", classes) == "other"


def test_dust_score_does_not_grow_with_length() -> None:
    rng = np.random.default_rng(0)
    seqs = {n: "".join(rng.choice(list("ACGT"), n)) for n in (101, 1001)}
    short = sf.dust_score(sf.encode([seqs[101]], 101))[0]
    long = sf.dust_score(sf.encode([seqs[1001]], 1001))[0]
    assert 0.3 < short < 1.0 and 0.3 < long < 1.0  # about 0.5 for random sequence
    assert sf.dust_score(sf.encode(["A" * 64], 64))[0] == pytest.approx(31.0)
    # half low-complexity: the A-stretch stretches score high, the rest about 0.5
    mixed = sf.dust_score(sf.encode(["A" * 96 + seqs[101][:96]], 192))[0]
    assert 5 < mixed < 31
    # stretches mostly N are left out; all N gives NaN
    assert np.isnan(sf.dust_score(sf.encode(["N" * 101], 101))[0])


def test_subtract_intervals() -> None:
    s, e = sf.subtract_intervals(
        np.array([0, 20, 50]), np.array([10, 40, 60]), np.array([5, 25, 30]), np.array([8, 28, 35])
    )
    assert s.tolist() == [0, 8, 20, 28, 35, 50] and e.tolist() == [5, 10, 25, 30, 40, 60]
    s, e = sf.subtract_intervals(np.array([0]), np.array([10]), np.array([]), np.array([]))
    assert s.tolist() == [0] and e.tolist() == [10]
    s, e = sf.subtract_intervals(np.array([0]), np.array([10]), np.array([-5]), np.array([20]))
    assert len(s) == 0


def test_read_cds(tmp_path: Path) -> None:
    from appendix.failure_analysis.transcripts import read_cds

    gtf = tmp_path / "a.gtf"
    rows = [
        ("chr1", "HAVANA", "gene", 1, 100, ".", "+", ".", 'gene_id "G1";'),
        ("chr1", "HAVANA", "CDS", 10, 20, ".", "+", "0", 'gene_id "G1"; transcript_id "T1";'),
        ("chr1", "HAVANA", "exon", 5, 30, ".", "+", ".", 'gene_id "G1"; transcript_id "T1";'),
        ("chr1", "HAVANA", "CDS", 40, 50, ".", "+", "0", 'gene_id "G2"; transcript_id "T2";'),
    ]
    gtf.write_text("#c\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows))
    cds = read_cds(gtf, ["G1"])
    assert cds.to_dict("records") == [{"gene_id": "G1", "start": 10, "end": 20}]
