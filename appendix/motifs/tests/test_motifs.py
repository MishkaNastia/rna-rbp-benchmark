"""Tests of the 4-mer enrichment (appendix/motifs/motifs.py), on small made-up windows."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from appendix.motifs import motifs as M

SETTINGS = {
    "k": 4,
    "split": "train",
    "pseudocount": 1,
    "near_site": 5,
    "bootstrap": {"resamples": 200, "seed": 42, "level": 0.95},
    "fdr": 0.05,
    "offsets": [-20, 17],
    "smooth": 3,
    "top": 3,
}


def random_seqs(rng: np.random.Generator, n: int, length: int) -> list[str]:
    return ["".join(rng.choice(list("ACGT"), length)) for _ in range(n)]


def planted(n_genes: int = 40, per_gene: int = 10, length: int = 41, seed: int = 0) -> pd.DataFrame:
    """Windows centred at 20; positives carry GCATG starting at the site."""
    rng = np.random.default_rng(seed)
    rows = []
    for gene in range(n_genes):
        for label in (0, 1):
            for seq in random_seqs(rng, per_gene, length):
                if label:
                    seq = seq[:20] + "GCATG" + seq[25:]
                rows.append({"gene_id": f"g{gene}", "label": label, "clip_index": 20, "seq": seq})
    return pd.DataFrame(rows)


def test_kmer_names_order():
    names = M.kmer_names(4)
    assert len(names) == 256 and names[0] == "AAAA" and names[-1] == "UUUU"
    assert names[147] == "GCAU"  # G 2, C 1, A 0, T 3: 2*64 + 16 + 3


def test_kmer_index_matches_counting_the_letters():
    seqs = random_seqs(np.random.default_rng(1), 6, 30)
    index = M.kmer_index(seqs, 4)
    assert index.shape == (6, 27)
    # the index of a start is its 4-mer's position in kmer_names (A 0, C 1, G 2, T/U 3)
    names = M.kmer_names(4)
    for seq, row in zip(seqs, index):
        read = [seq[start : start + 4].replace("T", "U") for start in range(27)]
        assert [names[column] for column in row] == read
    with pytest.raises(ValueError, match="shorter than k"):
        M.kmer_index(["ACG"], 4)


def test_site_mask_covers_near_positions():
    mask = M.site_mask(np.array([100, 0]), 198, 4, 5)
    # starts -8 … +5 from the site cover a position within +-5
    assert np.flatnonzero(mask[0]).tolist() == list(range(92, 106))
    # a site at position 0: starts 0 … 5 only
    assert np.flatnonzero(mask[1]).tolist() == list(range(6))


def test_zone_counts_add_up():
    seqs = random_seqs(np.random.default_rng(2), 8, 25)
    index = M.kmer_index(seqs, 4)
    labels = np.array([0, 1] * 4)
    genes = np.array([0, 0, 1, 1, 2, 2, 3, 3])
    counts = M.zone_counts(index, labels, genes, np.full(8, 12), 4, 4, 2)
    assert counts["all"].shape == (2, 4, 256)
    assert counts["all"][1].sum() == 4 * 22 and counts["all"][0].sum() == 4 * 22
    # starts covering offsets -2..2 around 12: starts 7 … 14 (8 per window)
    assert counts["site"].sum() == 8 * 8
    assert np.allclose(counts["site"] + counts["flank"], counts["all"])
    assert (counts["flank"] >= 0).all()


def test_log2_enrichment_values():
    pos = np.array([3.0, 1.0])
    neg = np.array([1.0, 3.0])
    # pseudocount 1: pos freq 4/6, 2/6; neg 2/6, 4/6
    assert np.allclose(M.log2_enrichment(pos, neg, 1), [1.0, -1.0])
    assert np.allclose(M.log2_enrichment(pos, pos, 0), 0.0)


def test_bootstrap_weights_and_reproducibility():
    w1 = M.bootstrap_weights(30, 50, [42, 7])
    w2 = M.bootstrap_weights(30, 50, [42, 7])
    assert np.array_equal(w1, w2) and w1.shape == (50, 30)
    assert np.all(w1.sum(axis=1) == 30)
    counts = np.random.default_rng(3).poisson(5, (2, 30, 256)).astype(float)
    # every gene once: the resample equals the estimate
    once = M.bootstrap_enrichment(counts, np.ones((1, 30)), 1)[0]
    assert np.allclose(once, M.log2_enrichment(counts[1].sum(0), counts[0].sum(0), 1))


def test_bh_matches_hand_computation():
    p = np.array([0.01, 0.04, 0.03, 0.2])
    # sorted 0.01, 0.03, 0.04, 0.2 -> *4/rank: 0.04, 0.06, 0.0533, 0.2 -> monotone 0.04, 0.0533, 0.0533, 0.2
    assert np.allclose(M.bh(p), [0.04, 0.16 / 3, 0.16 / 3, 0.2])
    assert M.bh(np.array([0.9, 0.95])).max() <= 1.0


def test_positional_counts_handle_shifted_sites():
    seqs = ["AAAAGCATAAAA", "AAGCATAAAAAA"]  # GCAT starts at 4 and at 2
    index = M.kmer_index(seqs, 4)
    counts, windows = M.positional_counts(index, np.array([1, 1]), np.array([4, 2]), (-2, 2), 256)
    assert counts.shape == (2, 5, 256) and windows.shape == (2, 5)
    # both windows have GCAT at offset 0 (index 2 of -2..2)
    assert counts[1, 2, 147] == 2 and counts[1, :, 147].sum() == 2
    assert windows[1].tolist() == [2, 2, 2, 2, 2] and windows[0].sum() == 0


def test_analyse_rbp_finds_a_planted_motif():
    windows = planted()
    table, positional, info = M.analyse_rbp("X", windows, SETTINGS, [42, 1])
    assert info["windows_pos"] == 400 and info["genes"] == 40 and info["centred_windows"] == 800
    best = table.sort_values("log2_all", ascending=False)["kmer"].head(2).tolist()
    assert set(best) == {"GCAU", "CAUG"}
    gcau = table.set_index("kmer").loc["GCAU"]
    assert gcau["q_all"] < 0.05 and gcau["ci_low_all"] > 0
    assert gcau["log2_site"] > gcau["log2_flank"]
    assert gcau["ci_low_all"] <= gcau["log2_all"] <= gcau["ci_high_all"]
    at = positional[(positional["kmer"] == "GCAU")].set_index("offset")
    assert at.loc[0, "pos_rate"] == 1.0 and at.loc[0, "neg_rate"] < 0.1
    assert len(positional) == 256 * 38


def test_specific_is_relative_to_the_other_rbps():
    rows = []
    for rbp, shift in (("A", 1.0), ("B", 0.0), ("C", 0.0), ("D", 3.0)):
        for kmer, base in (("AAAA", 0.5), ("CCCC", 0.0)):
            rows.append({"rbp": rbp, "kmer": kmer, **{f"log2_{z}": base + shift for z in M.ZONES}})
    out = M.add_specific(pd.DataFrame(rows)).set_index(["rbp", "kmer"])
    # A: 1.5 - median(0.5, 0.5, 3.5) = 1.0
    assert out.loc[("A", "AAAA"), "specific_all"] == pytest.approx(1.0)
    # D: 3.0 - median(1.0, 0.0, 0.0) = 3.0
    assert out.loc[("D", "CCCC"), "specific_flank"] == pytest.approx(3.0)


def test_end_to_end_tables_and_report(tmp_path):
    tables, profiles, infos = [], [], []
    for i, rbp in enumerate(("X", "Y", "Z")):
        windows = planted(n_genes=20, seed=i)
        if rbp != "X":  # only X has the motif
            windows.loc[windows["label"] == 1, "seq"] = (
                planted(n_genes=20, seed=10 + i).query("label == 0")["seq"].to_numpy()
            )
        table, profile, info = M.analyse_rbp(rbp, windows, SETTINGS, [42, i])
        tables.append(table)
        profiles.append(profile)
        infos.append(info)
    table = M.add_specific(pd.concat(tables, ignore_index=True))
    shared = M.shared_kmers(table, 0.05)
    top = M.top_kmers(table, 0.05, 3)
    rbps = M.rbp_summary(table, infos, 0.05)
    assert set(top.loc[top["rbp"] == "X", "kmer"].head(2)) == {"GCAU", "CAUG"}
    assert (top.groupby("rbp")["rank"].max() <= 3).all()
    assert len(shared) == 256 and {"median_site", "enriched_flank"} <= set(shared.columns)
    assert rbps.set_index("rbp").loc["X", "enriched_all"] >= 2
    M.write_report(tmp_path, rbps, shared, top, SETTINGS)
    assert "GCAU" in (tmp_path / "report.md").read_text()


def test_figures_are_written(tmp_path):
    import matplotlib

    matplotlib.use("Agg")
    table, profile, _info = M.analyse_rbp("X", planted(n_genes=10), SETTINGS, [42, 1])
    other = table.assign(rbp="Y", **{f"log2_{z}": 0.0 for z in M.ZONES})
    table = M.add_specific(pd.concat([table, other], ignore_index=True))
    top = M.top_kmers(table, 0.05, 3)
    M.plot_shared(table, M.shared_kmers(table, 0.05), tmp_path / "shared.png", n=5)
    M.plot_rbp_profiles(profile, top, "X", tmp_path / "x.png", 3, 5)
    M.plot_profile_grid(profile, top, tmp_path / "grid.png", 3, 5)
    assert all((tmp_path / f).stat().st_size > 0 for f in ("shared.png", "x.png", "grid.png"))
