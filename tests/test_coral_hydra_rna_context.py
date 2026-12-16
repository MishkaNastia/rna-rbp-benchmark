"""HydraRNA context experiments: sites, HydraRNA's inputs, the slices to cut, the subset."""

from __future__ import annotations

import io
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from omegaconf import DictConfig

from src.config import load_config
from src.coral_pipeline import hydra_rna_context as context
from src.data.prepare import prepare_sequences
from src.data.windows import extract_window
from tests.helpers import DATA_OVERRIDES, SEQS, write_split_file


def test_condition_input_is_the_prepared_window_or_the_whole_gene() -> None:
    rng = np.random.default_rng(0)
    for _ in range(300):
        gene = "".join(rng.choice(list("ACGT"), int(rng.integers(7, 60))))
        pos = int(rng.integers(len(gene)))
        length = int(rng.choice([1, 3, 5, 7]))
        start, size = context.condition_input(gene, pos, length)
        window, clip_index = extract_window(gene, pos, length // 2)
        assert (gene[start : start + size], pos - start) == (window, clip_index)
        assert context.condition_input(gene, pos, None) == (0, len(gene))
    with pytest.raises(ValueError, match="shorter than a 9-nt window"):
        context.condition_input("ACGT", 1, 9)


def test_nearest_positive_skips_the_site_itself_and_other_genes() -> None:
    genes = ["a", "a", "a", "a", "b", "b", "c", "d", "d"]
    positions = np.array([0, 10, 30, 12, 5, 100, 3, 7, 7])
    labels = np.array([1, 1, 0, 0, 1, 0, 0, 1, 1])
    distance = context.nearest_positive(genes, positions, labels)
    expected = [10, 10, 20, 2, np.nan, 95, np.nan, 0, 0]  # d: two positives at one position
    np.testing.assert_array_equal(distance, expected)


def test_genome_sequence_reads_across_lines_and_on_both_strands(tmp_path: Path) -> None:
    rng = np.random.default_rng(1)
    chroms = {"chr1": "".join(rng.choice(list("ACGTacgtN"), 50)), "chrX": "ACGTTGCA"}
    fasta, index, offset = io.StringIO(), [], 0
    for name, sequence in chroms.items():
        header = f">{name} description\n"
        lines = [sequence[i : i + 7] + "\n" for i in range(0, len(sequence), 7)]
        index.append(f"{name}\t{len(sequence)}\t{offset + len(header)}\t7\t8")
        fasta.write(header + "".join(lines))
        offset += len(header) + sum(map(len, lines))
    path = tmp_path / "genome.fa"
    path.write_text(fasta.getvalue())
    Path(f"{path}.fai").write_text("\n".join(index) + "\n")
    table = context.read_fasta_index(f"{path}.fai")
    with path.open("rb") as handle:
        for start, end in ((0, 50), (6, 8), (13, 30), (49, 50), (21, 21)):
            assert context.genome_sequence(handle, table, "chr1", start, end, "+") == (
                chroms["chr1"][start:end].upper()
            )
        assert context.genome_sequence(handle, table, "chrX", 1, 5, "-") == "AACG"
        with pytest.raises(ValueError, match="outside"):
            context.genome_sequence(handle, table, "chrX", 4, 9, "+")


def test_read_genes_parses_the_span_and_refuses_disagreeing_rows(tmp_path: Path) -> None:
    rows = pd.DataFrame(
        {
            "gene_id": ["g1", "g1", "g2"],
            "seq_col": ["ACG", "ACG", "TT"],
            "full_coordinates": ["chr1:10:13:+", "chr1:10:13:+", "chrUn_KI270742v1:0:2:-"],
        }
    )
    rows.to_parquet(tmp_path / "a.parquet")
    genes = context.read_genes(tmp_path / "a.parquet")
    assert genes.loc["g2"].tolist() == ["TT", "chrUn_KI270742v1", 0, 2, "-"]
    rows.loc[1, "seq_col"] = "ACC"
    rows.to_parquet(tmp_path / "b.parquet")
    with pytest.raises(ValueError, match="two sequences or spans"):
        context.read_genes(tmp_path / "b.parquet")


def test_experiment_settings_refuses_windows_that_do_not_fit() -> None:
    cfg = load_config("coral_hydra_rna_context")
    settings = context.experiment_settings(cfg)
    assert settings["max_gene_length"] == cfg.rna.max_length == 10240
    assert settings["conditions"] == {"window_201": 201, "context_1001": 1001, "full_context": None}
    bad = {
        "context.experiments.full_length.conditions.context_1001=1000": "positive odd",
        "context.experiments.full_length.conditions.context_1001=2001": "fit in the shortest",
        "context.experiments.full_length.conditions.window_201=101": "hold the 201-nt slice",
        "context.experiments.full_length.max_gene_length=1000": "not a range",
    }
    for override, message in bad.items():
        with pytest.raises(ValueError, match=message):
            context.experiment_settings(load_config("coral_hydra_rna_context", [override]))

    longer = load_config("coral_hydra_rna_context", ["context.experiment=increasing_context"])
    settings = context.experiment_settings(longer)
    assert settings["max_gene_length"] is None and settings["min_gene_length"] == 10241
    assert list(settings["conditions"].values()) == [201, 1001, 4095, 10239]
    bad = {
        # a whole gene of any length could exceed HydraRNA: never allowed without an upper limit
        "+context.experiments.increasing_context.conditions.full_context=null": "whole genes",
        "rna.max_length=4000": "and the encoder",
    }
    for override, message in bad.items():
        overrides = ["context.experiment=increasing_context", override]
        with pytest.raises(ValueError, match=message):
            context.experiment_settings(load_config("coral_hydra_rna_context", overrides))


def test_select_pairs_keeps_every_matching_group_balanced_and_the_strata() -> None:
    rng = np.random.default_rng(2)
    rows = []
    for gene in range(60):
        length = int(rng.choice([15_000, 60_000, 400_000]))
        for region in ("intron", "CDS"):
            for base in "ACGT":
                for _ in range(int(rng.integers(0, 4))):  # rbpkit: one negative per positive
                    rows += [
                        (f"g{gene}", region, base, length, 1),
                        (f"g{gene}", region, base, length, 0),
                    ]
    sites = pd.DataFrame(
        rows, columns=["gene_id", "region_col", "centre_base", "gene_length", "label"]
    )
    sites.index = sites.index * 3 + 7  # positions must not depend on the index
    keep = context.select_pairs(sites, 50, [20_000, 50_000, 300_000], (0, 1))
    chosen = sites[keep]
    assert chosen["label"].sum() == 50 and len(chosen) == 100
    groups = chosen.groupby(["gene_id", "region_col", "centre_base"])["label"].agg(["sum", "count"])
    assert (groups["sum"] * 2 == groups["count"]).all()
    # positives per region x length bin in proportion to the file's (largest remainders)
    positives = sites[sites["label"] == 1]
    strata = positives.groupby(["region_col", "gene_length"]).size() * 50 / len(positives)
    got = chosen[chosen["label"] == 1].groupby(["region_col", "gene_length"]).size()
    assert ((got.reindex(strata.index, fill_value=0) - strata).abs() < 1).all()
    again = context.select_pairs(sites, 50, [20_000, 50_000, 300_000], (0, 1))
    np.testing.assert_array_equal(keep, again)  # seeded
    assert context.select_pairs(sites, 10_000, [20_000], (0, 1)).all()  # fewer positives: all
    unbalanced = sites.drop(sites.index[sites["label"] == 0][:1])
    with pytest.raises(ValueError, match="more positives than negatives"):
        context.select_pairs(unbalanced, 5, [20_000], (0, 1))


def write_genome(path: Path, gene: str = SEQS["g1"]) -> None:
    """chr1 of 1,100 nt holding the synthetic gene g1 at 1000-1020 (+), as helpers.py places it."""
    chrom = "N" * 1000 + gene + "N" * 80
    lines = "".join(chrom[i : i + 60] + "\n" for i in range(0, len(chrom), 60))
    path.write_text(">chr1\n" + lines)
    Path(f"{path}.fai").write_text(f"chr1\t{len(chrom)}\t6\t60\t61\n")


def setup(
    tmp_path: Path,
    *overrides: str,
    conditions: str = "{window_3: 3, context_7: 7, full_context: null}",
) -> DictConfig:
    """Two synthetic split files, their prepared L7 and L3 sets and a genome; the task config."""
    for dataset, rbp in (("eCLIP_HepG2", "AUH"), ("eCLIP_K562", "QKI")):
        write_split_file(tmp_path / "clip_processed", dataset, rbp, 1, "train")
    shared = [f"paths.root={tmp_path}", *DATA_OVERRIDES, "data.cell_lines=[HepG2,K562]"]
    for length in (7, 3):
        prepare_sequences(load_config("prepare", [*shared, f"data.length={length}"]))
    write_genome(tmp_path / "genome.fa")
    experiment = "context.experiments.full_length"
    return load_config(
        "coral_hydra_rna_context",
        [
            *shared,
            "data.length=7",
            "context.slice_length=3",
            f"paths.scratch_dir={tmp_path}/scratch",
            f"paths.genome_fasta={tmp_path}/genome.fa",
            f"{experiment}.min_gene_length=7",
            f"{experiment}.max_gene_length=20",
            f"~{experiment}.conditions",
            f"+{experiment}.conditions={conditions}",
            *overrides,
        ],
    )


def test_prepare_context_inputs_writes_checked_sites_genes_and_slices(tmp_path: Path) -> None:
    cfg = setup(tmp_path)
    out = context.prepare_context_inputs(cfg)
    assert out == tmp_path / "scratch/coral_hydra_rna_context/eclip_train/full_length/inputs"
    sites = pd.read_parquet(out / "sites.parquet")
    # g1 (20 nt) keeps its 6 sites in each file; g2 (5 nt) has no 7-nt window; g3 no sites
    assert len(sites) == 12 and sites["eligible"].all()
    assert set(sites["gene_length"]) == {20}
    by_pos = sites[sites["cell_line"] == "HepG2"].set_index("pos_col")
    assert by_pos["slice_start"].to_dict() == {0: 0, 10: 9, 19: 17, 1: 0, 5: 4, 17: 16}
    assert by_pos["centred"].to_dict() == {
        0: False,
        10: True,
        19: False,
        1: False,
        5: True,
        17: False,
    }
    assert by_pos["nearest_positive"].to_dict() == {0: 10, 10: 9, 19: 9, 1: 1, 5: 5, 17: 2}
    for _, site in sites.iterrows():
        assert site["slice_id"] == f"g1:{site['slice_start']}"
        assert site["centre_base"] == SEQS["g1"][site["pos_col"]]

    genes = pd.read_csv(out / "genes.csv")
    assert genes.to_dict("records") == [{"gene_id": "g1", "length": 20, "sequence": SEQS["g1"]}]
    slices = pd.read_csv(out / "slices.csv")
    # both files share g1, and pos 0 and pos 1 share a slice: 5 distinct slices per condition
    assert slices.groupby("condition").size().to_dict() == {
        "context_7": 5,
        "full_context": 5,
        "window_3": 5,
    }
    full = slices[slices["condition"] == "full_context"]
    assert (full["input_start"] == 0).all() and (full["input_length"] == 20).all()
    window = slices[slices["condition"] == "window_3"]
    assert (window["input_start"] == window["slice_start"]).all()
    context_7 = slices[slices["condition"] == "context_7"].set_index("slice_start")
    assert context_7["input_start"].to_dict() == {0: 0, 4: 2, 9: 7, 16: 13, 17: 13}
    # states are named by the source coordinates, not by the slice's nucleotides
    for row in slices.itertuples():
        assert row.state_id == f"g1:{row.input_start}+{row.input_length}:{row.slice_start}"
    per_file = {p.stem: pd.read_csv(p) for p in sorted((out / "slices").glob("*.csv"))}
    assert list(per_file) == ["HepG2_AUH_rep1", "K562_QKI_rep1"]
    for unit, table in per_file.items():
        mine = sites[sites["cell_line"] + "_" + sites["RBP"] + "_rep1" == unit]
        assert set(table["slice_id"]) == set(mine["slice_id"])
    union = pd.concat(per_file.values()).drop_duplicates()
    columns = list(slices.columns)
    assert (
        union.sort_values(columns).to_numpy().tolist()
        == slices.sort_values(columns).to_numpy().tolist()
    )
    prepared = pd.read_parquet(tmp_path / "sequences/L3/AUH/train.parquet").set_index("site_id")
    hepg2 = sites[sites["cell_line"] == "HepG2"]
    cut = [SEQS["g1"][s : s + 3] for s in hepg2["slice_start"]]
    assert prepared.loc[hepg2["site_id"], "seq"].tolist() == cut

    coverage = pd.read_csv(out / "coverage.csv")
    assert coverage[["sites", "positives", "eligible_sites", "few_positives"]].to_dict("list") == {
        "sites": [6, 6],
        "positives": [3, 3],
        "eligible_sites": [6, 6],
        "few_positives": [True, True],
    }
    summary = json.loads((out / "summary.json").read_text())
    assert summary["genome"] == {"genes": 1, "equal": 1, "mismatches": []}
    assert summary["conditions"]["full_context"] == {"inputs": 1, "input_nt": 20, "slices": 5}
    assert summary["conditions"]["context_7"] == {"inputs": 4, "input_nt": 28, "slices": 5}
    with pytest.raises(ValueError, match="holds finished inputs"):
        context.prepare_context_inputs(cfg)


def test_genes_outside_the_range_are_recorded_not_used(tmp_path: Path) -> None:
    cfg = setup(tmp_path, "context.experiments.full_length.max_gene_length=19")
    out = context.prepare_context_inputs(cfg)
    sites = pd.read_parquet(out / "sites.parquet")
    assert len(sites) == 12 and not sites["eligible"].any()
    assert pd.read_csv(out / "slices.csv").empty
    coverage = pd.read_csv(out / "coverage.csv")
    assert coverage["longer_gene_sites"].tolist() == [6, 6]


def test_no_upper_gene_length_keeps_every_long_enough_gene(tmp_path: Path) -> None:
    experiment = "context.experiments.full_length"
    cfg = setup(
        tmp_path, f"{experiment}.max_gene_length=null", conditions="{window_3: 3, context_7: 7}"
    )
    out = context.prepare_context_inputs(cfg)
    assert pd.read_parquet(out / "sites.parquet")["eligible"].all()
    assert pd.read_csv(out / "coverage.csv")["longer_gene_sites"].tolist() == [0, 0]
    assert set(pd.read_csv(out / "slices.csv")["condition"]) == {"window_3", "context_7"}


def test_an_experiment_with_positives_per_file_selects_a_subset(tmp_path: Path) -> None:
    experiment = "context.experiments.full_length"
    assert context.experiment_settings(setup(tmp_path / "all"))["positives_per_file"] is None
    cfg = setup(tmp_path / "subset", f"{experiment}.positives_per_file=1")
    assert context.experiment_settings(cfg)["positives_per_file"] == 1
    # The synthetic files do not match negatives on the centre base (the real ones are 1:1 in
    # every file), so the subset refuses them instead of breaking the matching.
    with pytest.raises(ValueError, match="more positives than negatives"):
        context.prepare_context_inputs(cfg)
    with pytest.raises(ValueError, match="positives_per_file must be positive"):
        context.experiment_settings(setup(tmp_path / "zero", f"{experiment}.positives_per_file=0"))


def test_a_gene_that_differs_from_the_genome_stops_the_run(tmp_path: Path) -> None:
    cfg = setup(tmp_path)
    write_genome(tmp_path / "genome.fa", gene="T" + SEQS["g1"][1:])
    with pytest.raises(ValueError, match="genes differ from the genome"):
        context.prepare_context_inputs(cfg)
    assert not (Path(cfg.paths.coral_hydra_rna_context_work_dir) / "full_length").exists()
