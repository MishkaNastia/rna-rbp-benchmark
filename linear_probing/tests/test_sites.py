"""Tests of step 1 (the site table), on small synthetic data; no real files are read."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
import yaml

from linear_probing import sites as S
from linear_probing.config import CONFIG_FILE, load_config

LENGTH = 5  # short windows: radius 2


def window(rbp, split, gene, label, seq, cell_line="HepG2", clip_index=2, region="intron"):
    """One row with the columns the site table uses."""
    return {
        "RBP": rbp,
        "split": split,
        "cell_line": cell_line,
        "replicate": 1,
        "gene_id": gene,
        "region_col": region,
        "label": label,
        "is_crosslinked": bool(label),
        "seq": seq,
        "clip_index": clip_index,
        "length": LENGTH,
        "window": (LENGTH - 1) // 2,
    }


def frame(rows):
    """Rows with unique site ids."""
    out = pd.DataFrame(rows)
    out["site_id"] = [f"{r['RBP']}:{r['gene_id']}:{r['split']}:{i}" for i, r in out.iterrows()]
    return out


# ---------------------------------------------------------------- config


def test_load_config_fills_placeholders(tmp_path, monkeypatch):
    path = tmp_path / "c.yaml"
    path.write_text(
        yaml.safe_dump(
            {
                "paths": {
                    "root": "/default/root",
                    "scratch": "/scratch/{user}",
                    "sites_dir": "{root}/lp/sites",
                    "embedding_dir": "{scratch}/lp/emb",
                }
            }
        )
    )
    monkeypatch.setenv("USER", "someone")
    monkeypatch.delenv("RNA_BENCHMARK_ROOT", raising=False)
    cfg = load_config(path)
    assert cfg["paths"]["sites_dir"] == "/default/root/lp/sites"
    assert cfg["paths"]["embedding_dir"] == "/scratch/someone/lp/emb"
    monkeypatch.setenv("RNA_BENCHMARK_ROOT", "/other")
    cfg = load_config(path)
    assert cfg["paths"]["root"] == "/other"
    assert cfg["paths"]["sites_dir"] == "/other/lp/sites"


def test_shipped_config_is_complete():
    cfg = load_config(CONFIG_FILE)
    for split in cfg["data"]["splits"]:
        assert f"{split}_windows" in cfg["paths"] and f"{split}_report" in cfg["paths"]
    assert "{" not in "".join(cfg["paths"].values())
    assert cfg["selection"] == {"n_rbps": 15, "seed": 42}


# ---------------------------------------------------------------- draw


def test_draw_is_deterministic_and_independent_of_order():
    names = [f"RBP{i:02d}" for i in range(63)]
    drawn = S.draw_rbps(names, 15, 42)
    assert drawn == S.draw_rbps(list(reversed(names)), 15, 42)
    expected = np.random.default_rng(42).choice(sorted(names), size=15, replace=False)
    assert drawn == expected.tolist()
    assert len(set(drawn)) == 15 and set(drawn) <= set(names)
    assert drawn != S.draw_rbps(names, 15, 43)


@pytest.mark.parametrize("n", [0, 4])
def test_draw_refuses_impossible_sizes(n):
    with pytest.raises(ValueError):
        S.draw_rbps(["A", "B", "C"], n, 42)


def test_draw_refuses_repeated_names():
    with pytest.raises(ValueError):
        S.draw_rbps(["A", "A", "B"], 2, 42)


def test_eligible_rbps_need_sites_in_every_split():
    def summary(rows):
        return pd.DataFrame(rows, columns=["cell_line", "rbp", "replicate", "final sites"])

    train = summary(
        [("HepG2", "A", 1, 10), ("HepG2", "B", 1, 10), ("HepG2", "C", 1, 10), ("K562", "D", 1, 9)]
    )
    val = summary([("HepG2", "A", 1, 5), ("HepG2", "B", 1, 0), ("HepG2", "C", 1, 5)])
    test = summary([("HepG2", "C", 1, 5), ("HepG2", "A", 1, 5), ("HepG2", "A", 2, 5)])
    assert S.eligible_rbps({"train": train, "val": val, "test": test}, "HepG2", 1) == ["A", "C"]


# ---------------------------------------------------------------- run-level checks


def run_config(split, **changes):
    cfg = {
        "paths": {"clip_dir": "/clip", "output_dir": f"/out/{split}"},
        "data": {"protocol": "eCLIP", "split": split, "length": 201, "replicates": [1]},
        "preprocessing": {"validate": True, "files": None},
    }
    for key, value in changes.items():
        section, name = key.split(".")
        cfg[section][name] = value
    return cfg


def test_compare_configs_allows_only_split_and_output_paths_to_differ():
    configs = {split: run_config(split) for split in ("test", "train", "val")}
    assert all(S.compare_configs(configs, 201).values())
    configs["val"] = run_config("val", **{"preprocessing.validate": False})
    failed = [name for name, ok in S.compare_configs(configs, 201).items() if not ok]
    assert failed == ["val: same settings as test"]
    configs["val"] = run_config("train")
    assert not S.compare_configs(configs, 201)["val: config.yaml is of split val"]
    assert not all(S.compare_configs({"test": run_config("test")}, 101).values())


def test_check_sources_detects_a_changed_file(tmp_path):
    clip = tmp_path / "clip"
    clip.mkdir()
    paths = {}
    for rbp in ("A", "B"):
        paths[rbp] = clip / f"{rbp}.parquet"
        paths[rbp].write_bytes(rbp.encode() * 100)
    summary = pd.DataFrame(
        {
            "cell_line": "HepG2",
            "replicate": 1,
            "rbp": ["A", "B"],
            "path": [str(p) for p in paths.values()],
        }
    )
    sources = pd.DataFrame(
        {
            "path": [str(p) for p in paths.values()],
            "size": [p.stat().st_size for p in paths.values()],
            "sha256": [hashlib.sha256(p.read_bytes()).hexdigest() for p in paths.values()],
        }
    )
    ok = S.check_sources(summary, sources, ["A", "B"], "HepG2", 1, clip)
    assert ok[["in_clip_dir", "size_ok", "sha256_ok"]].all().all()
    paths["B"].write_bytes(b"C" * 100)  # same size, other content
    changed = S.check_sources(summary, sources, ["A", "B"], "HepG2", 1, clip).set_index("rbp")
    assert changed.loc["A", "sha256_ok"] and not changed.loc["B", "sha256_ok"]
    assert changed.loc["B", "size_ok"]
    with pytest.raises(ValueError):
        S.check_sources(summary, sources, ["A", "Z"], "HepG2", 1, clip)


def test_check_rows_catches_bad_windows():
    good = frame([window("A", "train", "g1", 1, "ACGTA"), window("A", "train", "g1", 0, "CCGTA")])
    assert all(S.check_rows(good, "train", "HepG2", 1, LENGTH).values())
    bad = good.copy()
    bad.loc[0, "is_crosslinked"] = False
    assert not S.check_rows(bad, "train", "HepG2", 1, LENGTH)["label equals is_crosslinked"]
    bad = good.copy()
    bad.loc[1, "seq"] = "ACG"
    assert not S.check_rows(bad, "train", "HepG2", 1, LENGTH)["sequence length"]
    bad = good.copy()
    bad.loc[1, "site_id"] = bad.loc[0, "site_id"]
    assert not S.check_rows(bad, "train", "HepG2", 1, LENGTH)["site_id unique"]
    one_class = good.iloc[:1]
    assert not S.check_rows(one_class, "train", "HepG2", 1, LENGTH)["both classes"]


def test_gene_overlaps_counts_shared_genes_per_pair():
    frames = {
        "train": pd.DataFrame({"gene_id": ["g1", "g2", "g3"]}),
        "val": pd.DataFrame({"gene_id": ["g4", "g3"]}),
        "test": pd.DataFrame({"gene_id": ["g5"]}),
    }
    assert S.gene_overlaps(frames) == {"train&val": 1, "train&test": 0, "val&test": 0}


# ---------------------------------------------------------------- removals and balance


def test_in_alphabet_is_strict():
    seqs = pd.Series(["ACGTA", "ACGNA", "acgta", "ACGUA"])
    assert S.in_alphabet(seqs, "ACGT").tolist() == [True, False, False, False]


def test_cross_split_duplicates_marks_later_splits_and_labels():
    frames = {
        "train": pd.DataFrame({"seq": ["AAAAA", "CCCCC", "CCCCC"], "label": [1, 0, 0]}),
        "val": pd.DataFrame({"seq": ["AAAAA", "GGGGG", "GGGGG"], "label": [0, 1, 1]}),
        "test": pd.DataFrame({"seq": ["GGGGG", "TTTTT", "CCCCC", "AAAAA"], "label": [1, 0, 0, 1]}),
    }
    marks = S.cross_split_duplicates(frames)
    assert not marks["train"].to_numpy().any()  # duplicates within a split are not marked
    assert marks["val"]["in_earlier"].tolist() == [True, False, False]
    assert marks["val"]["in_first"].tolist() == [True, False, False]
    assert marks["val"]["same_label_in_first"].tolist() == [False, False, False]
    assert marks["test"]["in_earlier"].tolist() == [True, False, True, True]
    assert marks["test"]["in_first"].tolist() == [False, False, True, True]  # GGGGG: val only
    assert marks["test"]["same_label_in_first"].tolist() == [False, False, True, True]
    assert marks["test"].index.equals(frames["test"].index)


def test_target_nucleotides_follow_clip_index():
    rows = pd.DataFrame({"seq": ["ACGTA", "ACGTA"], "clip_index": [2, 0]})
    assert S.target_nucleotides(rows).tolist() == ["G", "A"]


def test_balance_counts_unbalanced_matching_cells():
    rows = frame(
        [
            window("A", "test", "g1", 1, "AAGAA"),  # cell g1/intron/G: 1 pos, 1 neg
            window("A", "test", "g1", 0, "CCGCC"),
            window("A", "test", "g2", 1, "AATAA"),  # cell g2/intron/T: 2 pos, 0 neg
            window("A", "test", "g2", 1, "CCTCC"),
            window("A", "test", "g2", 0, "CCACC"),  # cell g2/intron/A: 0 pos, 1 neg
            window("A", "test", "g2", 0, "GGTGG", region="exon"),  # g2/exon/T: 0 pos, 1 neg
        ]
    )
    result = S.balance(rows)
    assert result["sites"] == 6 and result["positives"] == 3 and result["negatives"] == 3
    assert result["positive_share"] == 0.5
    assert result["cells"] == 4 and result["unbalanced_cells"] == 3
    assert result["sites_in_unbalanced_cells"] == 4
    assert result["unbalanced_share"] == pytest.approx(4 / 6)
    assert result["excess_share"] == pytest.approx(4 / 6)


def test_disrupted_uses_both_limits():
    before = {"positive_share": 0.5, "unbalanced_share": 0.10}
    limits = ([0.49, 0.51], 0.01)
    assert not S.disrupted(before, {"positive_share": 0.505, "unbalanced_share": 0.105}, *limits)
    assert S.disrupted(before, {"positive_share": 0.52, "unbalanced_share": 0.10}, *limits)
    assert S.disrupted(before, {"positive_share": 0.5, "unbalanced_share": 0.12}, *limits)


# ---------------------------------------------------------------- table, hash, writing


def small_table():
    sites = frame(
        [
            window("A", "train", "g1", 1, "ACGTA"),
            window("A", "train", "g1", 0, "CCGTA"),
            window("A", "test", "g2", 1, "GGGTA", clip_index=0),
            window("A", "test", "g2", 0, "TTGTA"),
        ]
    )
    return S.SiteTable(
        sites=sites,
        report=pd.DataFrame({"rbp": ["A"], "split": ["train"]}),
        balance=pd.DataFrame({"rbp": ["A"], "stage": ["after"]}),
        sources=pd.DataFrame({"rbp": ["A"]}),
        overlaps=pd.DataFrame({"rbp": ["A"], "train&test": [0]}),
        selection={"seed": 42, "drawn_order": ["A"], "selected": ["A"]},
        checks={"ok": True},
        inputs={},
        table_hash=S.table_hash(sites),
        disrupted=[],
    )


def test_table_hash_is_the_same_for_parquet_and_csv_and_depends_on_order(tmp_path):
    table = small_table()
    out = S.write_site_table(table, {"x": 1}, tmp_path / "sites")
    from_parquet = pd.read_parquet(out / "sites.parquet")
    from_csv = pd.read_csv(out / "sites.csv.gz", keep_default_na=False)
    assert S.table_hash(from_parquet) == S.table_hash(from_csv) == table.table_hash
    assert S.table_hash(table.sites.iloc[::-1]) != table.table_hash


def test_write_site_table_writes_every_file_and_refuses_to_overwrite(tmp_path):
    table = small_table()
    table.selection = {"seed": 42, "drawn_order": ["B", "A"], "selected": ["A", "B"]}
    out = S.write_site_table(table, {"x": 1}, tmp_path / "sites")
    names = {path.name for path in out.iterdir()}
    assert names == {
        "sites.parquet",
        "sites.csv.gz",
        "sites_report.csv",
        "sites_balance.csv",
        "sources.csv",
        "gene_overlaps.csv",
        "selection.json",
        "selected_rbps.txt",
        "manifest.json",
    }
    selection = json.loads((out / "selection.json").read_text())
    assert (out / "selected_rbps.txt").read_text().splitlines() == selection["selected"]
    manifest = json.loads((out / "manifest.json").read_text())
    assert manifest["table_hash"] == table.table_hash and manifest["sites"] == 4
    with pytest.raises(FileExistsError):
        S.write_site_table(table, {"x": 1}, out)
    S.write_site_table(table, {"x": 2}, out, overwrite=True)
    assert json.loads((out / "manifest.json").read_text())["config"] == {"x": 2}
    assert [path.name for path in tmp_path.iterdir()] == ["sites"]  # no staging folder left


# ---------------------------------------------------------------- build, end to end


def fake_dataset(tmp_path: Path, monkeypatch, val_gene: str = "v1"):
    """Reports, source files and window sets of three RBPs; C has no test windows.

    A (train: HepG2 g1/g2 and a K562 row on test gene t1; val: one positive repeats a train
    positive, one positive-negative pair is new; test: one positive repeats a val positive,
    one positive has an N). B is clean.
    """
    splits = ["train", "val", "test"]
    rows = {
        "train": [
            window("A", "train", "g1", 1, "AAGAA"),
            window("A", "train", "g1", 0, "CCGCC"),
            window("A", "train", "g2", 1, "AATAA"),
            window("A", "train", "g2", 0, "CCTCC"),
            window("A", "train", "t1", 1, "GGGGG", cell_line="K562"),
            window("B", "train", "h1", 1, "ACGTA"),
            window("B", "train", "h1", 0, "CAGTC"),
        ],
        "val": [
            window("A", "val", val_gene, 1, "AAGAA"),  # repeats a train window
            window("A", "val", val_gene, 0, "TTGTT"),
            window("A", "val", "v2", 1, "AACAA"),
            window("A", "val", "v2", 0, "GGCGG"),
            window("B", "val", "h2", 1, "TCGTA"),
            window("B", "val", "h2", 0, "GAGTC"),
        ],
        "test": [
            window("A", "test", "t1", 1, "AACAA"),  # repeats a val window
            window("A", "test", "t1", 0, "TTCTT"),
            window("A", "test", "t2", 1, "ANGAA"),  # not ACGT
            window("A", "test", "t2", 0, "CTGCT"),
            window("A", "test", "t3", 1, "TAGAT"),
            window("A", "test", "t3", 0, "GTGTG"),
            window("B", "test", "h3", 1, "ACGAA"),
            window("B", "test", "h3", 0, "CAGAC"),
        ],
    }
    frames = {split: frame(rows[split]) for split in splits}
    clip = tmp_path / "clip"
    clip.mkdir()
    cfg = {
        "paths": {"clip_dir": str(clip)},
        "data": {"cell_line": "HepG2", "replicate": 1, "length": LENGTH, "splits": splits},
        "selection": {"n_rbps": 2, "seed": 42},
        "filters": {"alphabet": "ACGT"},
        "balance": {"share_range": [0.49, 0.51], "max_unbalanced_increase": 0.01},
    }
    sources, window_files = {}, {}
    for split in splits:
        report = tmp_path / "reports" / split
        report.mkdir(parents=True)
        windows = tmp_path / "windows" / split
        windows.mkdir(parents=True)
        cfg["paths"][f"{split}_report"] = str(report)
        cfg["paths"][f"{split}_windows"] = str(windows)
        summary_rows, source_rows = [], []
        rbps = ["A", "B", "C"] if split != "test" else ["A", "B"]
        for rbp in rbps:
            source = clip / f"{rbp}_{split}.parquet"
            source.write_bytes(f"{rbp}{split}".encode())
            summary_rows.append(("HepG2", rbp, 1, 4, str(source)))
            source_rows.append(
                (
                    str(source),
                    source.stat().st_size,
                    hashlib.sha256(source.read_bytes()).hexdigest(),
                )
            )
            (windows / f"{rbp}.parquet").write_bytes(f"windows {rbp} {split}".encode())
        pd.DataFrame(
            summary_rows, columns=["cell_line", "rbp", "replicate", "final sites", "path"]
        ).to_csv(report / "summary.csv", index=False)
        sources[split] = pd.DataFrame(source_rows, columns=["path", "size", "sha256"])
        sources[split].to_csv(report / "sources.csv", index=False)
        run = run_config(split, **{"data.length": LENGTH, "paths.clip_dir": str(clip)})
        (report / "config.yaml").write_text(yaml.safe_dump(run))
        window_files[split] = {rbp: windows / f"{rbp}.parquet" for rbp in rbps}

    def fake_load(rbp_dir, report_dir, rbps):
        split = Path(report_dir).name
        keep = frames[split]["RBP"].isin(rbps)
        return SimpleNamespace(
            sites=frames[split][keep].reset_index(drop=True),
            files={rbp: window_files[split][rbp] for rbp in rbps},
            sources=sources[split],
        )

    monkeypatch.setattr(S, "load_sequence_set", fake_load)
    return cfg


def test_build_site_table_end_to_end(tmp_path, monkeypatch):
    cfg = fake_dataset(tmp_path, monkeypatch)
    table = S.build_site_table(cfg)
    assert table.selection["eligible"] == ["A", "B"]  # C has no test windows
    assert table.selection["selected"] == ["A", "B"]
    assert set(table.sites["cell_line"]) == {"HepG2"}  # the K562 row on a test gene is gone
    assert table.sites["RBP"].tolist() == ["A"] * 13 + ["B"] * 6  # only the N window is gone
    report = table.report.set_index(["rbp", "split"])
    assert report.loc[("A", "train"), "rows_in_file"] == 5
    assert report.loc[("A", "train"), "rows_selected"] == 4
    val, test = report.loc[("A", "val")], report.loc[("A", "test")]
    assert (val["kept"], val["dropped_alphabet"]) == (4, 0)
    assert (val["dup_in_earlier_split"], val["dup_in_earlier_split_positives"]) == (1, 1)
    assert (val["dup_in_train"], val["dup_in_train_same_label"]) == (1, 1)
    assert (test["kept"], test["dropped_alphabet"]) == (5, 1)
    assert (test["dup_in_earlier_split"], test["dup_in_train"]) == (1, 0)  # repeats val only
    assert report.loc[("A", "train"), "dup_in_earlier_split"] == 0
    assert report.loc[("B", "test"), "kept"] == 2
    assert table.overlaps.drop(columns="rbp").to_numpy().sum() == 0
    # duplicates are kept, so only A's test (the N positive is gone, share 2/5) is flagged
    assert table.disrupted == ["A test"]
    after = table.balance[table.balance["stage"] == "after"].set_index(["rbp", "split"])
    assert after.loc[("A", "val"), "positive_share"] == 0.5
    assert after.loc[("A", "val"), "unbalanced_cells"] == 0
    assert after.loc[("A", "test"), "positive_share"] == pytest.approx(2 / 5)
    assert not after.loc[("B", "test"), "disrupted"]
    assert table.table_hash == S.table_hash(table.sites)
    assert all(table.checks.values())


def test_build_site_table_stops_when_splits_share_a_gene(tmp_path, monkeypatch):
    cfg = fake_dataset(tmp_path, monkeypatch, val_gene="g1")  # val gene also in train
    with pytest.raises(ValueError, match="share genes"):
        S.build_site_table(cfg)


def test_build_site_table_stops_on_a_changed_source(tmp_path, monkeypatch):
    cfg = fake_dataset(tmp_path, monkeypatch)
    (Path(cfg["paths"]["clip_dir"]) / "A_val.parquet").write_bytes(b"Bval")  # same size
    with pytest.raises(ValueError, match="sha256_ok"):
        S.build_site_table(cfg)
