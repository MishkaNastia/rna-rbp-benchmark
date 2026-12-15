"""Stage 1 of the failure-mode analysis (src/failure_analysis/unify.py) on synthetic runs.

Two RBPs, prepared sets of 5 and 9 nt, and two arms laid out like the real ones: ``pre``
(part files, probability only, all lengths) and ``fro`` (one scores file with margin, 9 nt).
"""

import gzip
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from omegaconf import DictConfig, OmegaConf

from src.failure_analysis import unify as u

LENGTHS = (5, 9)
#: site, gene, position, region, label, cell line, centre base, lengths it is prepared at
SITES = [
    ("s1", "ENSG01.1", 10, "intron", 1, "HepG2", "A", LENGTHS),
    ("s2", "ENSG01.1", 40, "intron", 0, "HepG2", "A", LENGTHS),
    ("s3", "ENSG01.1", 20, "intron", 1, "HepG2", "A", LENGTHS),
    ("s4", "ENSG01.1", 60, "intron", 0, "HepG2", "A", LENGTHS),
    ("s5", "ENSG02.1", 5, "CDS", 1, "HepG2", "C", LENGTHS),
    ("s6", "ENSG02.1", 30, "CDS", 0, "HepG2", "C", LENGTHS),
    ("s7", "ENSG03.1", 7, "intron", 1, "K562", "G", LENGTHS),
    ("s8", "ENSG03.1", 50, "intron", 0, "K562", "G", LENGTHS),
    ("s9", "ENSG03.1", 80, "intron", 1, "K562", "G", (5,)),  # not prepared at 9 nt
]
SHIFTED = {("s7", 9): 2}  # clip_index of a window shifted at a gene end
N_BASES = {("s8", 9): 3}  # an assembly gap at the start of one window


def prepared_rows(rbp: str, length: int) -> pd.DataFrame:
    """The prepared set of one RBP and length."""
    radius, rng, rows = (length - 1) // 2, np.random.default_rng(length), []
    for site, gene, pos, region, label, cell_line, base, lengths in SITES:
        if length not in lengths:
            continue
        clip = SHIFTED.get((site, length), radius)
        seq = list(rng.choice(list("ACGT"), size=length))
        seq[clip] = base
        for k in range(N_BASES.get((site, length), 0)):
            seq[k] = "N"
        rows.append(
            {
                "gene_id": gene,
                "pos_col": pos,
                "chrom_col": "chr1",
                "start_col": 1000 + pos,
                "end_col": 1001 + pos,
                "strand_col": "+",
                "region_col": region,
                "RBP": rbp,
                "is_crosslinked": bool(label),
                "seq": "".join(seq),
                "clip_index": clip,
                "window": radius,
                "length": length,
                "label": label,
                "cell_line": cell_line,
                "replicate": 1,
                "split": "test",
                "site_id": f"{rbp}-{site}",
                "seq_id": f"{rbp}-{site}_L{length}",
            }
        )
    return pd.DataFrame(rows)


def scores_for(prepared: pd.DataFrame, seed: int) -> np.ndarray:
    """Probabilities strictly inside (0, 1)."""
    return np.random.default_rng(seed).uniform(0.05, 0.95, len(prepared)).astype(np.float32)


def write_checkpoint(folder: Path, name: str, split: str, fold: int, epoch: int) -> Path:
    """A frozen-style checkpoint file with metrics.csv and arguments.txt beside it."""
    folder.mkdir(parents=True, exist_ok=True)
    weights = folder / name
    weights.write_bytes(f"weights {name} {split} {fold}".encode())
    pd.DataFrame(
        {
            "epoch": [epoch, epoch],
            "phase": ["train", "validation"],
            "loss": [0.4, 0.5],
            "accuracy": [0.8, 0.7],
            "f1": [0.8, 0.7],
            "mcc": [0.6, 0.45],
        }
    ).to_csv(folder / "metrics.csv", index=False)
    (folder / "arguments.txt").write_text(f"split={split}\nfold={fold}\nlr=1e-05\n")
    return weights


def build(root: Path, rbps: tuple[str, ...] = ("RBPA", "RBPB")) -> None:
    """Prepared sets, both arms' outputs, checkpoints, a GTF and the folds folder."""
    adapter = root / "pre_ckpt" / "coral-epoch-9"
    adapter.mkdir(parents=True)
    (adapter / "adapter_model.safetensors").write_bytes(b"lora weights")
    reference = root / "ref_ckpt" / "coral-epoch-9"
    reference.mkdir(parents=True)
    (reference / "adapter_model.safetensors").write_bytes(b"lora weights")
    frozen = write_checkpoint(
        root / "fro_ckpt" / "split_x" / "fold_7", "epoch-2.pt", "split_x", 7, 2
    )
    for k, rbp in enumerate(rbps):
        for length in LENGTHS:
            prepared = prepared_rows(rbp, length)
            path = root / "sequences" / f"L{length}" / rbp / "test.parquet"
            path.parent.mkdir(parents=True)
            prepared.to_parquet(path, index=False)
            p = scores_for(prepared, 10 * k + length)
            run = prepared.drop(columns=["pos_col", "is_crosslinked"]).assign(
                interaction_probability=p, prediction=(p >= 0.5).astype(np.int8)
            )
            run = run.sample(frac=1.0, random_state=length)  # another row order
            folder = root / f"pre_l{length}" / rbp
            folder.mkdir(parents=True)
            half = len(run) // 2
            run.iloc[:half].to_parquet(folder / "part-000000.parquet", index=False)
            run.iloc[half:].to_parquet(folder / "part-000001.parquet", index=False)
            (folder / "metadata.json").write_text(
                json.dumps(
                    {"rbp": rbp, "source_parquet": str(path), "weights": str(adapter), "ids": [1]}
                )
            )
            if length == 9:
                margin = np.log(p / (1 - p)).astype(np.float32)
                out = prepared.assign(
                    fro_margin=margin,
                    fro_probability=p,
                    fro_prediction=(margin >= 0).astype(np.int8),
                )
                folder = root / "fro" / rbp
                folder.mkdir(parents=True)
                out.to_parquet(folder / "scores.parquet", index=False)
                (folder / "scores.metadata.json").write_text(
                    json.dumps(
                        {"source_parquet": str(path), "weights": str(frozen), "rows": len(out)}
                    )
                )
    with gzip.open(root / "genes.gtf.gz", "wt") as handle:
        for gene, name in (("ENSG01.1", "GENEONE"), ("ENSG02.1", "GENETWO")):
            handle.write(
                f'chr1\tHAVANA\tgene\t1\t100\t.\t+\t.\tgene_id "{gene}"; gene_type '
                f'"protein_coding"; gene_name "{name}"; level 2;\n'
            )
            handle.write(
                f'chr1\tHAVANA\ttranscript\t1\t100\t.\t+\t.\tgene_id "{gene}"; '
                f'transcript_id "T{gene}"; gene_name "{name}";\n'
            )


def make_cfg(root: Path, **unify: object) -> DictConfig:
    """A failure_analysis config pointing at the synthetic data under ``root``."""
    training = {"files": ["train.csv"], "epoch_selection": "best validation MCC"}
    cfg = OmegaConf.create(
        {
            "data": {"split": "test", "length": 5},
            "paths": {
                "rbp_sequences_dir": f"{root}/sequences/L${{data.length}}",
                "failure_analysis_dir": f"{root}/out",
                "gencode_gtf": str(root / "genes.gtf.gz"),
                "models": {"coral": {"datasets": str(root / "datasets")}},
            },
            "unify": {
                "step": "all",
                "rbp_index": None,
                "workers": 1,
                "overwrite": False,
                "lengths": list(LENGTHS),
                "subsets": {"frozen": ["fro_l9"], "both_l9": ["pre_l9", "fro_l9"], "every": None},
                "arms": {
                    "pre": {
                        "label": "pretrained",
                        "encoder": "E1",
                        "tuning": "lora",
                        "training": {
                            "split": "redundant",
                            "fold": 1,
                            "files": ["train.csv", "val.csv"],
                            "epoch_selection": "last",
                        },
                        "lengths": [5, 9],
                        "dir": f"{root}/pre_l{{length}}",
                        "files": "{rbp}/part-*.parquet",
                        "run_metadata": "{rbp}/metadata.json",
                        "probability": "interaction_probability",
                        "margin": None,
                        "prediction": "prediction",
                        "reference_checkpoint": str(root / "ref_ckpt" / "coral-epoch-9"),
                    },
                    "fro": {
                        "label": "frozen",
                        "encoder": "E2",
                        "tuning": "frozen",
                        "training": {"split": "split_x", "fold": 7, **training},
                        "lengths": [9],
                        "dir": f"{root}/fro",
                        "files": "{rbp}/scores.parquet",
                        "run_metadata": "{rbp}/scores.metadata.json",
                        "probability": "fro_probability",
                        "margin": "fro_margin",
                        "prediction": "fro_prediction",
                    },
                },
            },
        }
    )
    for key, value in unify.items():
        OmegaConf.update(cfg, f"unify.{key}", value, merge=False)
    return cfg


@pytest.fixture
def root(tmp_path: Path) -> Path:
    build(tmp_path)
    return tmp_path


def rewrite_frozen(root: Path, rbp: str, change) -> None:
    """Apply ``change`` (a function of the scores DataFrame) to an RBP's frozen run."""
    path = root / "fro" / rbp / "scores.parquet"
    change(pd.read_parquet(path)).to_parquet(path, index=False)


def test_runs_and_subsets_follow_the_config(root: Path) -> None:
    cfg = make_cfg(root)
    assert [r.id for r in u.runs(cfg)] == ["pre_l5", "pre_l9", "fro_l9"]
    assert u.subsets(cfg)["every"] == ["pre_l5", "pre_l9", "fro_l9"]
    with pytest.raises(ValueError, match="unknown runs"):
        u.subsets(make_cfg(root, subsets={"bad": ["fro_l5"]}))
    with pytest.raises(ValueError, match="not in unify.lengths"):
        u.runs(make_cfg(root, lengths=[5]))
    assert u.rbp_names(cfg) == ["RBPA", "RBPB"]


def test_scores_are_joined_by_site_id_not_row_order(root: Path) -> None:
    cfg = make_cfg(root)
    folder = u.unify_rbp(cfg, "RBPA")
    predictions = pd.read_parquet(folder / "predictions.parquet")
    for length in LENGTHS:
        written = pd.concat(
            pd.read_parquet(p) for p in sorted((root / f"pre_l{length}" / "RBPA").glob("part-*"))
        ).set_index("site_id")["interaction_probability"]
        got = predictions[predictions["run"] == f"pre_l{length}"].set_index("site_id")
        assert len(got) == len(written)
        assert np.array_equal(got["probability"], written.reindex(got.index).to_numpy())
    runs = json.loads((folder / "runs.json").read_text())
    assert runs["pre_l9"]["row_order_aligned"] is False  # rows were shuffled
    assert runs["fro_l9"]["row_order_aligned"] is True
    assert runs["fro_l9"]["source_matches_prepared"] and runs["fro_l9"]["rows_match_prepared"]


def test_a_margin_not_saved_is_the_logit_of_the_probability(root: Path) -> None:
    folder = u.unify_rbp(make_cfg(root), "RBPA")
    pre = pd.read_parquet(folder / "predictions.parquet").query("run == 'pre_l9'")
    p = pre["probability"].to_numpy(np.float64)
    assert np.allclose(pre["margin"], np.log(p / (1 - p)), atol=1e-6)
    x = np.array([-3.0, 0.0, 2.5])
    assert np.allclose(u.logit(1 / (1 + np.exp(-x))), x)
    assert json.loads((folder / "runs.json").read_text())["pre_l9"]["derived"] == ["margin"]


def test_each_problem_gets_its_status_and_leaves_the_subsets(root: Path) -> None:
    def change(scores: pd.DataFrame) -> pd.DataFrame:
        scores = scores[scores["site_id"] != "RBPA-s2"].copy()  # missing
        at = scores.set_index("site_id").index
        scores.loc[at == "RBPA-s3", ["label", "is_crosslinked"]] = [0, False]  # label ...
        scores.loc[at == "RBPA-s3", "seq"] = "TTTTTTTTT"  # ... wins over sequence
        scores.loc[at == "RBPA-s4", "seq"] = "CCCCCCCCC"
        scores.loc[at == "RBPA-s5", "region_col"] = "intron"
        scores.loc[at == "RBPA-s6", "fro_probability"] = np.nan
        extra = scores.iloc[[0]].assign(site_id="RBPA-s99")
        return pd.concat([scores, extra], ignore_index=True)

    rewrite_frozen(root, "RBPA", change)
    folder = u.unify_rbp(make_cfg(root), "RBPA")
    sites = pd.read_parquet(folder / "sites.parquet").set_index("site_id")
    status = sites["status_fro_l9"].astype(str).rename(lambda s: s.split("-")[1]).to_dict()
    assert status == {
        "s1": "valid",
        "s2": "missing",
        "s3": "label_mismatch",
        "s4": "sequence_mismatch",
        "s5": "metadata_mismatch",
        "s6": "nonfinite",
        "s7": "valid",
        "s8": "valid",
        "s9": "not_prepared",
    }
    assert (sites["status_pre_l5"] == "valid").all()
    assert sites["in_frozen"].to_dict() == {
        s: status[s.split("-")[1]] == "valid" for s in sites.index
    }
    coverage = pd.read_csv(folder / "coverage.csv").query("run == 'fro_l9'").set_index("cell_line")
    assert coverage.loc["HepG2", ["valid", "missing", "nonfinite", "extra"]].tolist() == [
        1,
        1,
        1,
        1,
    ]
    assert coverage.loc["K562", ["valid", "not_prepared"]].tolist() == [2, 1]
    predictions = pd.read_parquet(folder / "predictions.parquet").query("run == 'fro_l9'")
    assert "RBPA-s99" not in set(predictions["site_id"])  # scored but not prepared
    assert predictions.set_index("site_id")["valid"].sum() == 3


def test_a_site_id_twice_in_a_run_stops(root: Path) -> None:
    rewrite_frozen(root, "RBPA", lambda s: pd.concat([s, s.iloc[[0]]], ignore_index=True))
    with pytest.raises(u.UnifyError, match="twice"):
        u.unify_rbp(make_cfg(root), "RBPA")


def test_a_run_without_files_stops(root: Path) -> None:
    (root / "fro" / "RBPA" / "scores.parquet").unlink()
    with pytest.raises(u.UnifyError, match="no files"):
        u.unify_rbp(make_cfg(root), "RBPA")


def test_prepared_sets_must_agree_across_lengths(root: Path) -> None:
    path = root / "sequences" / "L9" / "RBPA" / "test.parquet"
    table = pd.read_parquet(path)
    table.loc[table["site_id"] == "RBPA-s5", "region_col"] = "intron"
    table.to_parquet(path, index=False)
    with pytest.raises(u.UnifyError, match="differ between lengths"):
        u.unify_rbp(make_cfg(root), "RBPA")


def test_match_cells_and_windows(root: Path) -> None:
    folder = u.unify_rbp(make_cfg(root), "RBPA")
    sites = pd.read_parquet(folder / "sites.parquet").set_index("site_id")
    assert sites.loc["RBPA-s1", "match_cell"] == "HepG2|RBPA|1|ENSG01.1|intron|A"
    size = sites["match_cell_size"].rename(lambda s: s.split("-")[1]).to_dict()
    assert size == {"s1": 4, "s2": 4, "s3": 4, "s4": 4, "s5": 2, "s6": 2, "s7": 3, "s8": 3, "s9": 3}
    pairs = sites.index[sites["unambiguous_pair"]].str.split("-").str[1].tolist()
    assert sorted(pairs) == ["s5", "s6"]  # the K562 cell has two positives and one negative
    assert not sites.loc["RBPA-s7", "match_cell_balanced"]
    windows = pd.read_parquet(folder / "windows.parquet").set_index(["site_id", "length"])
    assert windows.loc[("RBPA-s7", 9), "shifted"] and not windows.loc[("RBPA-s7", 5), "shifted"]
    assert len(windows) == 9 + 8
    assert windows.loc[("RBPA-s8", 9), "n_bases"] == 3 and windows["n_bases"].sum() == 3


def test_a_finished_rbp_is_skipped_until_its_inputs_change(root: Path) -> None:
    cfg = make_cfg(root)
    marker = u.unify_rbp(cfg, "RBPA") / "complete.json"
    first = marker.stat().st_mtime_ns
    OmegaConf.update(cfg, "unify.arms.fro.label", "renamed")  # describes the arm only
    u.unify_rbp(cfg, "RBPA")
    assert marker.stat().st_mtime_ns == first
    run_file = root / "fro" / "RBPA" / "scores.parquet"
    os.utime(run_file, ns=(run_file.stat().st_atime_ns, run_file.stat().st_mtime_ns + 10**9))
    u.unify_rbp(cfg, "RBPA")
    assert marker.stat().st_mtime_ns != first
    second = marker.stat().st_mtime_ns
    u.unify_rbp(cfg, "RBPA", overwrite=True)
    assert marker.stat().st_mtime_ns != second


def test_combine_writes_the_tables_manifest_and_checks(root: Path) -> None:
    cfg = make_cfg(root)
    out = u.unify(cfg)
    for name in ("sites.parquet", "windows.parquet", "predictions.parquet", "runs.csv",
                 "coverage.csv", "checks.csv", "subsets.csv", "exclusions.csv", "report.md",
                 "metadata.json"):  # fmt: skip
        assert (out / name).exists(), name
    sites = pd.read_parquet(out / "sites.parquet")
    assert len(sites) == 18 and sites["site_id"].is_unique
    assert sites.set_index("gene_id")["gene_name"].dropna().to_dict() == {
        "ENSG01.1": "GENEONE",
        "ENSG02.1": "GENETWO",
    }
    manifest = pd.read_csv(out / "runs.csv").set_index("run")
    assert manifest.loc["fro_l9", "epoch"] == 2
    assert manifest.loc["fro_l9", "val_mcc"] == pytest.approx(0.45)
    assert manifest.loc["fro_l9", "training_recorded"] == "arguments.txt agrees"
    assert manifest.loc["pre_l5", "training_recorded"] == "not recorded"
    assert bool(manifest.loc["pre_l5", "matches_reference_checkpoint"])
    assert (
        bool(manifest.loc["pre_l5", "margin_derived"])
        and not manifest.loc["fro_l9", "margin_derived"]
    )
    assert manifest.loc["fro_l9", "training_files"].endswith("datasets/split_x/fold_7/train.csv")
    assert manifest.loc["pre_l9", "valid"] == 16 and manifest.loc["fro_l9", "not_prepared"] == 2
    checks = pd.read_csv(out / "checks.csv").set_index("check")
    assert checks.loc["site_id unique over all RBPs", "passed"]
    assert not checks.loc["gene ids found in GENCODE", "passed"]  # ENSG03.1 is not in the GTF
    assert not checks.loc["match cells balanced (positives = negatives)", "passed"]
    sizes = pd.read_csv(out / "subsets.csv")
    every = sizes[sizes["subset"] == "every"]
    assert every["sites"].sum() == 18 and every["in_subset"].sum() == 16  # s9 is not at 9 nt
    exclusions = pd.read_csv(out / "exclusions.csv")
    assert exclusions.query("subset == 'every'")[["run", "status", "sites"]].values.tolist() == [
        ["pre_l9", "not_prepared", 2],
        ["fro_l9", "not_prepared", 2],
    ]
    assert checks.loc["windows of 9 nt with N, of them >= 10 % N (information)", "value"] == "2, 2"
    assert checks.loc["windows of 5 nt with N, of them >= 10 % N (information)", "value"] == "0, 0"
    report = (out / "report.md").read_text()
    assert "## Integrity" in report
    assert "| 3-4 | 4 |" in report  # cells by size, binned: two cells of 3 and two of 4 sites
    assert "| pre_l9 | not_prepared | 2 | nan | nan |" in report


def test_n_content_and_invalid_windows() -> None:
    windows = pd.DataFrame(
        {
            "site_id": ["a", "b", "c", "a", "b", "c"],
            "length": [10, 10, 10, 20, 20, 20],
            "n_bases": [0, 2, 6, 0, 12, 0],
        }
    )
    counts = u.n_content(windows).set_index("length")
    assert counts.loc[10].tolist() == [3, 2, 2, 1] and counts.loc[20].tolist() == [3, 1, 1, 1]
    sites = pd.DataFrame(
        {
            "site_id": ["a", "b", "c", "d"],
            "status_x_l20": ["valid", "missing", "missing", "not_prepared"],
            "status_x_l10": ["valid"] * 4,
        }
    )
    table = u.invalid_windows(sites, windows, [u.Run("x", 10), u.Run("x", 20)])
    expected = pd.DataFrame(
        {
            "run": ["x_l20", "x_l20"],
            "status": ["missing", "not_prepared"],
            "sites": [2, 1],
            "with_n": [1.0, np.nan],  # no window of 20 nt for d
            "median_n_share": [0.3, np.nan],  # b: 12/20 N, c: 0/20 N
        }
    )
    pd.testing.assert_frame_equal(table, expected, check_dtype=False)


def test_load_predictions_long_wide_and_by_subset(root: Path) -> None:
    rewrite_frozen(root, "RBPB", lambda s: s.assign(fro_probability=np.nan))  # all nonfinite
    cfg = make_cfg(root)
    u.unify(cfg)
    long = u.load_predictions(cfg)
    assert set(long["run"]) == {"pre_l5", "pre_l9", "fro_l9"}
    assert not long.query("run == 'fro_l9'")["site_id"].str.startswith("RBPB").any()
    wide = u.load_predictions(cfg, wide="margin", valid_only=False)
    assert list(wide.columns) == ["fro_l9", "pre_l5", "pre_l9"] and len(wide) == 18
    row = long.query("run == 'pre_l9' and site_id == 'RBPA-s1'")["margin"].iloc[0]
    assert wide.loc["RBPA-s1", "pre_l9"] == row
    both = u.load_predictions(cfg, subset="both_l9")
    assert set(both["site_id"]) == {f"RBPA-s{i}" for i in range(1, 9)}
    assert len(u.load_sites(cfg, columns=["label"], subset="frozen")) == 8


def test_combine_stops_on_unfinished_or_inconsistent_rbps(root: Path) -> None:
    cfg = make_cfg(root, step="rbps", rbp_index=0)
    u.unify(cfg)  # RBPA only
    with pytest.raises(u.UnifyError, match="1 unfinished RBPs"):
        u.combine(cfg)
    other = write_checkpoint(
        root / "fro_ckpt2" / "split_x" / "fold_7", "epoch-5.pt", "split_x", 7, 5
    )
    meta = root / "fro" / "RBPB" / "scores.metadata.json"
    meta.write_text(json.dumps({**json.loads(meta.read_text()), "weights": str(other)}))
    u.unify(make_cfg(root, step="rbps", rbp_index=1))
    with pytest.raises(u.UnifyError, match="different settings"):
        u.combine(cfg)


def test_combine_stops_when_arguments_contradict_the_training_set(root: Path) -> None:
    (root / "fro_ckpt" / "split_x" / "fold_7" / "arguments.txt").write_text(
        "split=split_x\nfold=8\n"
    )
    with pytest.raises(u.UnifyError, match="arguments.txt says split split_x, fold 8"):
        u.unify(make_cfg(root))


def test_unify_checks_its_step_and_index(root: Path) -> None:
    with pytest.raises(ValueError, match="unify.step"):
        u.unify(make_cfg(root, step="everything"))
    with pytest.raises(ValueError, match="needs unify.step=rbps"):
        u.unify(make_cfg(root, rbp_index=0))
    with pytest.raises(IndexError, match="2 RBPs"):
        u.unify(make_cfg(root, step="rbps", rbp_index=2))


def test_workers_give_the_same_result(root: Path) -> None:
    serial = u.unify(make_cfg(root))
    expected = pd.read_parquet(serial / "predictions.parquet")
    cfg = make_cfg(root, workers=2, overwrite=True)
    parallel = u.unify(cfg)
    pd.testing.assert_frame_equal(pd.read_parquet(parallel / "predictions.parquet"), expected)


def test_gene_annotation_reads_gene_lines_only(root: Path) -> None:
    genes = u.gene_annotation(root / "genes.gtf.gz")
    assert genes.to_dict("records") == [
        {"gene_id": "ENSG01.1", "gene_name": "GENEONE", "gene_type": "protein_coding"},
        {"gene_id": "ENSG02.1", "gene_name": "GENETWO", "gene_type": "protein_coding"},
    ]
