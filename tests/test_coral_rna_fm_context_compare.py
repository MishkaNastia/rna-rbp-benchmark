"""Comparison of the RNA-FM context experiment (``src/coral_pipeline/rna_fm_context_compare.py``).

Runs without PyTorch, on synthetic scores and files.
"""

from __future__ import annotations

import json
import logging
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import stats
from sklearn.metrics import roc_auc_score

from src.config import load_config
from src.coral_pipeline import rna_fm_context_compare as compare
from tests.helpers import DATA_OVERRIDES, write_split_file


def test_weighted_auroc_is_sklearn_auroc_on_repeated_sites() -> None:
    rng = np.random.default_rng(0)
    scores = rng.integers(0, 6, 40).astype(float)  # many ties
    labels = rng.integers(0, 2, 40)
    assert compare.weighted_auroc(scores, labels, np.ones(40)) == pytest.approx(
        roc_auc_score(labels, scores)
    )
    weights = rng.integers(0, 4, (3, 40))
    expected = [roc_auc_score(np.repeat(labels, w), np.repeat(scores, w)) for w in weights]
    np.testing.assert_allclose(compare.weighted_auroc(scores, labels, weights), expected)


def test_within_gene_auroc_counts_only_pairs_inside_a_gene() -> None:
    rng = np.random.default_rng(1)
    genes, scores, labels = rng.integers(0, 5, 60), rng.integers(0, 4, 60), rng.integers(0, 2, 60)
    right, pairs = compare.within_gene_terms(scores.astype(float), labels, genes, 5)
    for gene in range(5):
        positive = scores[(genes == gene) & (labels == 1)]
        negative = scores[(genes == gene) & (labels == 0)]
        wins = sum((p > n) + 0.5 * (p == n) for p in positive for n in negative)
        assert (right[gene], pairs[gene]) == (pytest.approx(wins), len(positive) * len(negative))


def synthetic_sites(rng: np.random.Generator, sites: int = 300) -> pd.DataFrame:
    labels = np.tile([0, 1], sites // 2)
    return pd.DataFrame(
        {
            "site_id": [f"s{i}" for i in range(sites)],
            "gene_id": [f"g{i // 10}" for i in range(sites)],
            "label": labels,
            "good": labels + rng.normal(0, 1, sites),  # separates the labels
            "noise": rng.normal(0, 1, sites),
        }
    )


def test_compare_sites_scores_differences_correlations_and_margin_changes() -> None:
    sites = synthetic_sites(np.random.default_rng(2))
    run = [sites, ["good", "noise"], [("good", "noise")], 200, 0.95]
    tables, boot = compare.compare_sites(*run, np.random.default_rng(3), {"good", "noise"})
    again, _ = compare.compare_sites(*run, np.random.default_rng(3), {"good", "noise"})
    assert tables == again  # the seed fixes the resamples

    metrics = pd.DataFrame(tables["metrics"]).set_index("source")
    assert metrics.loc["good", "auroc"] == pytest.approx(
        roc_auc_score(sites["label"], sites["good"])
    )
    assert (
        metrics.loc["good", "genes"] == 30 and metrics.loc["good", "genes_with_both_labels"] == 30
    )
    # 30 genes of 5 positives and 5 negatives: each holds 1/30 of the within-gene pairs
    assert metrics.loc["good", "within_gene_top_share"] == pytest.approx(1 / 30)
    assert metrics.loc["good", "within_gene_effective_genes"] == pytest.approx(30)
    difference = pd.DataFrame(tables["differences"]).set_index("metric").loc["auroc"]
    assert difference["difference"] == pytest.approx(difference["a"] - difference["b"])
    assert 0 < difference["ci_low"] < difference["difference"] < difference["ci_high"]
    assert boot["good - noise", "auroc"].shape == (200,)

    correlations = pd.DataFrame(tables["correlations"]).set_index("labels")
    positive = sites[sites["label"] == 1]
    spearman = stats.spearmanr(positive["good"], positive["noise"]).statistic
    assert correlations.loc["positive", "spearman"] == pytest.approx(spearman)
    changes = pd.DataFrame(tables["margin_changes"]).set_index("labels")
    delta = positive["good"] - positive["noise"]
    assert changes.loc["positive", "mean"] == pytest.approx(delta.mean())
    right_good, right_noise = positive["good"] >= 0, positive["noise"] >= 0
    assert changes.loc["positive", "share_only_a_right"] == pytest.approx(
        (right_good & ~right_noise).mean()
    )

    # without margins, no Pearson correlation and no margin changes
    tables, _ = compare.compare_sites(*run, np.random.default_rng(3), {"good"})
    assert not tables["margin_changes"] and np.isnan(tables["correlations"][0]["pearson"])


def test_a_single_positive_gives_nan_correlations_not_an_error() -> None:
    sites = synthetic_sites(np.random.default_rng(4), sites=20)
    sites = sites[(sites["label"] == 0) | (sites["site_id"] == "s1")]  # one positive left
    run = [sites, ["good", "noise"], [("good", "noise")], 50, 0.95]
    tables, _ = compare.compare_sites(*run, np.random.default_rng(3), {"good", "noise"})
    correlations = pd.DataFrame(tables["correlations"]).set_index("labels")
    assert correlations.loc["positive", ["spearman", "pearson"]].isna().all()
    assert correlations.loc["negative", ["spearman", "pearson"]].notna().all()


def test_summarize_counts_each_rbp_once() -> None:
    units = [("HepG2", "A", 1.0, 0.6), ("K562", "A", 1.0, 0.8), ("HepG2", "B", 3.0, 0.5)]
    keys = [
        {"cell_line": c, "rbp": r, "replicate": 1, "protein_in_fold": "no", "subset": s}
        for c, r, _, _ in units
        for s in compare.SUBSETS
    ]
    values = [(d, v) for _, _, d, v in units for _ in compare.SUBSETS]
    metrics = pd.DataFrame(
        [
            k | {"source": "x", "auroc": v, "auprc": v, "within_gene_auroc": v}
            for k, (_, v) in zip(keys, values)
        ]
    )
    differences = pd.DataFrame(
        [
            k | {"pair": "x - y", "metric": "auroc", "difference": d, "ci_low": d, "ci_high": d}
            for k, (d, _) in zip(keys, values)
        ]
    )
    boot = {
        (k["cell_line"], k["rbp"], 1, k["subset"], "x - y", "auroc"): np.full(1000, d)
        for k, (d, _) in zip(keys, values)
    }
    summary = compare.summarize(metrics, differences, boot, 0.95, "cell_line")

    row = summary.query("cell_line == 'all' and subset == 'all' and kind == 'difference'").iloc[0]
    assert (row["units"], row["rbps"], row["mean"]) == (3, 2, 2.0)  # A once: (1 + 3) / 2
    assert (row["fixed_rbps_ci_low"], row["fixed_rbps_ci_high"]) == (2.0, 2.0)
    half = stats.t.ppf(0.975, 1) * pd.Series([1.0, 3.0]).sem()  # t interval over the 2 RBPs
    assert [row["ci_low"], row["ci_high"]] == pytest.approx([2.0 - half, 2.0 + half])
    assert row["wilcoxon_p"] == pytest.approx(stats.wilcoxon([1.0, 3.0]).pvalue)
    source = summary.query(
        "cell_line == 'all' and subset == 'all' and kind == 'source' and metric == 'auroc'"
    ).iloc[0]
    half = stats.t.ppf(0.975, 1) * pd.Series([0.7, 0.5]).sem()  # A averaged over cell lines
    assert source[["mean", "ci_low", "ci_high"]].tolist() == pytest.approx(
        [0.6, 0.6 - half, 0.6 + half]
    )
    hepg2 = summary.query("cell_line == 'HepG2' and subset == 'all' and kind == 'difference'")
    assert hepg2[["units", "rbps"]].iloc[0].tolist() == [2, 2]
    k562 = summary.query("cell_line == 'K562' and subset == 'all' and kind == 'difference'")
    assert k562[["ci_low", "ci_high"]].isna().all(axis=None)  # one RBP: no interval over RBPs
    assert k562[["fixed_rbps_ci_low", "fixed_rbps_ci_high"]].iloc[0].tolist() == [1.0, 1.0]


def write_outputs(
    root: Path, cell_line: str, rbp: str, rng: np.random.Generator, settings: dict
) -> pd.DataFrame:
    """Prediction folder of one source file (both arms); returns its sites."""
    sites = synthetic_sites(rng, 40).drop(columns=["good", "noise"])
    sites["site_id"] = f"{cell_line}-{rbp}-" + sites["site_id"]
    sites["clip_index"] = np.where(np.arange(40) < 4, 1, 3)  # four windows shifted at a gene end
    sites["slice_start"] = sites["clip_index"] - 1
    sites["seq"] = ["".join(rng.choice(list("ACGT"), 7)) for _ in range(40)]
    sites["margin"] = sites["label"] + rng.normal(0, 1, 40)
    sites["whole_window_margin"] = sites["margin"] + rng.normal(0, 0.1, 40)
    folder = root / "predictions/coral_rna_fm/eclip_context_l7_train" / cell_line / rbp / "rep1"
    for arm in ("context", "window"):
        (folder / arm).mkdir(parents=True)
        table = sites if arm == "context" else sites.assign(margin=rng.normal(0, 1, 40))
        table.to_parquet(folder / arm / "part-000000.parquet")
    metadata = {
        "cell_line": cell_line,
        "rbp": rbp,
        "replicate": 1,
        "settings": settings | {"source": f"{cell_line}/{rbp}", "sites": 40},
    }
    (folder / "metadata.json").write_text(json.dumps(metadata))
    (folder / "complete.json").write_text("{}")
    return sites.assign(cell_line=cell_line, rbp=rbp)


def write_inputs(root: Path, rbp: str, sites: pd.DataFrame, rng: np.random.Generator) -> None:
    """Prepared windows and slices of one RBP (all its cell lines, rep1 and one rep2 site)
    and a reference run."""
    slices = [s[a : a + 3] for s, a in zip(sites["seq"], sites["slice_start"])]
    for length, sequences in ((7, sites["seq"]), (3, slices)):
        path = root / f"sequences/L{length}/{rbp}/train.parquet"
        path.parent.mkdir(parents=True)
        table = pd.DataFrame(
            {"site_id": sites["site_id"], "seq": sequences, "cell_line": sites["cell_line"]}
        ).assign(replicate=1)
        rep2 = table.iloc[[0]].assign(site_id="rep2-site", replicate=2)  # not a scored file
        pd.concat([table, rep2]).to_parquet(path)
    reference = root / "reference" / rbp / "part-000000.parquet"
    reference.parent.mkdir(parents=True)
    scores = sites[["site_id", "label", "cell_line"]].assign(
        interaction_probability=rng.random(len(sites))
    )
    scores.iloc[1:].to_parquet(reference)  # the reference lacks the first site


def test_compare_context_checks_the_sites_and_writes_tables_and_figures(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    rng = np.random.default_rng(4)
    units = (("HepG2", "AUH"), ("HepG2", "QKI"), ("K562", "QKI"))
    for cell_line, rbp in units:
        write_split_file(tmp_path / "clip_processed", f"eCLIP_{cell_line}", rbp, 1, "train")
    (tmp_path / "rbp.fasta").write_text(
        ">AUH|gene=AUH|uniprot=Q13825\nMAAV\n>QKI|gene=QKI|uniprot=Q96PU8\nMVGE\n"
    )
    (tmp_path / "fold").mkdir()
    for split, protein in (("train", "Q13825"), ("val", "P00000")):
        row = {
            "RNA_id": "r",
            "Protein_id": protein,
            "labels": 1,
            "RNA_seqs": "ACGU",
            "Prot_seqs": "MKK",
        }
        pd.DataFrame([row]).to_csv(tmp_path / "fold" / f"{split}.csv", index=False)
    overrides = [
        f"paths.root={tmp_path}",
        *DATA_OVERRIDES,
        "data.cell_lines=[HepG2,K562]",
        "data.length=7",
        "context.slice_length=3",
        f"paths.rbp_fasta={tmp_path}/rbp.fasta",
        f"fold.dir={tmp_path}/fold",
        "compare.bootstrap=40",
    ]
    reference = f"compare.references.dnabert2_l201.dir={tmp_path}/reference"
    cfg = load_config("coral_rna_fm_context", [*overrides, reference])
    for name in ("dnabert2_l1001", "rna_fm_l1001_misaac"):
        Path(cfg.compare.references[name].dir).mkdir(parents=True)  # without these RBPs
    settings = {
        "length": 7,
        "slice_length": 3,
        "autocast": None,
        "profile_dtype": "float16",
        "rna_fm": cfg.model.rna_fm,
        "rna_fm_revision": cfg.model.rna_fm_revision,
        "checkpoint_sha256": "abc",
        "protein_encoder": cfg.model.protein_encoder,
        "rows_per_shard": 1024,
        "checkpoint": "/a/epoch-4.pt",
        "coral_commit": "c1",
        "versions": {"torch": "2", "transformers": "5"},
    }
    # K562: the same weights copied elsewhere, the versions in another order, no commit recorded
    k562 = {name: value for name, value in settings.items() if name != "coral_commit"} | {
        "checkpoint": "/b/epoch-4.pt",
        "versions": {"transformers": "5", "torch": "2"},
    }
    sites = pd.concat(
        [
            write_outputs(tmp_path, *unit, rng, k562 if unit[0] == "K562" else settings)
            for unit in units
        ]
    )
    for rbp, group in sites.groupby("rbp"):
        write_inputs(tmp_path, rbp, group, rng)

    with caplog.at_level(logging.WARNING, logger=compare.__name__):
        out = compare.compare_context(cfg)
    assert "QKI: no scores in the reference dnabert2_l1001" in caplog.text
    assert out == tmp_path / "results/coral_rna_fm/eclip_context_l7_train/HepG2_K562"
    coverage = pd.read_csv(out / "coverage.csv").set_index(["cell_line", "rbp"])
    assert coverage.loc[
        ("HepG2", "AUH"), ["sites", "shifted", "slices_equal_prepared", "common_sites"]
    ].tolist() == [40, 4, 40, 39]
    assert coverage.loc[("K562", "QKI"), "common_sites"] == 40  # its sites are all in the reference
    assert (
        coverage["same_sites_as_prepared"].all()
        and (coverage["windows_equal_prepared"] == 40).all()
    )
    assert (
        coverage.loc[("HepG2", "AUH"), "protein_in_fold"] == "train"
        and coverage.loc[("K562", "QKI"), "protein_in_fold"] == "no"
    )
    assert (coverage["dnabert2_l1001_sites"] == 0).all()  # a reference without the RBP is left out
    metrics = pd.read_csv(out / "metrics.csv")
    assert set(metrics["source"]) == {"context", "window", "whole_window", "dnabert2_l201"}
    scored = metrics.query("subset == 'all'")
    assert (scored["sites"] == scored["cell_line"].map({"HepG2": 39, "K562": 40})).all()
    assert (metrics.query("subset == 'centred'")["sites"] < scored["sites"].max()).all()
    summary = pd.read_csv(out / "summary.csv")
    main = summary.query(
        "cell_line == 'all' and subset == 'all' and name == 'context - window' and metric == 'auroc'"
    )
    assert main[["units", "rbps"]].iloc[0].tolist() == [3, 2]  # QKI, in both cell lines, once
    assert set(pd.read_csv(out / "summary_by_fold.csv")["protein_in_fold"]) == {
        "train",
        "no",
        "all",
    }
    metadata = json.loads((out / "metadata.json").read_text())
    assert metadata["missing"] == [] and len(metadata["figures"]) == 4
    shared = metadata["prediction_settings"]
    assert (shared["checkpoint_sha256"], shared["rows_per_shard"]) == ("abc", 1024)
    assert shared["versions"] == {"torch": "2", "transformers": "5"}
    assert metadata["prediction_settings_varying"] == {
        "checkpoint": ["/a/epoch-4.pt", "/b/epoch-4.pt"],
        "coral_commit": ["c1", None],
    }
    assert all((out / name).stat().st_size > 0 for name in metadata["figures"])

    # a rerun may replace the comparison of the same predictions (also over the metadata of an
    # older version, or with the folder spelt with a trailing slash), not of other ones
    earlier = json.loads((out / "metadata.json").read_text())
    old = {name: value for name, value in earlier.items() if name != "prediction_settings_varying"}
    old["prediction_settings"] = {k: v for k, v in shared.items() if k != "rows_per_shard"}
    for allowed in (old, earlier | {"predictions": earlier["predictions"] + "/"}):
        (out / "metadata.json").write_text(json.dumps(allowed))
        assert compare.compare_context(cfg) == out
    for refused in (
        earlier | {"predictions": f"{tmp_path}/elsewhere"},
        earlier | {"prediction_settings": shared | {"protein_encoder": "other"}},
    ):
        (out / "metadata.json").write_text(json.dumps(refused))
        with pytest.raises(ValueError, match="comparison of other predictions"):
            compare.compare_context(cfg)
    (out / "metadata.json").write_text(json.dumps(earlier))

    # refused: a slice length unlike the predictions, a missing reference folder, nothing scored
    for extra, error, match in (
        (["context.slice_length=5", reference], ValueError, "slice_length"),
        ([f"compare.references.dnabert2_l201.dir={tmp_path}/none"], FileNotFoundError, "l201"),
        ([f"paths.coral_rna_fm_context_dir={tmp_path}/none", reference], ValueError, "no scored"),
    ):
        with pytest.raises(error, match=match):
            compare.compare_context(load_config("coral_rna_fm_context", [*overrides, *extra]))
    # refused: folders that differ in a setting that decides the scores, or lack it
    path = tmp_path / "predictions/coral_rna_fm/eclip_context_l7_train/K562/QKI/rep1/metadata.json"
    original = path.read_text()
    result = ("length", "slice_length", "autocast", "profile_dtype", "checkpoint_sha256")
    result += ("rna_fm", "rna_fm_revision", "protein_encoder")
    for name, remove in [*((name, False) for name in result), ("checkpoint_sha256", True)]:
        changed = json.loads(original)
        if remove:
            del changed["settings"][name]
        else:
            changed["settings"][name] = "other"
        path.write_text(json.dumps(changed))
        with pytest.raises(ValueError, match=rf"differ in \['{name}'\]"):
            compare.compare_context(cfg)
    hepg2 = load_config("coral_rna_fm_context", [*overrides, reference, "data.cell_lines=[HepG2]"])
    assert compare.compare_context(hepg2).name == "HepG2"  # the K562 folder is not read
    path.write_text(original)
    # refused: writing over the comparison of other predictions; allowed in another folder
    predictions = tmp_path / "predictions/coral_rna_fm/eclip_context_l7_train"
    shutil.copytree(predictions, tmp_path / "variant")
    for metadata_path in (tmp_path / "variant").glob("*/*/rep1/metadata.json"):
        variant_metadata = json.loads(metadata_path.read_text())
        variant_metadata["settings"]["checkpoint_sha256"] = "xyz"
        metadata_path.write_text(json.dumps(variant_metadata))
    variant = [*overrides, reference, f"paths.coral_rna_fm_context_dir={tmp_path}/variant"]
    with pytest.raises(ValueError, match="comparison of other predictions"):
        compare.compare_context(load_config("coral_rna_fm_context", variant))
    elsewhere = f"paths.coral_rna_fm_context_results_dir={tmp_path}/variant_results"
    variant_out = compare.compare_context(
        load_config("coral_rna_fm_context", [*variant, elsewhere])
    )
    variant_metadata = json.loads((variant_out / "metadata.json").read_text())
    assert variant_metadata["prediction_settings"]["checkpoint_sha256"] == "xyz"
    # refused: a window, a slice or a site set unlike the prepared ones, then other labels
    for length, change, match in (
        (7, lambda t: t.assign(seq=["NNNNNNN", *t["seq"][1:]]), "'windows_equal_prepared': 39"),
        (3, lambda t: t.assign(seq=["NNN", *t["seq"][1:]]), "'slices_equal_prepared': 39"),
        (7, lambda t: pd.concat([t, t.iloc[[0]].assign(site_id="extra")]), "_prepared': False"),
    ):
        prepared = tmp_path / f"sequences/L{length}/AUH/train.parquet"
        table = pd.read_parquet(prepared)
        change(table).to_parquet(prepared)
        with pytest.raises(ValueError, match=match):
            compare.compare_context(cfg)
        table.to_parquet(prepared)
    labels = tmp_path / "reference/QKI/part-000000.parquet"
    pd.read_parquet(labels).assign(label=lambda t: 1 - t["label"]).to_parquet(labels)
    with pytest.raises(ValueError, match="labels of QKI"):
        compare.compare_context(cfg)
    # refused: two replicates of one cell line and RBP, which share their test genes
    write_split_file(tmp_path / "clip_processed", "eCLIP_HepG2", "QKI", 2, "train")
    with pytest.raises(ValueError, match="one replicate per cell line and RBP"):
        compare.compare_context(cfg)
