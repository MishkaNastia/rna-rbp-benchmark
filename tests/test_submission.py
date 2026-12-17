"""Offline checks for the public analysis and the optional per-site scorer."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "analysis"))
import tables
from rescore import point

from verify import verify


def test_archive(monkeypatch, tmp_path):
    monkeypatch.setattr(tables, "OUT", tmp_path)
    verify()
    assert tables.validation().selected_epoch.iloc[:4].tolist() == [3, 4, 4, 3]
    assert len(tables.context()) == 6
    assert {p.name for p in tmp_path.glob("*.csv")} >= {
        "03_transfer_paired.csv",
        "05_music_permutation.csv",
        "05_music_regions_summary.csv",
    }
    assert "05_music_metrics_summary.csv" in {p.name for p in tmp_path.glob("*.csv")}
    assert len(list(tmp_path.glob("*.csv"))) == 11


def test_music_metric_panel(monkeypatch, tmp_path):
    """The saved MuSIC panel agrees with the headline AUROC and with its own summary."""
    import music_metrics

    assert music_metrics.THRESHOLD == tables.MUSIC_THRESHOLD
    per = pd.read_csv(tables.INPUT / "05_music_metrics_per_rbp.csv")
    assert len(per) == 3 * 2 * 63
    # Every RBP's held-out panel is exactly 1:1, so accuracy is balanced accuracy.
    assert (per.n_positives * 2 == per.n_windows).all()
    np.testing.assert_allclose(per.accuracy, per.balanced_accuracy, atol=1e-12)
    assert (per.threshold == 0.5).all()
    head = pd.read_csv(tables.INPUT / "05_music_headline.csv").set_index(["model", "variant"])
    mine = per.groupby(["model", "variant"]).auroc.mean()
    np.testing.assert_allclose(mine, head.auroc[mine.index], atol=1e-6)
    monkeypatch.setattr(tables, "OUT", tmp_path)
    summary = tables.music_panel().set_index(["model", "variant"])
    saved = pd.read_csv(tables.INPUT / "05_music_metrics_summary.csv").set_index(
        ["model", "variant"]
    )
    np.testing.assert_allclose(summary[saved.columns], saved.loc[summary.index], atol=1e-12)


def test_reject_misaligned_panel():
    frame = pd.read_csv(tables.INPUT / "03_transfer_units.csv")
    with pytest.raises(ValueError):
        tables.matched(frame.iloc[1:])


def test_scoring():
    p = np.array([0.2, 0.1, 0.6, 0.4, 0.7, 0.9])
    y = np.array([0, 0, 0, 1, 1, 1])
    frame = pd.DataFrame(
        {"probability": p, "margin": np.log(p / (1 - p)), "prediction": (p >= 0.5).astype(int)}
    )
    values = point(y, frame)
    assert values["auroc"] == pytest.approx(8 / 9)
    assert values["balanced_accuracy"] == pytest.approx(2 / 3)


def test_figures(tmp_path, monkeypatch):
    import figures

    monkeypatch.setattr(figures, "OUT", tmp_path)
    for plot in figures.ALL:
        plot()
    pngs = {p.name for p in tmp_path.glob("*.png")}
    assert {
        "01_validation_mcc.png",
        "02_probing_auroc.png",
        "02_probing_schematic.png",
        "05_music_with_probes.png",
        "05_music_permutation_test.png",
        "04_context_auroc.png",
        "05_music_auroc.png",
    } <= pngs
    assert all((tmp_path / n).read_bytes().startswith(b"\x89PNG") for n in pngs)


def test_statistics(tmp_path, monkeypatch):
    import statistical_tests

    monkeypatch.setattr(statistical_tests, "OUT", tmp_path)
    tests = statistical_tests.main().set_index("comparison")
    rna_fm = tests.loc["RNA-FM - one-hot"]
    assert (rna_fm.n, rna_fm.n_positive) == (63, 62)
    assert rna_fm["mean"] == pytest.approx(0.035102, abs=1e-6)
    assert rna_fm.ci_low == pytest.approx(0.0297, abs=1e-4)
    # Holm is applied within each family, so adjusted p-values never fall below raw ones.
    assert (tests.holm_wilcoxon_p >= tests.wilcoxon_p - 1e-15).all()
    # The context tests must agree with the contrasts the experiment code wrote.
    contrasts = pd.read_csv(tables.INPUT / "04_context_contrasts.csv")
    contrasts = contrasts[contrasts.metric == "auroc"].set_index(["experiment", "name"])
    row = tests.loc["context - window"]
    reference = contrasts.loc[("RNA-FM", "context - window")]
    assert row["mean"] == pytest.approx(reference["mean"], abs=1e-12)
    assert row.wilcoxon_p == pytest.approx(reference.wilcoxon_p, rel=1e-5)
    assert {p.name for p in tmp_path.glob("*.csv")} == {
        "06_statistics_paired.csv",
        "06_statistics_associations.csv",
        "06_statistics_populations.csv",
        "06_statistics_heterogeneity.csv",
        "02_probing_delta_per_rbp.csv",
    }


def test_checkpoint_install(tmp_path, monkeypatch):
    import hashlib

    from scripts import download_weights as weights

    calls = []

    def curl(url, path):
        calls.append(url)
        path.write_bytes(b"checkpoint")

    monkeypatch.setattr(weights, "curl", curl)
    digest = hashlib.sha256(b"checkpoint").hexdigest()
    entry = {"name": "head", "dest": "head.pt", "source": {"type": "url", "url": "u"}}
    with pytest.raises(ValueError, match="SHA-256"):
        weights.install(entry | {"sha256": "0" * 64}, tmp_path, None)
    assert not (tmp_path / "head.pt").exists()
    for _ in range(2):
        weights.install(entry | {"sha256": digest}, tmp_path, None)
    assert len(calls) == 2  # the bad attempt and one valid download; the rerun is skipped


def test_manifest_is_complete():
    from scripts import download_weights as weights

    entries = weights.load()
    trained = [e for e in entries.values() if e["trained"]]
    assert len(trained) == 7
    for e in entries.values():
        assert e["source"]["type"] in {"url", "drive", "git", "hf_file", "hf_snapshot", "zenodo"}
        if e["source"]["type"] in {"url", "drive", "hf_file"}:
            assert len(e["sha256"]) == 64
        if "revision" in e["source"] and e["source"]["revision"] != "PENDING":
            assert len(e["source"]["revision"]) == 40


def test_saved_probe_roundtrip(tmp_path):
    import json
    import zipfile
    from scripts.probing import report

    folder = tmp_path / "results" / "TEST"
    for feature in report.FEATURES:
        dest = folder / feature
        dest.mkdir(parents=True)
        frame = pd.DataFrame(
            dict(
                site_id=["s1", "s2", "s3", "s4"],
                gene_id=["g1", "g1", "g2", "g2"],
                label=[0, 1, 0, 1],
                score=[-1.0, 2.0, -2.0, 1.0],
            )
        )
        frame.to_parquet(dest / "predictions.parquet")
        metrics = dict(C=1.0, train_auroc=1.0, val_auroc=1.0, test_auroc=1.0, converged=True)
        (dest / "metrics.json").write_text(json.dumps(metrics))
        pd.DataFrame([dict(**metrics, n_iter=2)]).to_csv(dest / "sweep.csv", index=False)
    panel, selected, sweeps = report.read_group(folder, include_fits=True)
    assert len(selected) == len(sweeps) == 5
    assert set(panel) == {"gene", "label", *report.FEATURES}
    archive = tmp_path / "predictions.zip"
    with zipfile.ZipFile(archive, "w") as z:
        z.writestr("TEST.parquet", panel.to_parquet(index=False))
    ((name, data),) = report.panels(archive)
    assert name == "TEST"
    assert [r["auroc"] for r in report.score_panel(name, data)] == [1.0] * 5
    frame.iloc[::-1].to_parquet(folder / report.FEATURES[0] / "predictions.parquet")
    with pytest.raises(ValueError, match="Test sites differ"):
        report.read_group(folder)


def test_readme_commands_and_links():
    import re
    import subprocess

    root = Path(__file__).resolve().parents[1]
    text = (root / "README.md").read_text()
    assert text.count("```") % 2 == 0
    for block in re.findall(r"```bash\n(.*?)```", text, re.S):
        subprocess.run(["bash", "-n"], input=block, text=True, check=True)
    for dest in re.findall(r"\]\(([^)]+)\)", text):
        if not dest.startswith(("https:", "http:", "#")):
            assert (root / dest.split("#")[0]).exists(), dest
    overlay = root / "external/coral_overlay/rna_fm_overlay"
    for folder in (root / "scripts/slurm", overlay / "jobs"):
        for job in folder.rglob("*.sbatch"):
            subprocess.run(["bash", "-n", str(job)], check=True)
            for script in re.findall(
                r"^\s*(?:python|\x22\$python\x22|bash) (scripts/[\w./-]+\.(?:py|sh))",
                job.read_text(),
                re.M,
            ):
                if folder == overlay / "jobs" and script == "scripts/predict.py":
                    # The upstream script is patched by the overlay installer.
                    assert script in (overlay.parent / "cached_inference.patch").read_text()
                    continue
                assert (
                    any((base / script).exists() for base in (root, overlay))
                    or (overlay.parent / Path(script).name).exists()
                ), script


def test_overlap_distinguishes_ids_from_sequences(tmp_path):
    from check_overlap import overlap

    header = "RNA_id,Protein_id,RNA_seqs,Prot_seqs,labels\n"
    released = tmp_path / "redundant_split/fold_1596"
    released.mkdir(parents=True)
    (released / "train.csv").write_text(header + "a,b,AAA,PP,1\na,d,GGG,RR,0\n")
    (released / "val.csv").write_text(header + "c,d,CCC,QQ,1\n")
    for fold in (2161, 256):
        folder = tmp_path / f"componentwise_splits_60_80/fold_{fold}"
        folder.mkdir(parents=True)
        (folder / "val.csv").write_text(
            header + "a,b,AAA,PP,1\ne,f,CCC,QQ,1\nc,d,CCC,QQ,0\na,d,AAA,QQ,1\n"
        )
    assert list(overlap(tmp_path)) == [(2161, 3, 1, 2), (256, 3, 1, 2)]
