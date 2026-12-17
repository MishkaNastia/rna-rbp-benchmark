"""Tests of P2 (appendix/failure_analysis/baseline.py, baseline_combine.py) on a synthetic stage-1 set."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from omegaconf import DictConfig, OmegaConf
from scipy import stats
from sklearn import metrics as skm

from appendix.failure_analysis import baseline as b
from appendix.failure_analysis import baseline_combine as bc
from appendix.failure_analysis import figures as fg
from appendix.failure_analysis import metrics as m

EXPERIMENTS = (("RBPA", "HepG2"), ("RBPA", "K562"), ("RBPB", "HepG2"))
RUNS = ("good_l11", "bad_l11", "flat_l11")


def synthetic_sites() -> pd.DataFrame:
    """Per experiment 8 genes; per gene a two-site cell (intron, A) and a four-site cell (CDS, G).

    Genes are 10 kb apart on chr1 (+); a gene's sites lie 100 nt apart. In RBPB HepG2 the
    negative of gene 0's two-site cell is outside the population (a broken pair).
    """
    rows = []
    for e, (rbp, cell_line) in enumerate(EXPERIMENTS):
        for g in range(8):
            number = (g + 3 * e) % 12
            gene = f"ENSG{number:04d}"  # genes shared between experiments
            for cell, (region, base, size) in enumerate((("intron", "A", 2), ("CDS", "G", 4))):
                key = f"{cell_line}|{rbp}|1|{gene}|{region}|{base}"
                for k in range(size):
                    pos = 1000 + 100 * (2 * cell + k)
                    start = 10_000 * number + pos
                    rows.append(
                        {
                            "site_id": f"{rbp}-{cell_line}-{g}-{cell}-{k}",
                            "gene_id": gene,
                            "gene_type": "lncRNA" if number % 4 == 0 else "protein_coding",
                            "RBP": rbp,
                            "cell_line": cell_line,
                            "replicate": 1,
                            "region_col": region,
                            "centre_base": base,
                            "label": int(k % 2 == 0),
                            "match_cell": key,
                            "match_cell_size": size,
                            "unambiguous_pair": size == 2,
                            "pos_col": pos,
                            "chrom_col": "chr1",
                            "start_col": start,
                            "end_col": start + 1,
                            "strand_col": "+",
                            "in_all_runs": True,
                            "in_some_runs": True,
                        }
                    )
    sites = pd.DataFrame(rows)
    broken = sites["site_id"] == "RBPB-HepG2-0-0-1"
    sites.loc[broken, "in_all_runs"] = False
    extra = sites[(sites["RBP"] == "RBPA") & (sites["cell_line"] == "HepG2")].head(2).copy()
    extra["site_id"] = ["RBPA-HepG2-x-0", "RBPA-HepG2-x-1"]
    extra["label"] = 0
    extra["unambiguous_pair"] = False
    extra["match_cell"] = "HepG2|RBPA|1|EXTRA|intron|A"
    extra["in_all_runs"] = False  # like the N-rich windows: scored by some runs only
    return pd.concat([sites, extra], ignore_index=True)


def synthetic_windows(sites: pd.DataFrame) -> pd.DataFrame:
    """One 11-nt window per site; every fourth site's window shifted, every fifth with an N."""
    n = len(sites)
    index = np.arange(n)
    shifted = index % 4 == 0
    clip = np.where(shifted, 2, 5)
    return pd.DataFrame(
        {
            "site_id": sites["site_id"],
            "length": np.int32(11),
            "clip_index": clip.astype(np.int32),
            "window": np.int32(5),
            "shifted": shifted,
            "n_bases": np.where(index % 5 == 0, 1, 0).astype(np.int16),
        }
    )


def synthetic_predictions(sites: pd.DataFrame) -> pd.DataFrame:
    """good: label plus noise (with ties); bad: its negation; flat: noise."""
    rng = np.random.default_rng(0)
    label = sites["label"].to_numpy()
    noise = rng.normal(0, 0.8, size=len(sites))
    margins = {
        "good_l11": np.round(2 * label - 1 + noise, 1),
        "bad_l11": -np.round(2 * label - 1 + noise, 1),
        "flat_l11": np.round(rng.normal(0, 1, size=len(sites)), 1),
    }
    frames = []
    for run, margin in margins.items():
        keep = sites["in_all_runs"].to_numpy() | (run != "bad_l11")
        p = 1 / (1 + np.exp(-margin))
        frames.append(
            pd.DataFrame(
                {
                    "site_id": sites["site_id"][keep],
                    "run": run,
                    "arm": run.split("_")[0],
                    "length": np.int32(11),
                    "probability": p[keep].astype(np.float32),
                    "margin": margin[keep].astype(np.float32),
                    "prediction": (margin[keep] >= 0).astype(np.int8),
                    "valid": True,
                }
            )
        )
    return pd.concat(frames, ignore_index=True)


def make_cfg(root: Path, **baseline: object) -> DictConfig:
    arm = {"lengths": [11]}
    cfg = OmegaConf.create(
        {
            "data": {"split": "test"},
            "paths": {
                "failure_analysis_dir": str(root / "out"),
                "gencode_gtf": str(root / "genes.gtf"),
            },
            "unify": {
                "lengths": [11],
                "subsets": {"all_runs": None, "some_runs": ["good_l11", "flat_l11"]},
                "arms": {"good": arm, "bad": arm, "flat": arm},
            },
            "baseline": {
                "step": "all",
                "rbp_index": None,
                "workers": 1,
                "overwrite": False,
                "subset": "all_runs",
                "sensitivity_subset": "some_runs",
                "resamples": 40,
                "chunk": 16,
                "seed": 7,
                "threshold": 0.0,
                "high_confidence": {
                    "false_positive": 0.9,
                    "false_negative": 0.1,
                    "quantile": 0.1,
                },
                "confidence": 0.95,
                "fdr": 0.05,
                "strata": {
                    "resamples": 30,
                    "min_sites": 2,
                    "min_genes": 1,
                    "bins": {
                        "cell_size": [1, 2, 4],
                        "gene_sites": [4, 10],
                        "nearest_positive": [100, 1000],
                        "positives_in_window": [0, 1],
                    },
                },
                "pooled_resamples": 20,
                "pooled_chunk": 8,
                "collapse": 0.05,
                "near_constant": {"probability_iqr": 0.02, "relative_iqr": 0.1},
                "equivalence": 0.01,
                "min_rate_change": 0.02,
                "min_rbps": 1,
                "histogram_bins": 10,
                "ecdf_points": 11,
                "comparisons": {
                    "quality": [["good_l11", "bad_l11"], ["good_l11", "flat_l11"]],
                },
                "figures": {
                    "encoders": ["good_l11", "flat_l11"],
                    "reference": ["bad_l11"],
                    "lengths": ["good_l11"],
                    "labels": {"good_l11": "good", "bad_l11": "bad", "flat_l11": "flat"},
                },
            },
        }
    )
    for key, value in baseline.items():
        OmegaConf.update(cfg, f"baseline.{key}", value, merge=False)
    return cfg


@pytest.fixture
def root(tmp_path: Path) -> Path:
    folder = tmp_path / "out" / "unify"
    folder.mkdir(parents=True)
    sites = synthetic_sites()
    predictions, windows = synthetic_predictions(sites), synthetic_windows(sites)
    sites.to_parquet(folder / "sites.parquet", index=False)
    predictions.to_parquet(folder / "predictions.parquet", index=False)
    windows.to_parquet(folder / "windows.parquet", index=False)
    for rbp in sites["RBP"].unique():  # stage 1's per-RBP tables, which P2's tasks read
        own = folder / "rbps" / rbp
        own.mkdir(parents=True)
        ids = set(sites.loc[sites["RBP"] == rbp, "site_id"])
        predictions[predictions["site_id"].isin(ids)].to_parquet(
            own / "predictions.parquet", index=False
        )
        windows[windows["site_id"].isin(ids)].to_parquet(own / "windows.parquet", index=False)
    pd.DataFrame(
        {
            "run": list(RUNS),
            "arm": [r.split("_")[0] for r in RUNS],
            "length": 11,
            "encoder": ["E1", "E1", "E2"],
            "training_split": "s",
            "training_fold": 1,
            "epoch_selection": "best validation MCC",
            "epoch": 2,
            "val_mcc": [0.5, 0.5, 0.4],
        }
    ).to_csv(folder / "runs.csv", index=False)
    (tmp_path / "genes.gtf").write_text(synthetic_gtf(), encoding="utf-8")
    return tmp_path


def synthetic_gtf() -> str:
    """One transcript per gene except ENSG0011; the two-site cells lie in one exon, the CDS
    cells' sites (positions 1201-1501 of the gene) span an exon and an intron."""
    lines = ["##description: synthetic"]
    for number in range(11):  # ENSG0011 has no transcript
        base = 10_000 * number
        gene = f'gene_id "ENSG{number:04d}"; transcript_id "T{number}";'
        lines.append(f"chr1\tTEST\tgene\t{base + 1}\t{base + 5000}\t.\t+\t.\t{gene}")
        lines.append(f"chr1\tTEST\ttranscript\t{base + 1}\t{base + 5000}\t.\t+\t.\t{gene}")
        lines.append(f"chr1\tTEST\texon\t{base + 1}\t{base + 1250}\t.\t+\t.\t{gene}")
        lines.append(f"chr1\tTEST\texon\t{base + 1400}\t{base + 5000}\t.\t+\t.\t{gene}")
    return "\n".join(lines) + "\n"


def one_experiment(root: Path, run: str, rbp: str = "RBPA", cell_line: str = "HepG2"):
    sites = pd.read_parquet(root / "out" / "unify" / "sites.parquet")
    preds = pd.read_parquet(root / "out" / "unify" / "predictions.parquet")
    here = sites[(sites["RBP"] == rbp) & (sites["cell_line"] == cell_line) & sites["in_all_runs"]]
    return here.merge(preds[preds["run"] == run], on="site_id", validate="one_to_one")


def test_runs_population_and_settings(root: Path) -> None:
    cfg = make_cfg(root)
    assert b.run_ids(cfg) == list(RUNS)
    assert b.sensitivity_runs(cfg) == ["good_l11", "flat_l11"]
    assert b.baseline_rbps(cfg) == ["RBPA", "RBPB"]
    assert b.settings(cfg)["resamples"] == 40
    with pytest.raises(b.BaselineError):
        b.run_ids(make_cfg(root, subset="nope"))


def brute_concordance(frame: pd.DataFrame, by: str) -> tuple[float, float]:
    """Within-``by`` concordance: (each positive once, every pair once), by enumeration."""
    shares, right, pairs = [], 0.0, 0.0
    for _, group in frame.groupby(by):
        pos = group[group["label"] == 1]["margin"].to_numpy()
        neg = group[group["label"] == 0]["margin"].to_numpy()
        if not len(pos) or not len(neg):
            continue
        for a in pos:
            hits = [1.0 if a > c else 0.5 if a == c else 0.0 for c in neg]
            shares.append(np.mean(hits))
            right, pairs = right + sum(hits), pairs + len(hits)
    return float(np.mean(shares)), right / pairs


def brute_top(scores: np.ndarray, labels: np.ndarray, share: float) -> tuple[float, float]:
    """Positives and negatives in the top ``share`` of sites by score; a tie block cut by the
    edge counts by the fraction that fills the set (its mean under random tie-breaking)."""
    target, filled, pos, neg = share * len(scores), 0.0, 0.0, 0.0
    for value in sorted(set(scores.tolist()), reverse=True):
        block = scores == value
        take = min(max(target - filled, 0.0), block.sum()) / block.sum()
        pos += take * (block & (labels == 1)).sum()
        neg += take * (block & (labels == 0)).sum()
        filled += block.sum()
    return pos, neg


def test_point_metrics_match_sklearn_and_brute_force(root: Path) -> None:
    folder = b.baseline_rbp(make_cfg(root), "RBPA")
    metrics = pd.read_parquet(folder / "metrics.parquet").set_index(["run", "cell_line"])
    for run in RUNS:
        frame = one_experiment(root, run)
        row = metrics.loc[(run, "HepG2")]
        y, s, pred = frame["label"], frame["margin"], frame["prediction"]
        assert row["auroc"] == pytest.approx(skm.roc_auc_score(y, s))
        assert row["auprc"] == pytest.approx(skm.average_precision_score(y, s))
        if pred.nunique() == 2:
            assert row["mcc"] == pytest.approx(skm.matthews_corrcoef(y, pred))
        assert row["tpr"] == pytest.approx(skm.recall_score(y, pred))
        assert row["tnr"] == pytest.approx(skm.recall_score(y, pred, pos_label=0))
        assert row["brier"] == pytest.approx(np.mean((frame["probability"] - y) ** 2), rel=1e-5)
        assert row["n_sites"] == 48 and row["n_pos"] == 24 and row["n_genes"] == 8
        assert row["n_pairs"] == 8 and row["n_cells"] == 16 and row["broken_pairs"] == 0
        for level, column in (("cell", "match_cell"), ("gene", "gene_id")):
            primary, pooled = brute_concordance(frame, column)
            assert row[f"concordance_{level}"] == pytest.approx(primary)
            assert row[f"concordance_{level}_pairs"] == pytest.approx(pooled)
        primary, pooled = brute_concordance(frame, "region_col")
        assert row["concordance_region"] == pytest.approx(primary)
        assert row["concordance_region_pairs"] == pytest.approx(pooled)
        assert row["concordance_global"] == row["auroc"]
        assert row["abs_auroc"] == pytest.approx(abs(row["auroc"] - 0.5))
    assert metrics.loc[("good_l11", "HepG2"), "auroc"] > 0.85
    assert metrics.loc[("bad_l11", "HepG2"), "auroc"] < 0.15
    assert metrics.loc[("good_l11", "HepG2"), "auroc"] == pytest.approx(
        1 - metrics.loc[("bad_l11", "HepG2"), "auroc"]
    )


def test_cell_outcomes_rank_measures_and_calibration_match_brute_force(root: Path) -> None:
    folder = b.baseline_rbp(make_cfg(root), "RBPA")
    metrics = pd.read_parquet(folder / "metrics.parquet").set_index(["run", "cell_line"])
    for run in RUNS:
        frame = one_experiment(root, run)
        row = metrics.loc[(run, "HepG2")]
        # a positive with a random negative of its cell: each positive weighs 1
        totals = dict.fromkeys(b.PAIR_OUTCOMES, 0.0)
        positives = 0
        for _, cell in frame.groupby("match_cell"):
            pos, neg = cell[cell["label"] == 1], cell[cell["label"] == 0]
            if pos.empty or neg.empty:
                continue
            for p_right in pos["prediction"] == 1:
                positives += 1
                for n_right in neg["prediction"] == 0:
                    name = b.PAIR_OUTCOMES[2 * (not p_right) + (not n_right)]
                    totals[name] += 1 / len(neg)
        for name, value in totals.items():
            assert row[f"cell_{name}"] == pytest.approx(value / positives)
        score, y = frame["margin"].to_numpy(float), frame["label"].to_numpy()
        top_pos, top_neg = brute_top(score, y, 0.1)
        bottom_pos, bottom_neg = brute_top(-score, y, 0.1)
        assert top_pos + top_neg == pytest.approx(0.1 * len(score))  # exactly 10 %, ties split
        assert row["top_decile_precision"] == pytest.approx(top_pos / (top_pos + top_neg))
        assert row["bottom_decile_npv"] == pytest.approx(bottom_neg / (bottom_pos + bottom_neg))
        assert row["top_scored_neg_rate"] == pytest.approx(top_neg / (y == 0).sum())
        assert row["bottom_scored_pos_rate"] == pytest.approx(bottom_pos / (y == 1).sum())
        assert row["top_scored_neg"] == pytest.approx(top_neg)
        offset = row["calibration_offset"]
        if np.isfinite(offset):
            p = 1 / (1 + np.exp(-(offset + frame["margin"].to_numpy(float))))
            assert abs((frame["label"] - p).sum()) < 1e-5
        pairs = frame[frame["match_cell"].isin(frame.loc[frame["unambiguous_pair"], "match_cell"])]
        pos = pairs[pairs["label"] == 1].set_index("match_cell")
        neg = pairs[pairs["label"] == 0].set_index("match_cell").reindex(pos.index)
        a = ((pos["prediction"] == 1) & (neg["prediction"] == 0)).sum() + 0.5
        bb = ((pos["prediction"] == 1) & (neg["prediction"] == 1)).sum() + 0.5
        c = ((pos["prediction"] == 0) & (neg["prediction"] == 0)).sum() + 0.5
        d = ((pos["prediction"] == 0) & (neg["prediction"] == 1)).sum() + 0.5
        assert row["pair_log_odds_ratio"] == pytest.approx(np.log(a * d / (bb * c)))


def test_a_broken_pair_is_left_out(root: Path) -> None:
    folder = b.baseline_rbp(make_cfg(root), "RBPB")
    row = pd.read_parquet(folder / "metrics.parquet").set_index(["run", "cell_line"])
    assert row.loc[("good_l11", "HepG2"), "n_pairs"] == 7
    assert row.loc[("good_l11", "HepG2"), "broken_pairs"] == 1
    assert row.loc[("good_l11", "HepG2"), "n_sites"] == 47
    pairs = pd.read_parquet(folder / "pairs.parquet")
    assert len(pairs) == 3 * 7
    # the cell of the broken pair holds one population site: cell size is counted in the subset
    strata = pd.read_parquet(folder / "strata.parquet")
    size = strata[
        (strata["run"] == "good_l11")
        & (strata["cell_line"] == "HepG2")
        & (strata["feature"] == "cell_size")
    ].set_index("stratum")
    assert size.loc["<=1", "n_pos"] + size.loc["<=1", "n_neg"] == 1


def test_feature_strata_match_brute_force(root: Path) -> None:
    folder = b.baseline_rbp(make_cfg(root), "RBPA")
    strata = pd.read_parquet(folder / "strata.parquet")
    assert set(strata["feature"]) == set(b.FEATURES)
    with np.load(folder / "strata_replicates.npz") as saved:
        assert saved["values"].shape == (len(strata), len(b.STRATUM_METRICS), 30)
    frame = one_experiment(root, "good_l11")
    mine = strata[(strata["run"] == "good_l11") & (strata["cell_line"] == "HepG2")]
    for feature, part in mine.groupby("feature"):
        assert part["n_pos"].sum() == 24 and part["n_neg"].sum() == 24, feature
    region = mine[mine["feature"] == "region"].set_index("stratum")
    for name, sub in frame.groupby("region_col"):
        positives, negatives = sub[sub["label"] == 1], sub[sub["label"] == 0]
        assert region.loc[name, "tpr"] == pytest.approx((positives["prediction"] == 1).mean())
        assert region.loc[name, "tnr"] == pytest.approx((negatives["prediction"] == 0).mean())
        assert region.loc[name, "auroc"] == pytest.approx(
            skm.roc_auc_score(sub["label"], sub["margin"])
        )
        assert region.loc[name, "concordance_cell"] == pytest.approx(
            brute_concordance(sub, "match_cell")[0]
        )
    shifted = mine[mine["feature"] == "shifted"].set_index("stratum")
    windows = pd.read_parquet(root / "out" / "unify" / "windows.parquet")
    flagged = frame.merge(windows, on="site_id")
    assert shifted.loc["yes", "n_pos"] + shifted.loc["yes", "n_neg"] == flagged["shifted"].sum()
    # sites 100 nt apart in a gene: the window (11 nt) holds no other positive
    inside = mine[mine["feature"] == "positives_in_window"].set_index("stratum")
    assert inside.loc["0", "n_pos"] == 24
    nearest = mine[mine["feature"] == "nearest_positive"].set_index("stratum")
    assert nearest.loc["<=100", "n_pos"] + nearest.loc["<=100", "n_neg"] > 0


def test_replicates_are_paired_and_centred(root: Path) -> None:
    folder = b.baseline_rbp(make_cfg(root), "RBPA")
    with np.load(folder / "replicates.npz") as saved:
        values, runs = saved["values"], list(saved["runs"])
        names, cells = list(saved["metrics"]), list(saved["cell_lines"])
    assert values.shape == (3, 2, len(b.REPLICATED), 40) and cells == ["HepG2", "K562"]
    assert names == list(b.REPLICATED)
    auroc = values[:, :, names.index("auroc"), :]
    good, bad = runs.index("good_l11"), runs.index("bad_l11")
    np.testing.assert_allclose(auroc[good], 1 - auroc[bad], atol=1e-6)  # same gene draws
    metrics = pd.read_parquet(folder / "metrics.parquet").set_index(["run", "cell_line"])
    point = metrics.loc[("flat_l11", "HepG2"), "auroc"]
    assert abs(np.nanmean(auroc[runs.index("flat_l11"), 0]) - point) < 0.1


def test_tables_of_one_rbp(root: Path) -> None:
    folder = b.baseline_rbp(make_cfg(root), "RBPA")
    for name in (
        "metrics",
        "distributions",
        "concordance",
        "site_outcomes",
        "pairs",
        "sensitivity",
        "strata",
    ):
        assert (folder / f"{name}.parquet").exists(), name
    outcomes = pd.read_parquet(folder / "site_outcomes.parquet")
    assert len(outcomes) == 3 * 96 and set(outcomes["outcome"]) <= set(b.OUTCOMES)
    good = outcomes[outcomes["run"] == "good_l11"].merge(
        one_experiment(root, "good_l11")[["site_id", "label", "prediction"]], on="site_id"
    )
    expected = np.array(b.OUTCOMES)[2 * good["label"] + good["prediction"]]
    assert (good["outcome"].astype(str).to_numpy() == expected).all()
    pairs = pd.read_parquet(folder / "pairs.parquet")
    assert len(pairs) == 3 * 16  # 8 pairs per experiment, 2 experiments, 3 runs
    one = pairs[pairs["run"] == "good_l11"].iloc[0]
    assert one["delta"] == pytest.approx(one["margin_pos"] - one["margin_neg"])
    concordance = pd.read_parquet(folder / "concordance.parquet")
    assert set(concordance["level"]) == set(b.LEVELS)
    sensitivity = pd.read_parquet(folder / "sensitivity.parquet")
    assert set(sensitivity["run"]) == {"good_l11", "flat_l11"}
    assert (sensitivity.loc[sensitivity["cell_line"] == "HepG2", "extra_sites"] == 2).all()
    assert (sensitivity.loc[sensitivity["cell_line"] == "K562", "extra_sites"] == 0).all()
    distributions = pd.read_parquet(folder / "distributions.parquet")
    assert set(distributions["class"]) == {"all", "positive", "negative"}
    summary = json.loads((folder / "complete.json").read_text())
    assert summary["experiments"] == 2 and summary["sites"] == 96


def test_a_finished_rbp_is_skipped_until_settings_change(root: Path) -> None:
    cfg = make_cfg(root)
    marker = b.baseline_rbp(cfg, "RBPB") / "complete.json"
    first = marker.stat().st_mtime_ns
    b.baseline_rbp(cfg, "RBPB")
    assert marker.stat().st_mtime_ns == first
    b.baseline_rbp(make_cfg(root, resamples=20), "RBPB")
    assert marker.stat().st_mtime_ns != first


def test_a_code_change_redoes_an_rbp(root: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    cfg = make_cfg(root)
    marker = b.baseline_rbp(cfg, "RBPB") / "complete.json"
    first = marker.stat().st_mtime_ns
    assert json.loads(marker.read_text())["settings"]["code"] == b.code_fingerprint()
    monkeypatch.setattr(b, "code_fingerprint", lambda: "other code")
    b.baseline_rbp(cfg, "RBPB")
    assert marker.stat().st_mtime_ns != first


def test_every_rbp_uses_the_same_gene_weights(root: Path) -> None:
    cfg = make_cfg(root)
    hashes = {
        json.loads((b.baseline_rbp(cfg, rbp) / "complete.json").read_text())["weights"]
        for rbp in ("RBPA", "RBPB")
    }
    universe = b.gene_universe(cfg)
    assert hashes == {b.weights_fingerprint(universe, b.gene_weights(cfg, len(universe)))}
    # an RBP written with another draw is refused by the combine step
    from appendix.failure_analysis.baseline_combine import load_results

    marker = b.baseline_dir(cfg) / "rbps" / "RBPA" / "complete.json"
    done = json.loads(marker.read_text())
    done["weights"] = "another draw"
    marker.write_text(json.dumps(done))
    with pytest.raises(b.BaselineError, match="gene weights"):
        load_results(cfg)


def test_zero_margins_ties_and_quantiles(root: Path) -> None:
    folder = b.baseline_rbp(make_cfg(root), "RBPA")
    metrics = pd.read_parquet(folder / "metrics.parquet").set_index(["run", "cell_line"])
    outcomes = pd.read_parquet(folder / "site_outcomes.parquet")
    assert (metrics["prediction_rule_mismatch"] == 0).all()
    zero = 0
    for run in RUNS:
        frame = one_experiment(root, run)
        at_zero = frame.loc[frame["margin"] == 0, "site_id"]
        zero += len(at_zero)
        assert metrics.loc[(run, "HepG2"), "zero_margin_sites"] == len(at_zero)
        hit = outcomes[(outcomes["run"] == run) & outcomes["site_id"].isin(at_zero)]
        assert set(hit["outcome"].astype(str)) <= {"TP", "FP"}  # margin 0 counts as positive
    assert zero > 0  # the fixture has margins of exactly 0
    pairs = pd.read_parquet(folder / "pairs.parquet")
    assert (pairs.loc[pairs["delta"] == 0, "ranked_right"] == 0.5).all()
    assert (pairs.loc[pairs["delta"] > 0, "ranked_right"] == 1).all()
    # the quantiles written per class equal the unit-weight replicated quantiles
    distributions = pd.read_parquet(folder / "distributions.parquet")
    for run in RUNS:
        row = distributions[
            (distributions["run"] == run)
            & (distributions["cell_line"] == "HepG2")
            & (distributions["class"] == "positive")
            & (distributions["score"] == "margin")
        ].iloc[0]
        assert row["median"] == pytest.approx(metrics.loc[(run, "HepG2"), "median_margin_pos"])
        assert row["q25"] == pytest.approx(metrics.loc[(run, "HepG2"), "q25_margin_pos"])
    # rank-rule membership: the wrong-class sites of the top and bottom sets, ties split
    for run in RUNS:
        frame = one_experiment(root, run).merge(
            outcomes[outcomes["run"] == run][["site_id", "rank_error"]], on="site_id"
        )
        score, y = frame["margin"].to_numpy(float), frame["label"].to_numpy()
        top_neg = brute_top(score, y, 0.1)[1]
        bottom_pos = brute_top(-score, y, 0.1)[0]
        assert frame["rank_error"].sum() == pytest.approx(top_neg + bottom_pos, rel=1e-6)


def test_strata_need_enough_genes(root: Path) -> None:
    folder = b.baseline_rbp(make_cfg(root, **{"strata.min_genes": 9}), "RBPA")
    strata = pd.read_parquet(folder / "strata.parquet")
    region = strata[strata["feature"] == "region"]
    assert (region["n_genes"] == 8).all()  # every region stratum: 8 genes, too few
    assert region[["tpr", "tnr", "auroc"]].isna().all().all()
    folder = b.baseline_rbp(make_cfg(root, **{"strata.min_genes": 8}), "RBPA")
    region = pd.read_parquet(folder / "strata.parquet").query("feature == 'region'")
    assert region[["tpr", "tnr", "auroc"]].notna().all().all()


def test_population_sites_without_scores_stop(root: Path) -> None:
    path = root / "out" / "unify" / "rbps" / "RBPA" / "predictions.parquet"
    preds = pd.read_parquet(path)
    preds = preds.drop(index=preds.index[(preds["run"] == "flat_l11")][:1])
    preds.to_parquet(path, index=False)
    with pytest.raises(b.BaselineError, match="lack a valid score"):
        b.baseline_rbp(make_cfg(root), "RBPA")


def test_step_and_index_are_checked(root: Path) -> None:
    with pytest.raises(ValueError, match="step"):
        b.baseline(make_cfg(root, step="nope"))
    with pytest.raises(ValueError, match="rbp_index"):
        b.baseline(make_cfg(root, rbp_index=0))
    with pytest.raises(IndexError):
        b.baseline(make_cfg(root, step="rbps", rbp_index=5))


def test_site_concordance_sums_to_the_cell_concordance(root: Path) -> None:
    folder = b.baseline_rbp(make_cfg(root), "RBPA")
    outcomes = pd.read_parquet(folder / "site_outcomes.parquet")
    frame = one_experiment(root, "flat_l11").merge(
        outcomes[outcomes["run"] == "flat_l11"], on="site_id"
    )
    right, pairs = m.group_terms(
        frame["margin"].to_numpy(),
        frame["label"].to_numpy(),
        pd.factorize(frame["match_cell"])[0],
        frame["match_cell"].nunique(),
    )
    n_pos = frame.groupby("match_cell")["label"].transform("sum")
    n_neg = frame.groupby("match_cell")["label"].transform("size") - n_pos
    positive = frame["label"] == 1
    # a positive's value times its cell's negatives = its concordant pairs; same for negatives
    by_pos = (frame["cell_concordance"] * n_neg)[positive].sum()
    by_neg = (frame["cell_concordance"] * n_pos)[~positive].sum()
    assert by_pos == pytest.approx(right.sum(), rel=1e-5)
    assert by_neg == pytest.approx(right.sum(), rel=1e-5)
    metrics = pd.read_parquet(folder / "metrics.parquet").set_index(["run", "cell_line"])
    assert metrics.loc[("flat_l11", "HepG2"), "concordance_cell_pairs"] == pytest.approx(
        right.sum() / pairs.sum()
    )
    # the primary value is the mean of the positives' own values
    assert metrics.loc[("flat_l11", "HepG2"), "concordance_cell"] == pytest.approx(
        frame.loc[positive, "cell_concordance"].mean(), rel=1e-5
    )


def test_combine_writes_tables_figures_and_report(root: Path) -> None:
    cfg = make_cfg(root)
    out = b.baseline(cfg)  # every RBP, then combine
    for name in (
        "metrics.csv",
        "intervals.csv",
        "comparisons.csv",
        "categories.csv",
        "summary.csv",
        "heterogeneity.csv",
        "verification.csv",
        "distances.csv",
        "strata.csv",
        "strata_summary.csv",
        "feature_outcomes.csv",
        "histograms.parquet",
        "ecdf.parquet",
        "gene_weights.npz",
        "figures/margin_ecdf_by_experiment.pdf",
        "figures/probability_ecdf_by_experiment.pdf",
        "site_outcomes.parquet",
        "pairs.parquet",
        "report.md",
        "metadata.json",
        "figures/auroc_by_encoder.png",
        "figures/error_decomposition.pdf",
        "figures/sensitivity_by_feature.png",
    ):
        assert (out / name).exists(), name
    assert not list(out.glob(".combine.staging-*"))
    metrics = pd.read_csv(out / "metrics.csv").set_index(["run", "rbp", "cell_line"])
    intervals = pd.read_csv(out / "intervals.csv")
    good = intervals[(intervals["run"] == "good_l11") & (intervals["metric"] == "auroc")]
    assert (good["q"] < 0.05).all() and (good["low"] <= good["estimate"]).all()
    assert (good["estimate"] <= good["high"]).all()
    assert intervals.loc[intervals["metric"] == "tpr", "null"].isna().all()  # not tested
    comparisons = pd.read_csv(out / "comparisons.csv")
    gb = comparisons[
        (comparisons["comparison"] == "good_l11 - bad_l11") & (comparisons["metric"] == "auroc")
    ].set_index(["rbp", "cell_line"])
    for (rbp, cell), row in gb.iterrows():
        a = metrics.loc[("good_l11", rbp, cell), "auroc"]
        assert row["delta"] == pytest.approx(2 * a - 1, abs=1e-6)  # bad is good negated
    categories = pd.read_csv(out / "categories.csv")
    assert (
        categories.loc[categories["comparison"] == "good_l11 - bad_l11", "ranking_change"]
        == "better"
    ).all()
    checks = pd.read_csv(out / "verification.csv").set_index("check")
    for column in ("gene_id", "region_col", "centre_base"):
        assert checks.loc[f"cells whose sites differ in {column}", "count"] == 0
    pair_span = checks.loc["both sites in one common transcript span"]
    assert pair_span["share"] == pytest.approx(
        1 - pair_span["total"] ** -1 * (pair_span["total"] - pair_span["count"])
    )
    no_model = checks.loc["sites whose gene has no GENCODE transcript", "count"]
    sites = pd.read_parquet(root / "out" / "unify" / "sites.parquet")
    population = sites[sites["in_all_runs"]]
    assert no_model == (population["gene_id"] == "ENSG0011").sum()
    same_part = checks.loc["both sites in the same exon or intron of one transcript"]
    assert same_part["count"] == pair_span["count"]  # two-site cells lie in exon 1
    outcomes = pd.read_csv(out / "feature_outcomes.csv")
    sums = outcomes.groupby(["run", "feature"])[["share_tp", "share_fn"]].sum()
    assert np.allclose(sums.dropna(), 1.0)
    summary = pd.read_csv(out / "strata_summary.csv")
    assert {"delta_mean", "delta_q", "reference"} <= set(summary.columns)
    report = (out / "report.md").read_text()
    for heading in (
        "## Population",
        "## 2. Performance",
        "## 4. Matched discrimination",
        "## 5. Class-specific errors",
        "## 6. Comparisons between runs",
    ):
        assert heading in report, heading
    assert "FNR - FPR = 1 - 2f" in report
    meta = json.loads((out / "metadata.json").read_text())
    assert meta["experiments"] == 3 and meta["runs"] == list(RUNS)
    # the stored gene weights are the ones every RBP used
    with np.load(out / "gene_weights.npz") as saved:
        genes, weights = saved["genes"], saved["weights"]
    universe = b.gene_universe(cfg)
    assert (genes == universe).all()
    assert (weights == b.gene_weights(cfg, len(universe))).all()
    assert meta["gene_weights"]["sha256"] == b.weights_fingerprint(universe, weights)
    # the ECDF grid is the inverted-CDF quantile of each experiment's scores
    ecdf = pd.read_parquet(out / "ecdf.parquet")
    frame = one_experiment(root, "flat_l11")
    grid = ecdf[
        (ecdf["run"] == "flat_l11")
        & (ecdf["rbp"] == "RBPA")
        & (ecdf["cell_line"] == "HepG2")
        & (ecdf["class"] == "negative")
        & (ecdf["score"] == "margin")
    ].sort_values("p")
    values = frame.loc[frame["label"] == 0, "margin"].to_numpy(float)
    np.testing.assert_allclose(
        grid["value"], np.quantile(values, grid["p"], method="inverted_cdf"), rtol=1e-6
    )
    flags = pd.read_csv(out / "metrics.csv")
    assert {"collapsed", "collapsed_ci", "error_balance"} <= set(flags.columns)
    assert not (flags["collapsed_ci"] & ~flags["collapsed"]).any()  # CI rule is stricter


def test_intervals_over_rbps_need_enough_rbps() -> None:
    experiments = pd.DataFrame(
        {"rbp": ["A", "A", "B", "C"], "cell_line": ["HepG2", "K562", "HepG2", "K562"]}
    )
    estimate = np.array([0.6, 0.8, 0.4, 0.55])
    replicates = estimate[:, None] + np.linspace(-0.01, 0.01, 5)[None, :]

    def overall(min_rbps: int) -> dict:
        rows = bc.macro_rows(estimate, replicates, experiments, 0.95, 0.5, None, 0.05, min_rbps)
        return next(r for r in rows if r["group"] == "all")

    per_rbp = np.array([0.7, 0.4, 0.55])  # each RBP once: A is the mean of its cell lines
    few = overall(4)  # 3 RBPs < 4: mean only
    assert few["rbps"] == 3 and few["mean"] == pytest.approx(per_rbp.mean())
    assert np.isnan(few["rbps_low"]) and np.isnan(few["rbps_high"])
    assert np.isnan(few["wilcoxon_p"])
    assert np.isfinite(few["fixed_low"])  # the gene-bootstrap interval stays
    enough = overall(3)
    half = stats.t.ppf(0.975, 2) * per_rbp.std(ddof=1) / np.sqrt(3)
    assert enough["rbps_low"] == pytest.approx(per_rbp.mean() - half)
    assert enough["rbps_high"] == pytest.approx(per_rbp.mean() + half)
    assert np.isfinite(enough["wilcoxon_p"])


def test_window_feature_note_states_the_counts() -> None:
    runs = pd.DataFrame({"run": ["r101", "r1001", "f1001"], "length": [101, 1001, 1001]})
    rows = []
    for run, neg in (("r101", 0), ("r1001", 7), ("f1001", 7)):
        for order, stratum in enumerate(("0", "1", ">1")):
            rows.append(
                {
                    "run": run,
                    "rbp": "A",
                    "cell_line": "HepG2",
                    "feature": "positives_in_window",
                    "stratum": stratum,
                    "order": order,
                    "n_pos": 10 * (order + 1),
                    "n_neg": neg if order == 1 else (100 if order == 0 else 0),
                }
            )
        rows.append(
            {
                "run": run,
                "rbp": "A",
                "cell_line": "HepG2",
                "feature": "nearest_positive",
                "stratum": "<=1000",
                "order": 0,
                "n_pos": 40,
                "n_neg": 3,
            }
        )
    distances = pd.DataFrame(
        {
            "distance": [
                "positive to negative of a two-site cell",
                "negative to nearest evaluated positive of its experiment (same strand)",
            ],
            "q00": [600.0, 513.0],
        }
    )
    text = bc.window_feature_note(pd.DataFrame(rows), distances, runs)
    assert "closer than 513 nt" in text
    assert "7 at 1001 nt" in text and "none at 101 nt" in text
    assert "50 at 1001 nt" in text  # positives in strata 1 and >1: 20 + 30
    assert "3 negatives and 40 positives" in text


def test_figure_notes_sit_below_everything_drawn() -> None:
    figure, axes = fg._subplots(1, 2, figsize=(3.0, 2.0), squeeze=False)
    for ax in axes[0]:
        ax.plot([0, 1], [0, 1])
        ax.set_xticks([0, 1], ["a long rotated label", "another long label"], rotation=60)
        ax.set_xlabel("x label")
    figure.tight_layout()
    fg._finish(figure, "the note")
    renderer = figure.canvas.get_renderer()
    note = next(text for text in figure.texts if text.get_text() == "the note")
    lowest = min(ax.get_tightbbox(renderer).y0 for ax in figure.axes)
    assert note.get_window_extent(renderer).y1 < lowest  # no overlap with tick labels


def test_heatmap_layout_is_fixed_before_the_note(tmp_path: Path) -> None:
    experiments = [("A", "HepG2"), ("B", "HepG2"), ("C", "K562")]
    metrics = pd.DataFrame(
        [
            {"run": run, "rbp": rbp, "cell_line": cell, "auroc": value}
            for run, shift in (("r1", 0.0), ("r2", 0.05))
            for (rbp, cell), value in zip(experiments, (0.4, 0.5, 0.62), strict=True)
            for value in [value + shift]
        ]
    )
    intervals = metrics.rename(columns={"auroc": "estimate"}).assign(metric="auroc", q=0.01)
    paths = fg.heatmap(
        metrics, intervals, "auroc", ["r1", "r2"], {}, tmp_path, "h", 0.05, True, "t", "AUROC"
    )
    assert all(path.exists() for path in paths)


def test_combine_reads_the_stage1_files_the_tasks_read(root: Path) -> None:
    # stage 1 redid RBPA's scores without redoing its combined table: the pooled metrics,
    # histograms and ECDFs of the combine come from the per-RBP files, like the metrics
    own = root / "out" / "unify" / "rbps" / "RBPA" / "predictions.parquet"
    scores = pd.read_parquet(own)
    moved = scores["run"] == "good_l11"
    scores.loc[moved, "margin"] = (scores.loc[moved, "margin"] + 3.0).astype(np.float32)
    scores.loc[moved, "probability"] = (1 / (1 + np.exp(-scores.loc[moved, "margin"]))).astype(
        np.float32
    )
    scores.loc[moved, "prediction"] = (scores.loc[moved, "margin"] >= 0).astype(np.int8)
    scores.to_parquet(own, index=False)
    out = b.baseline(make_cfg(root, ecdf_points=101))
    metrics = pd.read_csv(out / "metrics.csv")
    ecdf = pd.read_parquet(out / "ecdf.parquet")
    for cell_line in ("HepG2", "K562"):
        row = metrics[
            (metrics["run"] == "good_l11")
            & (metrics["rbp"] == "RBPA")
            & (metrics["cell_line"] == cell_line)
        ]
        if row.empty:
            continue
        grid = ecdf[
            (ecdf["run"] == "good_l11")
            & (ecdf["rbp"] == "RBPA")
            & (ecdf["cell_line"] == cell_line)
            & (ecdf["class"] == "positive")
            & (ecdf["score"] == "margin")
        ]
        frame = scores[moved].merge(
            pd.read_parquet(root / "out" / "unify" / "sites.parquet")[
                ["site_id", "label", "cell_line"]
            ],
            on="site_id",
        )
        mine = frame[(frame["cell_line"] == cell_line) & (frame["label"] == 1)]["margin"]
        expected = np.quantile(mine.to_numpy(float), 0.5, method="inverted_cdf")
        assert float(grid.loc[np.isclose(grid["p"], 0.5), "value"].iloc[0]) == pytest.approx(
            expected, rel=1e-6
        )
