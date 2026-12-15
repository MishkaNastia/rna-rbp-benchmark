"""Rebuild the report from aggregate metrics, without GPU, raw sequences or LFS."""
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
OUT = ROOT / "generated"
SWEEP = ROOT.parent / "scripts/misaac/coral/rna_fm_overlay/scripts/compare_eclip_length_metrics.py"


def run(script, *args):
    subprocess.run([sys.executable, script, *args], check=True)


def main():
    OUT.mkdir(exist_ok=True)
    run(ROOT / "analysis/stats.py")
    run(ROOT / "analysis/make_figures.py")
    stats = json.loads((DATA / "summary_stats.json").read_text())
    rbps = set((DATA / "eclip_rbp_list.txt").read_text().split())
    if len(rbps) != 98:
        raise ValueError("Expected 98 RBPs")
    table = []
    epochs = {}
    for key, row in stats["eclip"].items():
        raw = pd.read_csv(DATA / f"eclip_{key}.csv")
        per = raw[raw.scope == "per_rbp"].set_index("rbp", verify_integrity=True)
        if set(per.index) != rbps:
            raise ValueError(f"RBP mismatch for {key}")
        for col, label in (("accuracy", "acc"), ("f1_macro", "f1"), ("auroc", "auroc"), ("auprc", "auprc")):
            np.testing.assert_allclose(per[col].mean(), row["macro_" + label])
        np.testing.assert_equal(per.n_windows.sum(), row["n_windows"])
        if key in stats["epochs"]:
            train = pd.read_csv(DATA / f"train_{key}.csv")
            epochs[key] = train.pivot(index="epoch", columns="phase", values="mcc")
        table.append({"model": key, **stats["epochs"].get(key, {}), **row})
    pd.DataFrame(table).to_csv(OUT / "models.csv", index=False)
    pd.concat(epochs, axis=1).to_csv(OUT / "epochs.csv")
    for key in ("paired", "seen_vs_unseen"):
        pd.DataFrame.from_dict(stats[key], orient="index").to_csv(OUT / f"{key}.csv")
    with tempfile.TemporaryDirectory() as tmp:
        args = []
        for length in (101, 201, 401, 801, 1001):
            folder = Path(tmp) / f"eclip_l{length}_test_classification_metrics"
            folder.mkdir()
            shutil.copyfile(DATA / f"eclip_released_coral_{length}.csv", folder / "metrics.csv")
            args.extend(["--metrics-dir", folder])
        run(SWEEP, *args, "--output-dir", OUT)
    expected = pd.read_csv(DATA / "length_relationship.csv")
    pd.testing.assert_frame_equal(pd.read_csv(OUT / "length_relationship.csv"), expected,
                                  check_exact=False, atol=1e-10, rtol=1e-8)
    heads = pd.read_csv(DATA / "attention_201.csv")
    by_head = heads[heads.scope == "per_rbp"].pivot(index="head", columns="rbp", values="auroc")
    if by_head.shape != (12, 98) or set(by_head.columns) != rbps or by_head.isna().any().any():
        raise ValueError("Incomplete attention results")
    scores = by_head.mean(axis=1)
    np.testing.assert_allclose(scores, heads[heads.scope == "macro_rbp"].set_index("head").loc[scores.index, "auroc"])
    scores.sort_values(ascending=False).to_csv(OUT / "attention.csv", header=["macro_auroc"])
    parity = json.loads((DATA / "parity.json").read_text())
    if parity["prediction_disagreements"] or parity["n_pairs"] != 4196 or not parity["within_tolerance"]:
        raise ValueError("Fold 2161 parity check failed")
    print((DATA / "pair_overlap.txt").read_text())
    print("Maximum archived probability difference", parity["max_abs_probability_delta"])
    print("Verified tables in", OUT)


if __name__ == "__main__":
    main()
