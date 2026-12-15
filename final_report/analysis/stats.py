"""Summary statistics quoted in report_draft2.tex.

Inputs (copied from Ubelix, see ../data/README.txt):
  data/train_{dnabert2,rnafm,rinalmo}.csv   per-epoch metrics of the fold-256 runs
  data/eclip_{dnabert2,rnafm,rinalmo,released_coral_1001}.csv   eCLIP metrics per RBP
Run:  python analysis/stats.py   (from final_report/, needs numpy)
"""
import csv
import json
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent.parent / "data"
SEED = 0
N_BOOT = 10_000
MODELS = {"dnabert2": "DNABERT-2", "rnafm": "RNA-FM", "rinalmo": "RiNALMo Mega"}


def read(path):
    with open(path) as handle:
        return list(csv.DictReader(handle))


def epoch_stats():
    out = {}
    for key in MODELS:
        rows = read(DATA / f"train_{key}.csv")
        val = [r for r in rows if r["phase"] == "validation"]
        trn = [r for r in rows if r["phase"] == "train"]
        mcc = np.array([float(r["mcc"]) for r in val])
        best = int(mcc.argmax())
        out[key] = {
            "best_epoch": best + 1,
            "best_mcc": mcc[best],
            "best_acc": float(val[best]["accuracy"]),
            "best_f1": float(val[best]["f1"]),
            "median_mcc": float(np.median(mcc)),
            "mean_mcc": float(mcc.mean()),
            "sd_mcc": float(mcc.std(ddof=1)),
            "last5_mean_mcc": float(mcc[5:].mean()),
            "epoch10_val_mcc": float(mcc[-1]),
            "epoch10_train_mcc": float(trn[-1]["mcc"]),
        }
    return out


def per_rbp(key):
    return {r["rbp"]: r for r in read(DATA / f"eclip_{key}.csv") if r["scope"] == "per_rbp"}


def eclip_stats():
    out = {}
    for key in [*MODELS, "released_coral_1001"]:
        rows = per_rbp(key)
        auroc = np.array([float(r["auroc"]) for r in rows.values()])
        lo = np.array([float(r["auroc_ci_low"]) for r in rows.values()])
        hi = np.array([float(r["auroc_ci_high"]) for r in rows.values()])
        auprc = np.array([float(r["auprc"]) for r in rows.values()])
        macro = [r for r in read(DATA / f"eclip_{key}.csv") if r["scope"] == "macro_rbp"][0]
        pooled = [r for r in read(DATA / f"eclip_{key}.csv") if r["scope"] == "pooled_windows"][0]
        out[key] = {
            "n_rbps": len(rows),
            "macro_auroc": float(macro["auroc"]), "macro_auprc": float(macro["auprc"]),
            "macro_acc": float(macro["accuracy"]), "macro_f1": float(macro["f1_macro"]),
            "pooled_auroc": float(pooled["auroc"]), "pooled_auprc": float(pooled["auprc"]),
            "n_windows": int(float(macro["n_windows"])),
            "median_rbp_auroc": float(np.median(auroc)),
            "n_auroc_below_half": int((auroc < 0.5).sum()),
            "n_ci_entirely_below_half": int((hi < 0.5).sum()),
            "n_ci_entirely_above_half": int((lo > 0.5).sum()),
            "n_auprc_above_half": int((auprc > 0.5).sum()),
            "min_auroc": float(auroc.min()), "max_auroc": float(auroc.max()),
        }
    return out


def paired(a_key, b_key, metric, rng):
    a, b = per_rbp(a_key), per_rbp(b_key)
    keys = sorted(set(a) & set(b))
    diff = np.array([float(a[k][metric]) - float(b[k][metric]) for k in keys])
    draws = rng.choice(diff, size=(N_BOOT, len(diff)), replace=True).mean(axis=1)
    lo, hi = np.percentile(draws, [2.5, 97.5])
    return {"n": len(keys), "mean_diff": float(diff.mean()), "ci_low": float(lo), "ci_high": float(hi),
            "a_wins": int((diff > 0).sum())}


def seen_vs_unseen(key, flags, rng):
    """Mean per-RBP AUROC for RBPs whose protein sequence occurs in CORAL fold-1596 pairs vs not."""
    rows = per_rbp(key)
    seen = np.array([float(r["auroc"]) for k, r in rows.items() if flags[k]["in_fold1596"] == "1"])
    unseen = np.array([float(r["auroc"]) for k, r in rows.items() if flags[k]["in_fold1596"] == "0"])
    draws = (rng.choice(seen, (N_BOOT, len(seen))).mean(axis=1)
             - rng.choice(unseen, (N_BOOT, len(unseen))).mean(axis=1))
    lo, hi = np.percentile(draws, [2.5, 97.5])
    return {"n_seen": len(seen), "n_unseen": len(unseen), "mean_seen": float(seen.mean()),
            "mean_unseen": float(unseen.mean()), "diff": float(seen.mean() - unseen.mean()),
            "ci_low": float(lo), "ci_high": float(hi)}


def main():
    rng = np.random.default_rng(SEED)
    result = {"epochs": epoch_stats(), "eclip": eclip_stats(), "paired": {}, "seen_vs_unseen": {}}
    flags = {r["rbp"]: r for r in read(DATA / "rbp_overlap_flags.csv")}
    for key in [*MODELS, "released_coral_1001"]:
        result["seen_vs_unseen"][key] = seen_vs_unseen(key, flags, rng)
    for a, b in [("dnabert2", "rnafm"), ("dnabert2", "rinalmo"), ("rnafm", "rinalmo")]:
        for metric in ("auroc", "auprc"):
            result["paired"][f"{a}-{b}:{metric}"] = paired(a, b, metric, rng)
    print(json.dumps(result, indent=1))
    (DATA / "summary_stats.json").write_text(json.dumps(result, indent=1))


if __name__ == "__main__":
    main()
