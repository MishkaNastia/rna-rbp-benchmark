"""Step 4: one linear probe per RBP and feature set (``conf/probing/probe.yaml``).

A probe is an L2 logistic regression (scikit-learn, lbfgs) on z-scored features:

1. The features of the RBP's train, val and test windows are read (embeddings, see
   :func:`feature_matrix`) or computed (one-hot, 4-mer frequencies). They are z-scored with
   the mean and SD of the train rows only. This equals ``Pipeline(StandardScaler(),
   LogisticRegression())`` fitted on train, with the scaler fitted once rather than per C.
2. For each C of the grid it is fitted on train and scored on val AUROC. The best C wins; on
   a tie, the smaller. A best C at an edge of the grid is extended one decade at a time, on
   val only, up to the limits (:func:`select_c`).
3. Every fit records its iterations and convergence warnings. If the selected fit did not
   converge, it is refitted once with ``refit_max_iter``. If it still does not converge, the
   probe is reported as not converged and test is not scored.
4. Test is read only now: the selected, converged model scores the test windows once. There
   is no refit on train + val.
"""

from __future__ import annotations

import json
import time
import warnings
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler

from src.probing.baselines import kmer_frequencies, onehot

PROBE_CONFIG_FILE = Path(__file__).resolve().parents[2] / "conf" / "probing" / "probe.yaml"
BASELINES = ("onehot", "kmer4")
VECTORS = ("target", "mean")


def load_probe_config(cfg: Mapping[str, Any], path: str | Path = PROBE_CONFIG_FILE) -> dict:
    """Read steps 4-5's settings and fill in the paths of the shared config."""
    import yaml

    with open(path, encoding="utf-8") as handle:
        settings = yaml.safe_load(handle)
    for key in ("results_dir", "summary_dir"):
        settings[key] = settings[key].format(**cfg["paths"])
    return settings


def task(index: int, rbps: Sequence[str], feature_sets: Sequence[str]) -> tuple[str, str]:
    """RBP and feature set of probe task ``index`` (RBP-major order)."""
    if not 0 <= index < len(rbps) * len(feature_sets):
        raise ValueError(f"task {index} outside 0..{len(rbps) * len(feature_sets) - 1}")
    return rbps[index // len(feature_sets)], feature_sets[index % len(feature_sets)]


def split_feature_set(name: str) -> tuple[str, str]:
    """``"rna_fm_target"`` -> ``("rna_fm", "target")``."""
    model, _, vector = name.rpartition("_")
    if vector not in VECTORS or not model:
        raise ValueError(f"not an embedding feature set: {name}")
    return model, vector


def check_embedding(manifest: Mapping[str, Any], table_hash: str, rows: int) -> None:
    """Stop unless an embedding run is complete, of this table, all rows and all finite."""
    problems = []
    if not manifest.get("complete"):
        problems.append("incomplete")
    if manifest.get("table_hash") != table_hash:
        problems.append("another site table")
    if manifest.get("rows") != rows or manifest.get("limit"):
        problems.append(f"{manifest.get('rows')} rows (limit {manifest.get('limit')})")
    if any(manifest.get("nonfinite", {"?": 1}).values()):
        problems.append(f"non-finite values {manifest.get('nonfinite')}")
    if problems:
        raise ValueError(f"embeddings of {manifest.get('model')}: {', '.join(problems)}")


def feature_matrix(
    name: str,
    rows: np.ndarray,
    seqs: Sequence[str],
    embedding_dir: str | Path,
    table_hash: str,
    table_rows: int,
) -> np.ndarray:
    """Features of the given site-table rows, float64 ``[len(rows), dim]``.

    Parameters
    ----------
    name : str
        A feature set of ``probe.yaml``.
    rows : numpy.ndarray
        Row numbers in the site table.
    seqs : sequence of str
        The windows of those rows (for the baselines).
    embedding_dir : str or Path
        ``<embedding_dir>``, with ``<model>/{target,mean}.npy`` and ``manifest.json``.
    table_hash : str
        Content hash of the site table; the embeddings must have been made from it.
    table_rows : int
        Rows of the whole site table.
    """
    if name == "onehot":
        return onehot(seqs).astype(np.float64)
    if name == "kmer4":
        return kmer_frequencies(seqs, 4).astype(np.float64)
    model, vector = split_feature_set(name)
    folder = Path(embedding_dir) / model
    check_embedding(json.loads((folder / "manifest.json").read_text()), table_hash, table_rows)
    return np.asarray(np.load(folder / f"{vector}.npy", mmap_mode="r")[rows], dtype=np.float64)


def fit(
    x: np.ndarray, y: np.ndarray, c: float, max_iter: int, tol: float
) -> tuple[LogisticRegression, dict[str, Any]]:
    """One L2 logistic regression and its convergence record.

    Returns
    -------
    model : LogisticRegression
    record : dict
        ``n_iter``, ``converged`` (fewer iterations than ``max_iter`` and no
        ``ConvergenceWarning``), ``warnings`` (their messages) and ``seconds``.
    """
    model = LogisticRegression(C=c, solver="lbfgs", max_iter=max_iter, tol=tol)
    began = time.perf_counter()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", ConvergenceWarning)
        model.fit(x, y)
    messages = [str(w.message) for w in caught if issubclass(w.category, ConvergenceWarning)]
    n_iter = int(np.max(model.n_iter_))
    return model, {
        "n_iter": n_iter,
        "converged": n_iter < max_iter and not messages,
        "warnings": messages,
        "seconds": round(time.perf_counter() - began, 2),
    }


def score(model: LogisticRegression, x: np.ndarray) -> np.ndarray:
    """Decision values (log-odds of a crosslink site)."""
    return model.decision_function(x)


def select_c(
    train: tuple[np.ndarray, np.ndarray],
    val: tuple[np.ndarray, np.ndarray],
    exponents: Sequence[int],
    limits: Sequence[int],
    max_iter: int,
    tol: float,
) -> tuple[int, LogisticRegression, dict[str, Any], pd.DataFrame]:
    """Choose C on validation AUROC, extending the grid at its edges.

    Parameters
    ----------
    train, val : tuple of arrays
        ``(x, y)``, already z-scored.
    exponents : sequence of int
        The grid, C = 10 ** e.
    limits : sequence of int
        Lowest and highest exponent an extension may reach.
    max_iter, tol : float
        lbfgs settings.

    Returns
    -------
    exponent : int
        The selected C's exponent.
    model : LogisticRegression
        Its fit.
    record : dict
        Its convergence record (:func:`fit`).
    sweep : pandas.DataFrame
        One row per fitted C, in fitting order: ``C``, ``exponent``, ``extension``,
        ``train_auroc``, ``val_auroc``, ``n_iter``, ``converged``, ``seconds``.
    """
    fits: dict[int, tuple[LogisticRegression, dict[str, Any]]] = {}
    rows = []

    def evaluate(exponent: int, extension: bool) -> None:
        model, record = fit(*train, 10.0**exponent, max_iter, tol)
        fits[exponent] = (model, record)
        rows.append(
            {
                "C": 10.0**exponent,
                "exponent": exponent,
                "extension": extension,
                "train_auroc": roc_auc_score(train[1], score(model, train[0])),
                "val_auroc": roc_auc_score(val[1], score(model, val[0])),
                "n_iter": record["n_iter"],
                "converged": record["converged"],
                "seconds": record["seconds"],
            }
        )

    def best() -> int:
        table = pd.DataFrame(rows).sort_values(["val_auroc", "exponent"], ascending=[False, True])
        return int(table["exponent"].iloc[0])

    for exponent in sorted(exponents):
        evaluate(exponent, extension=False)
    while True:
        chosen, tried = best(), sorted(fits)
        if chosen == tried[0] and chosen - 1 >= limits[0]:
            evaluate(chosen - 1, extension=True)
        elif chosen == tried[-1] and chosen + 1 <= limits[1]:
            evaluate(chosen + 1, extension=True)
        else:
            break
    model, record = fits[chosen]
    return chosen, model, record, pd.DataFrame(rows)


def run_probe(
    x: Mapping[str, np.ndarray],
    y: Mapping[str, np.ndarray],
    settings: Mapping[str, Any],
) -> tuple[dict[str, Any], pd.DataFrame, np.ndarray | None]:
    """Z-score, choose C, check convergence and score test once.

    Parameters
    ----------
    x, y : mapping of str to numpy.ndarray
        Features and labels of ``train``, ``val`` and ``test``.
    settings : dict
        ``probe`` of ``probe.yaml``.

    Returns
    -------
    metrics : dict
        Selected C, grid flags, convergence, train/val/test AUROC (test None if the probe
        did not converge), sizes.
    sweep : pandas.DataFrame
        :func:`select_c`'s sweep (plus a ``refit`` row when one was needed).
    test_scores : numpy.ndarray or None
    """
    scaler = StandardScaler().fit(x["train"])
    z = {split: scaler.transform(x[split]) for split in ("train", "val", "test")}
    max_iter, tol = settings["max_iter"], settings["tol"]
    limits = settings["C_limits"]
    exponent, model, record, sweep = select_c(
        (z["train"], y["train"]),
        (z["val"], y["val"]),
        settings["C_exponents"],
        limits,
        max_iter,
        tol,
    )
    refit = None
    if not record["converged"]:
        model, refit = fit(z["train"], y["train"], 10.0**exponent, settings["refit_max_iter"], tol)
        sweep = pd.concat(
            [
                sweep,
                pd.DataFrame(
                    [
                        {
                            "C": 10.0**exponent,
                            "exponent": exponent,
                            "extension": False,
                            "refit": True,
                            "train_auroc": roc_auc_score(y["train"], score(model, z["train"])),
                            "val_auroc": roc_auc_score(y["val"], score(model, z["val"])),
                            "n_iter": refit["n_iter"],
                            "converged": refit["converged"],
                            "seconds": refit["seconds"],
                        }
                    ]
                ),
            ],
            ignore_index=True,
        )
    converged = record["converged"] or bool(refit and refit["converged"])
    test_scores = score(model, z["test"]) if converged else None
    grid = sorted(settings["C_exponents"])
    metrics = {
        "C": 10.0**exponent,
        "C_exponent": exponent,
        "C_extended": exponent < grid[0] or exponent > grid[-1],
        "C_at_limit": exponent in (limits[0], limits[1]),
        "converged": converged,
        "refit": refit,
        "selected_fit": record,
        "train_auroc": roc_auc_score(y["train"], score(model, z["train"])),
        "val_auroc": roc_auc_score(y["val"], score(model, z["val"])),
        "test_auroc": roc_auc_score(y["test"], test_scores) if converged else None,
        "n": {split: len(y[split]) for split in ("train", "val", "test")},
        "positives": {split: int(np.sum(y[split])) for split in ("train", "val", "test")},
        "dim": int(x["train"].shape[1]),
        "fits": len(sweep),
    }
    return metrics, sweep, test_scores
