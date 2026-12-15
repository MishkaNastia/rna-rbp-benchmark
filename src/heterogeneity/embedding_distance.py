"""Distance from each benchmark RBP to CORAL's training proteins in CORAL's own ESM-2 space.

Both caches were written with the same model (ESM-2 t30 150M behind CORAL's ``coral-epoch-9``
adapter, unprojected, hidden 640), so the two sets live in one space. The training set in the
cache is CORAL fold 256, the training fold of the three frozen arms; the released arm was
trained on fold 1596, so its row is reported for completeness only and is not evidence about
the released model.

Needs torch, so this stage runs in the CORAL conda environment (``docs/CORAL.md``).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from omegaconf import DictConfig


def mean_pooled_states(path: Path) -> dict[str, np.ndarray]:
    """Mean-pool the token states of every protein in one cache over its unpadded tokens.

    Parameters
    ----------
    path : pathlib.Path
        A ``*_esm2_states.pt`` cache: ``embeddings[<protein>]`` with ``last_hidden_state`` and
        ``attention_mask``.

    Returns
    -------
    dict
        One vector per protein label.
    """
    import torch

    cache = torch.load(path, map_location="cpu", weights_only=False)
    pooled = {}
    for label, state in cache["embeddings"].items():
        hidden = state["last_hidden_state"].float()
        mask = state["attention_mask"].float().unsqueeze(-1)
        pooled[label] = ((hidden * mask).sum(0) / mask.sum().clamp(min=1)).numpy()
    return pooled


def embedding_distance(cfg: DictConfig) -> None:
    """Distance of every benchmark RBP to the training proteins, in several summaries.

    Parameters
    ----------
    cfg : omegaconf.DictConfig
        Composed ``conf/heterogeneity.yaml``. Reads ``paths.coral_protein_states`` (the
        benchmark RBPs) and ``fold.protein_states`` (the training fold), writes
        ``protein_embedding_distances.csv`` to ``paths.heterogeneity_data_dir``.
    """
    out_file = Path(cfg.paths.heterogeneity_data_dir) / "protein_embedding_distances.csv"
    if out_file.exists():
        print(pd.read_csv(out_file).describe().T.round(4).to_string())
        return

    print("pooling benchmark RBP states ...")
    benchmark = mean_pooled_states(Path(cfg.paths.coral_protein_states))
    print("  ", len(benchmark), "proteins")
    print("pooling CORAL training-fold states ...")
    training = mean_pooled_states(Path(cfg.fold.protein_states))
    print("  ", len(training), "proteins")

    neighbours = list(cfg.heterogeneity.embedding.neighbour_counts)
    threshold = cfg.heterogeneity.embedding.cosine_threshold

    b = np.stack([benchmark[k] for k in sorted(benchmark)])
    t = np.stack([training[k] for k in sorted(training)])
    b_unit = b / np.linalg.norm(b, axis=1, keepdims=True)
    t_unit = t / np.linalg.norm(t, axis=1, keepdims=True)
    cosine = b_unit @ t_unit.T
    squared = (
        np.linalg.norm(b, axis=1, keepdims=True) ** 2
        + np.linalg.norm(t, axis=1) ** 2
        - 2 * (b @ t.T)
    )
    euclidean = np.sqrt(np.clip(squared, 0, None))
    centroid = t.mean(0)
    descending = np.sort(cosine, axis=1)[:, ::-1]

    out = pd.DataFrame(
        {
            "rbp": sorted(benchmark),
            "emb_cos_nearest_train": cosine.max(axis=1),
            **{f"emb_cos_top{k}_mean": descending[:, :k].mean(axis=1) for k in neighbours},
            "emb_cos_to_train_centroid": b_unit @ (centroid / np.linalg.norm(centroid)),
            "emb_euclid_nearest_train": euclidean.min(axis=1),
            "emb_euclid_mean_train": euclidean.mean(axis=1),
            f"emb_n_train_above_cos{int(threshold * 100)}": (cosine > threshold).sum(axis=1),
        }
    )
    out_file.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(out_file, index=False)
    print("wrote", out_file)
    print(out.describe().T.round(4).to_string())
