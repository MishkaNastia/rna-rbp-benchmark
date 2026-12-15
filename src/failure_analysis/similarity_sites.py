"""Site-level similarity to the training RNAs, per RBP (stage 5.2 and 5.3).

For every stage-1 site of one RBP and every training set, the gene-level BLASTN alignments
(:func:`src.failure_analysis.similarity.search_rna_chunk`, subjects of that set only) give
features at these levels:

- ``window_<L>``: the window the run scored (``clip_index`` of stage 1, at each length a run of
  that training set used). "Familiar": one training RNA's alignments of at least
  ``similarity.rna.familiar_identity`` % identity cover at least ``similarity.rna.coverage``
  of the window (the window lies in a training RNA).
- ``context``: the site-centred ``similarity.rna.context`` nt, clipped to the gene, and
- ``gene``: the whole pre-mRNA. "Familiar": the parts of such alignments inside the region
  cover at least ``coverage`` of one training RNA (the region holds a training RNA). An
  alignment crossing the region's edge counts with its inside part, its training-RNA span
  trimmed by the query bases outside (exact for an alignment without gaps).

The genes were searched soft-masked (``-lcase_masking``): no alignment starts in a
RepeatMasker element, so every level measures similarity outside repeats. A window that
matches a training RNA only through repeat sequence (mostly young Alu, L1 and SVA copies in
another gene's training transcript) is unfamiliar, even when the match is verbatim, and a gene
whose own training transcript lies mostly in repeats is not gene-familiar. Negatives are more
repeat-rich than positives, so this exclusion falls mostly on negatives
(docs/FAILURE_ANALYSIS.md).

Per site, set and level (one row each in ``similarity/sites/<RBP>.parquet``):

- ``cov_identity``: share of the region covered by alignments of at least the familiar identity
  (any training RNA); ``cov_any``: by any alignment kept (E-value cut of the search).
- ``best_identity``, ``best_length``, ``best_bitscore``, ``best_overlap``: the best-scoring
  alignment overlapping the region, its length and its overlap with the region (a short, highly
  identical alignment is not whole-sequence homology: read identity with length and overlap).
- ``best_rna_coverage``: the familiarity measure of the level (window: largest share of the
  window covered by one RNA; context and gene: largest share of one RNA aligned in the region).
- ``familiar``, ``n_familiar``: the rule above and the number of RNAs meeting it.
- ``exact``: window, the whole window inside one gap-free alignment of 100 % identity over
  its whole length (a window identical to training sequence inside a longer alignment with a
  mismatch elsewhere is not exact);
  context and gene, a whole training RNA aligned gap-free at 100 % identity in the region.
- ``familiar_n_pos``, ``familiar_n_neg``: training pairs of the familiar RNAs.
- ``closest_class``: ``pos``, ``neg`` or ``both``, the classes of the most similar familiar
  RNA's training pairs (empty if none).
- ``joint``: classes of the training pairs that join a familiar RNA with a protein familiar to
  the RBP (an exact sequence or identity above ``similarity.protein.familiar_identity`` at
  ``similarity.protein.coverage``): ``none``, ``pos``, ``neg`` or ``both``.

Window levels only (NaN at ``context`` and ``gene``), exact matches without the search and its
masking, repeats included: from the plus-strand k-mers (``similarity.rna.verbatim_k``) of the
set's training RNAs,

- ``verbatim_cov``: share of the window's bases inside at least one k-mer of the window that
  occurs in a training RNA of the set (any RNA: the k-mers of several RNAs are pooled);
- ``verbatim``: 1.0 if every k-mer of the window occurs in the training RNAs (the window is
  identical to training sequence, possibly pieced together from several RNAs), else 0.0.
"""

from __future__ import annotations

import itertools
import logging
from collections.abc import Iterable, Sequence
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.dataset as ds
from omegaconf import DictConfig

from src.failure_analysis.baseline import baseline_rbps, unify_tables
from src.failure_analysis.similarity import (
    covered_before,
    gene_tables,
    merge_intervals,
    rna_hits_file,
    similarity_dir,
    union_length,
)
from src.failure_analysis.training import arm_training, training_tables
from src.failure_analysis.unify import runs as unify_runs

log = logging.getLogger(__name__)

#: Feature columns of one site, set and level (module docstring).
SITE_FEATURES = (
    "cov_identity",
    "cov_any",
    "best_identity",
    "best_length",
    "best_bitscore",
    "best_overlap",
    "best_rna_coverage",
    "familiar",
    "n_familiar",
    "exact",
    "familiar_n_pos",
    "familiar_n_neg",
    "closest_class",
    "joint",
)


#: Window-level exact-match columns (module docstring); NaN at context and gene level.
VERBATIM_FEATURES = ("verbatim_cov", "verbatim")

_BASE_CODES = np.full(256, 4, np.uint8)
for _code, _base in enumerate("ACGT"):
    _BASE_CODES[ord(_base)] = _BASE_CODES[ord(_base.lower())] = _code
_BASE_CODES[ord("U")] = _BASE_CODES[ord("u")] = 3


def base_codes(sequence: str) -> np.ndarray:
    """Codes 0-3 of A, C, G and T or U (either case), 4 for any other letter."""
    return _BASE_CODES[np.frombuffer(sequence.encode("ascii", "replace"), np.uint8)]


def kmer_values(codes: np.ndarray, k: int) -> tuple[np.ndarray, np.ndarray]:
    """Every k-mer along the last axis of ``codes`` as an integer (2 bits per base).

    Parameters
    ----------
    codes : numpy.ndarray
        :func:`base_codes`, shape ``(..., n)``.
    k : int
        k-mer length, 1 to 32.

    Returns
    -------
    values : numpy.ndarray
        ``uint64``, shape ``(..., n - k + 1)`` (empty if ``n < k``).
    valid : numpy.ndarray
        The k-mer holds only A, C, G and T (or U).
    """
    if not 1 <= k <= 32:
        raise ValueError(f"k={k}: use 1 to 32 (2 bits per base in 64 bits)")
    m = max(codes.shape[-1] - k + 1, 0)
    bad = codes > 3
    clean = np.where(bad, 0, codes).astype(np.uint64)
    values = np.zeros((*codes.shape[:-1], m), np.uint64)
    two = np.uint64(2)
    for j in range(k if m else 0):
        values = (values << two) | clean[..., j : j + m]
    run = np.concatenate(
        [np.zeros((*codes.shape[:-1], 1), np.int64), np.cumsum(bad, axis=-1)], axis=-1
    )
    return values, (run[..., k : k + m] - run[..., :m]) == 0


def training_kmers(sequences: Iterable[str], k: int) -> np.ndarray:
    """Sorted distinct k-mers (:func:`kmer_values`) of the sequences, without those holding a
    letter other than A, C, G and T (or U); none spans two sequences."""
    values, valid = kmer_values(base_codes("N".join(sequences)), k)
    return np.unique(values[valid])


def verbatim_coverage(
    sequences: Sequence[str], kmers: np.ndarray, k: int, chunk: int = 2048
) -> tuple[np.ndarray, np.ndarray]:
    """Exact matches of each sequence to a set of k-mers (:func:`training_kmers`).

    Parameters
    ----------
    sequences : sequence of str
        The windows.
    kmers : numpy.ndarray
        Sorted distinct k-mer values.
    k : int
        k-mer length.
    chunk : int
        Windows encoded at a time.

    Returns
    -------
    coverage : numpy.ndarray
        Share of each sequence's bases inside at least one of its k-mers found in ``kmers``
        (NaN if shorter than ``k``).
    verbatim : numpy.ndarray
        1.0 if every k-mer of the sequence is found, else 0.0 (NaN if shorter than ``k``).
    """
    n = len(sequences)
    coverage, verbatim = np.full(n, np.nan), np.full(n, np.nan)
    lengths = np.fromiter((len(s) for s in sequences), np.int64, count=n)
    for length in np.unique(lengths):
        if length < k:
            continue
        rows = np.flatnonzero(lengths == length)
        m = int(length) - k + 1
        pos = np.arange(int(length))
        # base j lies in the k-mers starting at j - k + 1 ... j (clipped to the window)
        first, last = np.maximum(pos - k + 1, 0), np.minimum(pos, m - 1)
        for i in range(0, len(rows), chunk):
            part = rows[i : i + chunk]
            joined = "".join(sequences[r] for r in part)
            values, valid = kmer_values(base_codes(joined).reshape(len(part), -1), k)
            found = np.zeros_like(valid)
            if len(kmers):
                at = np.minimum(np.searchsorted(kmers, values), len(kmers) - 1)
                found = valid & (kmers[at] == values)
            run = np.concatenate(
                [np.zeros((len(part), 1), np.int64), np.cumsum(found, axis=1)], axis=1
            )
            coverage[part] = ((run[:, last + 1] - run[:, first]) > 0).mean(axis=1)
            verbatim[part] = found.all(axis=1).astype(float)
    return coverage, verbatim


def site_levels(cfg: DictConfig) -> dict[str, list[str]]:
    """Levels of every training set: the window lengths of its runs, ``context`` and ``gene``."""
    by_arm = arm_training(cfg)
    levels: dict[str, set[int]] = {}
    for run in unify_runs(cfg):
        levels.setdefault(by_arm[run.arm], set()).add(int(run.length))
    return {
        training: [f"window_{L}" for L in sorted(lengths)] + ["context", "gene"]
        for training, lengths in levels.items()
    }


def familiar_proteins(cfg: DictConfig) -> dict[tuple[str, str], set[str]]:
    """Training protein keys familiar to each RBP, per (RBP, training set)."""
    s = cfg.similarity.protein
    out_dir = similarity_dir(cfg) / "proteins"
    proteins = pd.read_parquet(out_dir / "eval_proteins.parquet")
    alignments = pd.read_parquet(out_dir / "alignments.parquet")
    counts = pd.read_parquet(training_tables(cfg)["protein_counts"])
    close = alignments[
        (alignments["qcov"] >= float(s.coverage))
        & (alignments["scov"] >= float(s.coverage))
        & (alignments["identity"] >= float(s.familiar_identity))
    ]
    out: dict[tuple[str, str], set[str]] = {}
    for training, members in counts.groupby("training", sort=False):
        keys = set(members["key"])
        for protein in proteins.itertuples(index=False):
            found = set(close.loc[close["query"] == protein.rbp, "subject"]) & keys
            if protein.key in keys:
                found.add(protein.key)
            out[(protein.rbp, str(training))] = found
    return out


def read_hits(cfg: DictConfig, genes: list[str]) -> pd.DataFrame:
    """Plus-strand alignments of the given genes, from every chunk, at or above the bit-score floor.

    The search's E-value cut scales with the query, the whole pre-mRNA: the lowest bit score it
    keeps rises from about 52 in genes under 10 kb to about 61 in genes of 1-3 Mb. The floor
    ``similarity.rna.min_bitscore`` applies one threshold to every gene, so that whether an
    alignment counts does not depend on the gene's length.
    """
    files = [str(rna_hits_file(cfg, k)) for k in range(int(cfg.similarity.rna.chunks))]
    missing = [f for f in files if not Path(f).is_file()]
    if missing:
        raise FileNotFoundError(f"{len(missing)} RNA search chunks missing, e.g. {missing[0]}")
    table = ds.dataset(files, format="parquet").to_table(filter=ds.field("query").isin(genes))
    hits = table.to_pandas()
    keep = ~hits["minus"].astype(bool) & (
        hits["bitscore"].to_numpy(float) >= float(cfg.similarity.rna.min_bitscore)
    )
    return hits[keep].reset_index(drop=True)


def _classes(n_pos: int, n_neg: int) -> str:
    if n_pos and n_neg:
        return "both"
    if n_pos:
        return "pos"
    return "neg" if n_neg else ""


def gene_level_features(
    hits: pd.DataFrame,
    starts: np.ndarray,
    ends: np.ndarray,
    level: str,
    identity: float,
    coverage: float,
    rna_counts: pd.DataFrame,
    pairs_by_rna: dict[str, list[tuple[str, int]]],
    protein_keys: set[str],
) -> dict[str, np.ndarray]:
    """:data:`SITE_FEATURES` of the regions ``[starts, ends)`` of one gene.

    Parameters
    ----------
    hits : pandas.DataFrame
        The gene's alignments to RNAs of one training set (``qs``, ``qe``, ``ss``, ``se``,
        ``subject``, ``identity``, ``length``, ``nident``, ``gaps``, ``bitscore``, ``slen``).
    starts, ends : numpy.ndarray
        ``[regions]`` in gene coordinates.
    level : str
        ``window_<L>``, ``context`` or ``gene`` (the familiarity rule).
    identity, coverage : float
        Familiar identity (percent) and coverage.
    rna_counts : pandas.DataFrame
        The set's ``rna_counts`` indexed by ``key``.
    pairs_by_rna : dict
        RNA key to its (protein key, label) training pairs in the set.
    protein_keys : set of str
        Training proteins familiar to the RBP.

    Returns
    -------
    dict of str to numpy.ndarray
        One ``[regions]`` array per feature.
    """
    n = len(starts)
    if n > 1 and not hits.empty:
        unique, inverse = np.unique(np.stack([starts, ends], 1), axis=0, return_inverse=True)
        if len(unique) < n:
            found = gene_level_features(
                hits,
                unique[:, 0],
                unique[:, 1],
                level,
                identity,
                coverage,
                rna_counts,
                pairs_by_rna,
                protein_keys,
            )
            return {name: array[inverse.reshape(-1)] for name, array in found.items()}
    width = np.maximum(ends - starts, 1)
    out: dict[str, np.ndarray] = {
        "cov_identity": np.zeros(n),
        "cov_any": np.zeros(n),
        "best_identity": np.zeros(n),
        "best_length": np.zeros(n, np.int64),
        "best_bitscore": np.zeros(n),
        "best_overlap": np.zeros(n, np.int64),
        "best_rna_coverage": np.zeros(n),
        "familiar": np.zeros(n, bool),
        "n_familiar": np.zeros(n, np.int64),
        "exact": np.zeros(n, bool),
        "familiar_n_pos": np.zeros(n, np.int64),
        "familiar_n_neg": np.zeros(n, np.int64),
        "closest_class": np.full(n, "", object),
        "joint": np.full(n, "none", object),
    }
    if hits.empty or n == 0:
        return out
    qs, qe = hits["qs"].to_numpy(np.int64), hits["qe"].to_numpy(np.int64)
    good = hits["identity"].to_numpy(float) >= identity
    for name, keep in (("cov_identity", good), ("cov_any", np.ones(len(hits), bool))):
        ms, me = merge_intervals(qs[keep], qe[keep])
        out[name] = (covered_before(ms, me, ends) - covered_before(ms, me, starts)) / width
    order = np.argsort(-hits["bitscore"].to_numpy(float), kind="stable")
    bit, ident = hits["bitscore"].to_numpy(float)[order], hits["identity"].to_numpy(float)[order]
    length, oqs, oqe = hits["length"].to_numpy(np.int64)[order], qs[order], qe[order]
    for first in range(0, n, 256):
        a, b = starts[first : first + 256, None], ends[first : first + 256, None]
        overlap = np.minimum(oqe[None, :], b) - np.maximum(oqs[None, :], a)
        hit = overlap > 0
        any_hit = hit.any(1)
        j = hit.argmax(1)
        rows = np.arange(first, first + len(a))[any_hit]
        out["best_identity"][rows] = ident[j[any_hit]]
        out["best_length"][rows] = length[j[any_hit]]
        out["best_bitscore"][rows] = bit[j[any_hit]]
        out["best_overlap"][rows] = overlap[any_hit, j[any_hit]]
    exact_hsp = (hits["nident"].to_numpy() == hits["length"].to_numpy()) & (
        hits["gaps"].to_numpy() == 0
    )
    window = level.startswith("window")
    if window:
        e_qs, e_qe = qs[exact_hsp], qe[exact_hsp]
        if len(e_qs):
            inside = (e_qs[None, :] <= starts[:, None]) & (e_qe[None, :] >= ends[:, None])
            out["exact"] = inside.any(1)
    subjects = hits.loc[good, "subject"].to_numpy()
    best_cov = np.zeros(n)
    best_key = np.full(n, "", object)
    familiar_sets: list[list[str]] = [[] for _ in range(n)]
    good_hits = hits[good]
    for subject, part in good_hits.groupby(subjects, sort=False):
        pqs, pqe = part["qs"].to_numpy(np.int64), part["qe"].to_numpy(np.int64)
        if window:
            ms, me = merge_intervals(pqs, pqe)
            cov = (covered_before(ms, me, ends) - covered_before(ms, me, starts)) / width
        else:
            slen = int(part["slen"].iloc[0])
            pss, pse = part["ss"].to_numpy(np.int64), part["se"].to_numpy(np.int64)
            inside = (pqs[None, :] < ends[:, None]) & (pqe[None, :] > starts[:, None])
            cov = np.zeros(n)
            for i in np.flatnonzero(inside.any(1)):
                # the training-RNA span of the alignment's part inside the region: trimmed by
                # as many bases as the query part outside it (exact without gaps)
                k = inside[i]
                left = np.maximum(starts[i] - pqs[k], 0)
                right = np.maximum(pqe[k] - ends[i], 0)
                ts, te = pss[k] + left, np.maximum(pse[k] - right, pss[k] + left)
                cov[i] = union_length(ts, te) / slen
            full = part[
                (part["nident"] == part["length"])
                & (part["gaps"] == 0)
                & (part["se"] - part["ss"] == slen)
            ]
            if len(full):
                fq, fe = full["qs"].to_numpy(np.int64), full["qe"].to_numpy(np.int64)
                out["exact"] |= (
                    (fq[None, :] >= starts[:, None]) & (fe[None, :] <= ends[:, None])
                ).any(1)
        better = cov > best_cov
        best_cov[better], best_key[better] = cov[better], subject
        for i in np.flatnonzero(cov >= coverage):
            familiar_sets[i].append(str(subject))
    out["best_rna_coverage"] = best_cov
    for i, keys in enumerate(familiar_sets):
        if not keys:
            continue
        out["familiar"][i] = True
        out["n_familiar"][i] = len(keys)
        found = rna_counts.reindex(keys)
        out["familiar_n_pos"][i] = int(found["n_pos"].fillna(0).sum())
        out["familiar_n_neg"][i] = int(found["n_neg"].fillna(0).sum())
        top = best_key[i] if best_key[i] in keys else keys[0]
        row = rna_counts.reindex([top]).iloc[0]
        out["closest_class"][i] = _classes(int(row["n_pos"] or 0), int(row["n_neg"] or 0))
        labels = {lab for k in keys for p, lab in pairs_by_rna.get(k, []) if p in protein_keys}
        out["joint"][i] = _classes(int(1 in labels), int(0 in labels)) or "none"
    return out


def sites_file(cfg: DictConfig, rbp: str) -> Path:
    """``similarity/sites/<RBP>.parquet``."""
    return similarity_dir(cfg) / "sites" / f"{rbp}.parquet"


def rbp_site_features(cfg: DictConfig, rbp: str) -> pd.DataFrame:
    """:data:`SITE_FEATURES` of every stage-1 site of one RBP, per training set and level.

    Returns
    -------
    pandas.DataFrame
        ``site_id``, ``training``, ``level``, ``start``, ``end`` (the region in gene
        coordinates), :data:`SITE_FEATURES` and :data:`VERBATIM_FEATURES`.
    """
    from src.failure_analysis.site_features import window_sequences

    s = cfg.similarity.rna
    tables = unify_tables(cfg)
    sites = pd.read_parquet(
        tables["sites"], columns=["site_id", "gene_id", "pos_col"], filters=[("RBP", "==", rbp)]
    )
    genes = pd.read_parquet(gene_tables(cfg)["genes"], columns=["gene_id", "length"])
    gene_length = genes.set_index("gene_id")["length"]
    sites["gene_length"] = sites["gene_id"].map(gene_length)
    if sites["gene_length"].isna().any():
        raise KeyError(f"{rbp}: a site's gene is not in genes.parquet")
    levels = site_levels(cfg)
    lengths = sorted(
        {
            int(level.split("_")[1])
            for level in itertools.chain.from_iterable(levels.values())
            if level.startswith("window")
        }
    )
    windows = pd.read_parquet(
        tables["windows"],
        columns=["site_id", "length", "clip_index"],
        filters=[("length", "in", lengths)],
    )
    windows = windows[windows["site_id"].isin(set(sites["site_id"]))]
    clip = windows.pivot(index="site_id", columns="length", values="clip_index")
    pos = sites["pos_col"].to_numpy(np.int64)
    glen = sites["gene_length"].to_numpy(np.int64)
    half = (int(s.context) - 1) // 2
    regions = {
        "context": (np.maximum(pos - half, 0), np.minimum(pos + half + 1, glen)),
        "gene": (np.zeros_like(pos), glen),
    }
    # sites without a window of a length (outside every common subset of stage 1, e.g. genes
    # shorter than the window) get no row at that window level
    has_window = {"context": np.ones(len(sites), bool), "gene": np.ones(len(sites), bool)}
    for L in lengths:
        index = (
            clip[L].reindex(sites["site_id"]).to_numpy(float)
            if L in clip
            else np.full(len(sites), np.nan)
        )
        has_window[f"window_{L}"] = np.isfinite(index)
        start = pos - np.nan_to_num(index).astype(np.int64)
        end = np.where(has_window[f"window_{L}"], np.minimum(start + L, glen), start)
        regions[f"window_{L}"] = (start, end)
        if (~has_window[f"window_{L}"]).any():
            log.info(
                "%s: %d sites without a %d-nt window",
                rbp,
                int((~has_window[f"window_{L}"]).sum()),
                L,
            )
    hits = read_hits(cfg, sorted(sites["gene_id"].unique()))
    pairs = pd.read_parquet(
        training_tables(cfg)["pairs"], columns=["training", "rna_key", "protein_key", "label"]
    )
    rna_counts = pd.read_parquet(training_tables(cfg)["rna_counts"])
    rna_sequences = pd.read_parquet(training_tables(cfg)["rnas"], columns=["key", "sequence"])
    rna_sequences = rna_sequences.set_index("key")["sequence"]
    window_seqs = {
        int(L): part.set_index("site_id")["sequence"]
        for L, part in window_sequences(cfg, rbp, lengths).groupby("length")
    }
    k = int(s.verbatim_k)
    protein_sets = familiar_proteins(cfg)
    identity, coverage = float(s.familiar_identity), float(s.coverage)
    by_gene_sites = sites.groupby("gene_id", sort=False).indices
    parts = []
    for training, training_levels in levels.items():
        counts = rna_counts[rna_counts["training"] == training].set_index("key")
        members = set(counts.index)
        here = pairs[pairs["training"] == training]
        pairs_by_rna: dict[str, list[tuple[str, int]]] = {}
        for rna, protein, label in zip(
            here["rna_key"], here["protein_key"], here["label"], strict=True
        ):
            pairs_by_rna.setdefault(rna, []).append((protein, int(label)))
        set_hits = hits[hits["subject"].isin(members)]
        hits_by_gene = {g: part for g, part in set_hits.groupby("query", sort=False)}
        protein_keys = protein_sets[(rbp, training)]
        kmers = training_kmers(rna_sequences.reindex(sorted(members)).dropna(), k)
        for level in training_levels:
            start_all, end_all = regions[level]
            empty = gene_level_features(
                set_hits.iloc[0:0],
                start_all,
                end_all,
                level,
                identity,
                coverage,
                counts,
                pairs_by_rna,
                protein_keys,
            )
            columns = {k: v.copy() for k, v in empty.items()}
            for gene, rows in by_gene_sites.items():
                gene_hits = hits_by_gene.get(gene)
                if gene_hits is None:
                    continue
                found = gene_level_features(
                    gene_hits,
                    start_all[rows],
                    end_all[rows],
                    level,
                    identity,
                    coverage,
                    counts,
                    pairs_by_rna,
                    protein_keys,
                )
                for name, array in found.items():
                    columns[name][rows] = array
            frame = pd.DataFrame(
                {
                    "site_id": sites["site_id"].to_numpy(),
                    "training": training,
                    "level": level,
                    "start": start_all,
                    "end": end_all,
                }
            )
            for name in SITE_FEATURES:
                frame[name] = columns[name]
            for name in VERBATIM_FEATURES:
                frame[name] = np.nan
            if level.startswith("window"):
                rows = np.flatnonzero(has_window[level])
                seqs = window_seqs[int(level.split("_")[1])].reindex(sites["site_id"].iloc[rows])
                if seqs.isna().any():
                    raise KeyError(f"{rbp}: {int(seqs.isna().sum())} {level} sequences missing")
                cov, verbatim = verbatim_coverage(seqs.tolist(), kmers, k)
                frame.loc[frame.index[rows], "verbatim_cov"] = cov
                frame.loc[frame.index[rows], "verbatim"] = verbatim
            parts.append(frame[has_window[level]])
    return pd.concat(parts, ignore_index=True)


def similarity_sites(cfg: DictConfig) -> Path:
    """Write :func:`rbp_site_features` of one RBP (``similarity.rbp_index``) or of every RBP."""
    s = cfg.similarity
    names = baseline_rbps(cfg)
    chosen = names if s.rbp_index is None else [names[int(s.rbp_index)]]
    if s.rbp_index is not None and not 0 <= int(s.rbp_index) < len(names):
        raise IndexError(f"similarity.rbp_index={s.rbp_index}: {len(names)} RBPs")
    for rbp in chosen:
        out = sites_file(cfg, rbp)
        out.parent.mkdir(parents=True, exist_ok=True)
        features = rbp_site_features(cfg, rbp)
        features.to_parquet(out, index=False)
        log.info("%s: %d rows", rbp, len(features))
    return similarity_dir(cfg) / "sites"
